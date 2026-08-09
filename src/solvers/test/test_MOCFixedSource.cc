//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  test_MOCFixedSource.cc
 *  @brief Fixed-source MOC solver comparisons.
 */
//----------------------------------------------------------------------------//

#define TEST_LIST                                             \
        FUNC(test_MOCFixedSource_wg_gmres_matches_si)         \
        FUNC(test_MOCFixedSource_outer_gmres_matches_si)      \
        FUNC(test_MOCFixedSource_3d_wg_gmres_matches_si)

#include "TestDriver.hh"
#include "solvers/FixedSourceManager.hh"
#include "external_source/ConstantSource.hh"
#include "geometry/Mesh2D.hh"
#include "geometry/Mesh3D.hh"
#include "material/Material.hh"
#include "callow/utils/Initialization.hh"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

using namespace detran;
using namespace detran_external_source;
using namespace detran_geometry;
using namespace detran_material;
using namespace detran_test;
using namespace detran_utilities;

int main(int argc, char *argv[])
{
  callow_initialize(argc, argv);
  RUN(argc, argv);
  callow_finalize();
}

namespace
{

struct MOCSolution
{
  State::moments_type phi;
  int sweeps;
};

Material::SP_material homogeneous_material()
{
  Material::SP_material material(new Material(1, 1, "moc_fixed_source"));
  material->set_sigma_t(0, 0, 1.0);
  material->set_sigma_s(0, 0, 0, 0.4);
  material->set_sigma_f(0, 0, 0.0);
  material->compute_sigma_a();
  material->compute_diff_coef();
  material->finalize();
  return material;
}

Mesh::SP_mesh homogeneous_mesh()
{
  vec_dbl edges(3, 0.0);
  edges[1] = 0.5;
  edges[2] = 1.0;
  vec_int material_map(4, 0);
  return Mesh::SP_mesh(new Mesh2D(edges, edges, material_map));
}

Mesh::SP_mesh homogeneous_mesh_3d()
{
  vec_dbl edges(3, 0.0);
  edges[1] = 0.5;
  edges[2] = 1.0;
  vec_int material_map(8, 0);
  return Mesh::SP_mesh(new Mesh3D(edges, edges, edges, material_map));
}

InputDB::SP_input solver_db(const std::string &name)
{
  InputDB::SP_input db(new InputDB(name));
  db->put<std::string>("linear_solver_type", "gmres");
  db->put<double>("linear_solver_atol", 1.0e-10);
  db->put<double>("linear_solver_rtol", 1.0e-10);
  db->put<int>("linear_solver_maxit", 200);
  db->put<int>("linear_solver_gmres_restart", 20);
  db->put<int>("linear_solver_monitor_level", 0);
  return db;
}

InputDB::SP_input moc_input(const std::string &equation,
                            const std::string &inner_solver,
                            const std::string &outer_solver,
                            int dimension)
{
  InputDB::SP_input input(new InputDB("moc_fixed_source"));
  input->put<int>("number_groups", 1);
  input->put<std::string>("equation", equation);

  input->put<std::string>("bc_west", "reflect");
  input->put<std::string>("bc_east", "vacuum");
  input->put<std::string>("bc_south", "reflect");
  input->put<std::string>("bc_north", "vacuum");
  if (dimension == 3)
  {
    input->put<std::string>("bc_bottom", "reflect");
    input->put<std::string>("bc_top", "vacuum");
  }

  input->put<std::string>("quad_type", "u-u");
  input->put<int>("quad_number_polar_octant", 1);
  input->put<int>("quad_number_azimuth_octant", 1);
  input->put<double>("tracker_maximum_spacing", 0.5);
  input->put<std::string>("tracker_spatial_quad_type", "uniform");

  input->put<std::string>("inner_solver", inner_solver);
  input->put<double>("inner_tolerance", 1.0e-10);
  input->put<int>("inner_max_iters", 400);
  input->put<int>("inner_print_level", 0);
  input->put<InputDB::SP_input>("inner_solver_db", solver_db("inner_solver_db"));

  input->put<std::string>("outer_solver", outer_solver);
  input->put<int>("outer_krylov_group_cutoff", 0);
  input->put<double>("outer_tolerance", 1.0e-10);
  input->put<int>("outer_max_iters", 400);
  input->put<int>("outer_print_level", 0);
  input->put<InputDB::SP_input>("outer_solver_db", solver_db("outer_solver_db"));

  return input;
}

MOCSolution solve_moc(const std::string &equation,
                      const std::string &inner_solver,
                      const std::string &outer_solver)
{
  InputDB::SP_input input = moc_input(equation, inner_solver, outer_solver, 2);
  Material::SP_material material = homogeneous_material();
  Mesh::SP_mesh mesh = homogeneous_mesh();

  FixedSourceManager<_2D> manager(input, material, mesh);
  manager.setup();

  ConstantSource::SP_externalsource source(
      new ConstantSource(1, mesh, 1.0, manager.quadrature()));
  manager.set_source(source);

  Insist(manager.set_solver(), "MOC fixed-source solver setup failed.");
  Insist(manager.solve(), "MOC fixed-source solve failed.");

  MOCSolution solution;
  solution.phi = manager.state()->phi(0);
  solution.sweeps = manager.number_sweeps();
  return solution;
}

MOCSolution solve_moc_3d(const std::string &equation,
                         const std::string &inner_solver,
                         const std::string &outer_solver)
{
  InputDB::SP_input input = moc_input(equation, inner_solver, outer_solver, 3);
  Material::SP_material material = homogeneous_material();
  Mesh::SP_mesh mesh = homogeneous_mesh_3d();

  FixedSourceManager<_3D> manager(input, material, mesh);
  manager.setup();

  ConstantSource::SP_externalsource source(
      new ConstantSource(1, mesh, 1.0, manager.quadrature()));
  manager.set_source(source);

  Insist(manager.set_solver(), "3-D MOC fixed-source solver setup failed.");
  Insist(manager.solve(), "3-D MOC fixed-source solve failed.");

  MOCSolution solution;
  solution.phi = manager.state()->phi(0);
  solution.sweeps = manager.number_sweeps();
  return solution;
}

int compare_flux(const MOCSolution &reference,
                 const MOCSolution &candidate)
{
  TEST(reference.phi.size() == candidate.phi.size());
  TEST(reference.sweeps > 0);
  TEST(candidate.sweeps > 0);

  double max_delta = 0.0;
  for (detran_utilities::size_t i = 0; i < reference.phi.size(); ++i)
  {
    TEST(std::isfinite(reference.phi[i]));
    TEST(std::isfinite(candidate.phi[i]));
    TEST(reference.phi[i] > 0.0);
    TEST(candidate.phi[i] > 0.0);
    max_delta = std::max(max_delta, std::fabs(reference.phi[i] -
                                             candidate.phi[i]));
    TEST(soft_equiv(reference.phi[i], candidate.phi[i], 1.0e-6));
  }
  std::cout << "SI sweeps = " << reference.sweeps
            << ", GMRES sweeps = " << candidate.sweeps
            << ", max |delta phi| = " << max_delta << std::endl;
  return 0;
}

std::vector<std::string> moc_equations()
{
  std::vector<std::string> equations;
  equations.push_back("scmoc");
  equations.push_back("ddmoc");
  return equations;
}

} // namespace

//----------------------------------------------------------------------------//
int test_MOCFixedSource_wg_gmres_matches_si(int argc, char *argv[])
{
  for (const auto &equation: moc_equations())
  {
    MOCSolution si = solve_moc(equation, "SI", "GS");
    MOCSolution gmres = solve_moc(equation, "GMRES", "GS");
    TEST(compare_flux(si, gmres) == 0);
  }
  return 0;
}

//----------------------------------------------------------------------------//
int test_MOCFixedSource_outer_gmres_matches_si(int argc, char *argv[])
{
  for (const auto &equation: moc_equations())
  {
    MOCSolution si = solve_moc(equation, "SI", "GS");
    MOCSolution gmres = solve_moc(equation, "SI", "GMRES");
    TEST(compare_flux(si, gmres) == 0);
  }
  return 0;
}

//----------------------------------------------------------------------------//
int test_MOCFixedSource_3d_wg_gmres_matches_si(int argc, char *argv[])
{
  for (const auto &equation: moc_equations())
  {
    MOCSolution si = solve_moc_3d(equation, "SI", "GS");
    MOCSolution gmres = solve_moc_3d(equation, "GMRES", "GS");
    TEST(compare_flux(si, gmres) == 0);
  }
  return 0;
}

//----------------------------------------------------------------------------//
//              end of test_MOCFixedSource.cc
//----------------------------------------------------------------------------//
