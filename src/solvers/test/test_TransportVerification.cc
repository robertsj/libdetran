//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  test_TransportVerification.cc
 *  @brief Analytic homogeneous transport verification tests.
 */
//----------------------------------------------------------------------------//

#define TEST_LIST                                                   \
        FUNC(test_TransportVerification_fixed_reflective)           \
        FUNC(test_TransportVerification_fixed_periodic_x)           \
        FUNC(test_TransportVerification_fixed_periodic_xy)          \
        FUNC(test_TransportVerification_fixed_reflect_vacuum)       \
        FUNC(test_TransportVerification_critical_sood_infinite)

#include "TestDriver.hh"
#include "solvers/FixedSourceManager.hh"
#include "solvers/EigenvalueManager.hh"
#include "external_source/ConstantSource.hh"
#include "geometry/Mesh2D.hh"
#include "material/Material.hh"
#include "callow/utils/Initialization.hh"
#include <algorithm>
#include <cmath>
#include <iomanip>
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

struct Method
{
  std::string name;
  std::string equation;
};

struct BoundaryCase
{
  std::string name;
  std::string west;
  std::string east;
  std::string south;
  std::string north;
};

struct FixedSolution
{
  State::moments_type phi;
  int sweeps;
};

struct ErrorMetrics
{
  double max_abs;
  double max_rel;
};

const Method SN_DD = {"SN-DD", "dd"};
const Method SN_SC = {"SN-SC", "sc"};
const Method MOC_SC = {"MOC-SC", "scmoc"};
const Method MOC_DD = {"MOC-DD", "ddmoc"};

const double FIXED_SIGMA_T = 1.0;
const double FIXED_SIGMA_S = 0.4;
const double FIXED_SIGMA_A = FIXED_SIGMA_T - FIXED_SIGMA_S;
const double SOURCE_STRENGTH = 0.75;
const double EXACT_FIXED_FLUX = SOURCE_STRENGTH / FIXED_SIGMA_A;

// Sood et al., LA-13511, Table V: one-group U-235(a) infinite medium.
const double SOOD_U235_NU = 2.70;
const double SOOD_U235_SIGMA_F = 0.065280;
const double SOOD_U235_SIGMA_T = 0.32640;
const double SOOD_U235_SIGMA_S = 0.248064;
const double SOOD_U235_SIGMA_A = SOOD_U235_SIGMA_T - SOOD_U235_SIGMA_S;
const double SOOD_U235_NU_SIGMA_F = SOOD_U235_NU * SOOD_U235_SIGMA_F;
const double SOOD_U235_K_INF = SOOD_U235_NU_SIGMA_F / SOOD_U235_SIGMA_A;

Material::SP_material homogeneous_fixed_material()
{
  Material::SP_material material(new Material(1, 1, "homogeneous_fixed"));
  material->set_sigma_t(0, 0, FIXED_SIGMA_T);
  material->set_sigma_s(0, 0, 0, FIXED_SIGMA_S);
  material->set_sigma_f(0, 0, 0.0);
  material->compute_sigma_a();
  material->compute_diff_coef();
  material->finalize();
  return material;
}

Material::SP_material homogeneous_critical_material()
{
  Material::SP_material material(new Material(1, 1, "sood_u235_infinite"));
  material->set_sigma_t(0, 0, SOOD_U235_SIGMA_T);
  material->set_sigma_s(0, 0, 0, SOOD_U235_SIGMA_S);
  material->set_sigma_f(0, 0, SOOD_U235_SIGMA_F);
  material->set_nu(0, 0, SOOD_U235_NU);
  material->set_chi(0, 0, 1.0);
  material->compute_sigma_a();
  material->compute_diff_coef();
  material->finalize();
  return material;
}

Mesh::SP_mesh square_mesh(int n)
{
  vec_dbl edges(n + 1, 0.0);
  for (int i = 0; i <= n; ++i)
    edges[i] = static_cast<double>(i) / n;
  vec_int material_map(n * n, 0);
  return Mesh::SP_mesh(new Mesh2D(edges, edges, material_map));
}

InputDB::SP_input solver_db(const std::string &name)
{
  InputDB::SP_input db(new InputDB(name));
  db->put<std::string>("linear_solver_type", "gmres");
  db->put<double>("linear_solver_atol", 1.0e-12);
  db->put<double>("linear_solver_rtol", 1.0e-12);
  db->put<int>("linear_solver_maxit", 300);
  db->put<int>("linear_solver_gmres_restart", 20);
  db->put<int>("linear_solver_monitor_level", 0);
  return db;
}

InputDB::SP_input transport_input(const Method &method,
                                  const BoundaryCase &bc,
                                  int n)
{
  InputDB::SP_input input(new InputDB("transport_verification"));
  input->put<int>("number_groups", 1);
  input->put<std::string>("equation", method.equation);

  input->put<std::string>("bc_west", bc.west);
  input->put<std::string>("bc_east", bc.east);
  input->put<std::string>("bc_south", bc.south);
  input->put<std::string>("bc_north", bc.north);

  input->put<std::string>("quad_type", "u-u");
  input->put<int>("quad_number_polar_octant", 2);
  input->put<int>("quad_number_azimuth_octant", 2);

  input->put<double>("tracker_maximum_spacing", 1.0 / n);
  input->put<int>("tracker_minimum_number", n);
  input->put<std::string>("tracker_spatial_quad_type", "uniform");

  input->put<std::string>("inner_solver", "SI");
  input->put<double>("inner_tolerance", 1.0e-12);
  input->put<int>("inner_max_iters", 1000);
  input->put<int>("inner_print_level", 0);
  input->put<InputDB::SP_input>("inner_solver_db", solver_db("inner_solver_db"));

  input->put<std::string>("outer_solver", "GS");
  input->put<double>("outer_tolerance", 1.0e-12);
  input->put<int>("outer_max_iters", 1000);
  input->put<int>("outer_print_level", 0);
  input->put<int>("outer_krylov_group_cutoff", 0);
  input->put<InputDB::SP_input>("outer_solver_db", solver_db("outer_solver_db"));

  return input;
}

InputDB::SP_input eigen_input(const Method &method,
                              const BoundaryCase &bc,
                              int n)
{
  InputDB::SP_input input = transport_input(method, bc, n);
  input->put<std::string>("problem_type", "eigenvalue");
  input->put<std::string>("eigen_solver", "PI");
  input->put<double>("eigen_tolerance", 1.0e-11);
  input->put<int>("eigen_max_iters", 300);
  input->put<int>("eigen_print_level", 0);
  input->put<int>("eigen_print_interval", 100);
  return input;
}

FixedSolution solve_fixed(const Method &method,
                          const BoundaryCase &bc,
                          int n)
{
  InputDB::SP_input input = transport_input(method, bc, n);
  Material::SP_material material = homogeneous_fixed_material();
  Mesh::SP_mesh mesh = square_mesh(n);

  FixedSourceManager<_2D> manager(input, material, mesh);
  manager.setup();

  ConstantSource::SP_externalsource source(
      new ConstantSource(1, mesh, SOURCE_STRENGTH, manager.quadrature()));
  manager.set_source(source);

  Insist(manager.set_solver(), "fixed-source solver setup failed.");
  Insist(manager.solve(), "fixed-source solve failed.");

  FixedSolution solution;
  solution.phi = manager.state()->phi(0);
  solution.sweeps = manager.number_sweeps();
  return solution;
}

double solve_k(const Method &method,
               const BoundaryCase &bc,
               int n,
               State::moments_type &phi)
{
  InputDB::SP_input input = eigen_input(method, bc, n);
  Material::SP_material material = homogeneous_critical_material();
  Mesh::SP_mesh mesh = square_mesh(n);

  EigenvalueManager<_2D> manager(input, material, mesh);
  Insist(manager.solve(), "eigenvalue solve failed.");

  phi = manager.state()->phi(0);
  return manager.state()->eigenvalue();
}

ErrorMetrics compare_to_exact(const State::moments_type &phi, double exact)
{
  ErrorMetrics metrics = {0.0, 0.0};
  for (detran_utilities::size_t i = 0; i < phi.size(); ++i)
  {
    Insist(std::isfinite(phi[i]), "non-finite scalar flux.");
    metrics.max_abs = std::max(metrics.max_abs, std::fabs(phi[i] - exact));
    metrics.max_rel = std::max(metrics.max_rel,
                               std::fabs(phi[i] - exact) / std::fabs(exact));
  }
  return metrics;
}

ErrorMetrics compare_fields(const State::moments_type &reference,
                            const State::moments_type &candidate)
{
  Insist(reference.size() == candidate.size(), "field sizes differ.");
  ErrorMetrics metrics = {0.0, 0.0};
  for (detran_utilities::size_t i = 0; i < reference.size(); ++i)
  {
    Insist(std::isfinite(reference[i]), "non-finite reference flux.");
    Insist(std::isfinite(candidate[i]), "non-finite candidate flux.");
    const double abs_delta = std::fabs(reference[i] - candidate[i]);
    const double rel_delta = abs_delta / std::max(std::fabs(reference[i]), 1.0e-14);
    metrics.max_abs = std::max(metrics.max_abs, abs_delta);
    metrics.max_rel = std::max(metrics.max_rel, rel_delta);
  }
  return metrics;
}

ErrorMetrics flatness(const State::moments_type &phi)
{
  Insist(phi.size() > 0, "empty scalar flux.");
  const auto bounds = std::minmax_element(phi.begin(), phi.end());
  ErrorMetrics metrics = {std::fabs(*bounds.second - *bounds.first), 0.0};
  const double scale = std::max(std::fabs(*bounds.second), 1.0e-14);
  metrics.max_rel = metrics.max_abs / scale;
  return metrics;
}

void print_fixed_row(const BoundaryCase &bc,
                     const Method &method,
                     const ErrorMetrics &exact_error,
                     int sweeps)
{
  std::cout << std::scientific << std::setprecision(6)
            << "fixed_source," << bc.name << "," << method.name
            << ",exact_abs=" << exact_error.max_abs
            << ",exact_rel=" << exact_error.max_rel
            << ",sweeps=" << sweeps << std::endl;
}

void print_delta_row(const std::string &problem,
                     const BoundaryCase &bc,
                     const std::string &comparison,
                     const ErrorMetrics &delta)
{
  std::cout << std::scientific << std::setprecision(6)
            << problem << "," << bc.name << "," << comparison
            << ",delta_abs=" << delta.max_abs
            << ",delta_rel=" << delta.max_rel << std::endl;
}

void print_k_row(const BoundaryCase &bc,
                 const Method &method,
                 double k,
                 const ErrorMetrics &shape)
{
  std::cout << std::scientific << std::setprecision(6)
            << "criticality," << bc.name << "," << method.name
            << ",k=" << k
            << ",k_abs_error=" << std::fabs(k - SOOD_U235_K_INF)
            << ",shape_abs=" << shape.max_abs
            << ",shape_rel=" << shape.max_rel << std::endl;
}

int check_closed_fixed_case(const BoundaryCase &bc)
{
  const int n = 4;
  const std::vector<Method> methods = {SN_DD, SN_SC, MOC_DD, MOC_SC};
  std::vector<FixedSolution> solutions;

  for (const auto &method: methods)
  {
    FixedSolution solution = solve_fixed(method, bc, n);
    ErrorMetrics exact_error = compare_to_exact(solution.phi,
                                                EXACT_FIXED_FLUX);
    print_fixed_row(bc, method, exact_error, solution.sweeps);
    TEST(exact_error.max_abs < 5.0e-8);
    TEST(exact_error.max_rel < 5.0e-8);
    solutions.push_back(solution);
  }

  ErrorMetrics dd_sc = compare_fields(solutions[0].phi, solutions[1].phi);
  ErrorMetrics dd_moc = compare_fields(solutions[0].phi, solutions[2].phi);
  ErrorMetrics sc_moc = compare_fields(solutions[1].phi, solutions[3].phi);
  print_delta_row("fixed_source", bc, "SN-DD_vs_SN-SC", dd_sc);
  print_delta_row("fixed_source", bc, "SN-DD_vs_MOC-DD", dd_moc);
  print_delta_row("fixed_source", bc, "SN-SC_vs_MOC-SC", sc_moc);
  TEST(dd_sc.max_abs < 5.0e-8);
  TEST(dd_moc.max_abs < 5.0e-8);
  TEST(sc_moc.max_abs < 5.0e-8);
  return 0;
}

int check_consistency_case(const BoundaryCase &bc)
{
  const int levels[] = {4, 8, 16};
  ErrorMetrics first_delta = {0.0, 0.0};
  ErrorMetrics last_delta = {0.0, 0.0};
  ErrorMetrics dd_first_delta = {0.0, 0.0};
  ErrorMetrics dd_last_delta = {0.0, 0.0};

  for (int i = 0; i < 3; ++i)
  {
    const int n = levels[i];
    FixedSolution sn_sc = solve_fixed(SN_SC, bc, n);
    FixedSolution moc_sc = solve_fixed(MOC_SC, bc, n);
    FixedSolution sn_dd = solve_fixed(SN_DD, bc, n);
    FixedSolution moc_dd = solve_fixed(MOC_DD, bc, n);
    ErrorMetrics delta = compare_fields(sn_sc.phi, moc_sc.phi);
    ErrorMetrics dd_delta = compare_fields(sn_dd.phi, moc_dd.phi);
    if (i == 0) first_delta = delta;
    if (i == 2) last_delta = delta;
    if (i == 0) dd_first_delta = dd_delta;
    if (i == 2) dd_last_delta = dd_delta;

    std::cout << std::scientific << std::setprecision(6)
              << "fixed_source," << bc.name
              << ",SN-SC_vs_MOC-SC,n=" << n
              << ",delta_abs=" << delta.max_abs
              << ",delta_rel=" << delta.max_rel
              << ",sn_sweeps=" << sn_sc.sweeps
              << ",moc_sweeps=" << moc_sc.sweeps << std::endl;
    std::cout << std::scientific << std::setprecision(6)
              << "fixed_source," << bc.name
              << ",SN-DD_vs_MOC-DD,n=" << n
              << ",delta_abs=" << dd_delta.max_abs
              << ",delta_rel=" << dd_delta.max_rel
              << ",sn_sweeps=" << sn_dd.sweeps
              << ",moc_sweeps=" << moc_dd.sweeps << std::endl;
  }

  TEST(last_delta.max_abs < first_delta.max_abs);
  TEST(last_delta.max_rel < first_delta.max_rel);
  TEST(last_delta.max_rel < 2.0e-1);
  TEST(dd_last_delta.max_abs < dd_first_delta.max_abs);
  TEST(dd_last_delta.max_rel < dd_first_delta.max_rel);
  TEST(dd_last_delta.max_rel < 1.0e-1);
  return 0;
}

} // namespace

//----------------------------------------------------------------------------//
int test_TransportVerification_fixed_reflective(int argc, char *argv[])
{
  BoundaryCase bc = {"reflective_box",
                     "reflect", "reflect", "reflect", "reflect"};
  return check_closed_fixed_case(bc);
}

//----------------------------------------------------------------------------//
int test_TransportVerification_fixed_periodic_x(int argc, char *argv[])
{
  BoundaryCase bc = {"periodic_x_reflect_y",
                     "periodic", "periodic", "reflect", "reflect"};
  return check_closed_fixed_case(bc);
}

//----------------------------------------------------------------------------//
int test_TransportVerification_fixed_periodic_xy(int argc, char *argv[])
{
  BoundaryCase bc = {"periodic_xy",
                     "periodic", "periodic", "periodic", "periodic"};
  return check_closed_fixed_case(bc);
}

//----------------------------------------------------------------------------//
int test_TransportVerification_fixed_reflect_vacuum(int argc, char *argv[])
{
  BoundaryCase bc = {"reflect_vacuum",
                     "reflect", "vacuum", "reflect", "vacuum"};
  return check_consistency_case(bc);
}

//----------------------------------------------------------------------------//
int test_TransportVerification_critical_sood_infinite(int argc, char *argv[])
{
  const int n = 4;
  BoundaryCase bc = {"sood_u235_infinite_reflective",
                     "reflect", "reflect", "reflect", "reflect"};

  State::moments_type sn_phi;
  State::moments_type moc_phi;
  State::moments_type moc_dd_phi;
  const double sn_k = solve_k(SN_SC, bc, n, sn_phi);
  const double moc_k = solve_k(MOC_SC, bc, n, moc_phi);
  const double moc_dd_k = solve_k(MOC_DD, bc, n, moc_dd_phi);

  ErrorMetrics sn_shape = flatness(sn_phi);
  ErrorMetrics moc_shape = flatness(moc_phi);
  ErrorMetrics moc_dd_shape = flatness(moc_dd_phi);
  ErrorMetrics sn_moc_shape = compare_fields(sn_phi, moc_phi);
  ErrorMetrics sn_moc_dd_shape = compare_fields(sn_phi, moc_dd_phi);
  print_k_row(bc, SN_SC, sn_k, sn_shape);
  print_k_row(bc, MOC_SC, moc_k, moc_shape);
  print_k_row(bc, MOC_DD, moc_dd_k, moc_dd_shape);
  print_delta_row("criticality", bc, "SN-SC_vs_MOC-SC_shape",
                  sn_moc_shape);
  print_delta_row("criticality", bc, "SN-SC_vs_MOC-DD_shape",
                  sn_moc_dd_shape);

  TEST(std::fabs(SOOD_U235_K_INF - 2.25) < 5.0e-14);
  TEST(std::fabs(sn_k - SOOD_U235_K_INF) < 5.0e-8);
  TEST(std::fabs(moc_k - SOOD_U235_K_INF) < 5.0e-8);
  TEST(std::fabs(moc_dd_k - SOOD_U235_K_INF) < 5.0e-8);
  TEST(std::fabs(sn_k - moc_k) < 5.0e-8);
  TEST(std::fabs(sn_k - moc_dd_k) < 5.0e-8);
  TEST(sn_shape.max_rel < 5.0e-8);
  TEST(moc_shape.max_rel < 5.0e-8);
  TEST(moc_dd_shape.max_rel < 5.0e-8);
  return 0;
}

//----------------------------------------------------------------------------//
//              end of test_TransportVerification.cc
//----------------------------------------------------------------------------//
