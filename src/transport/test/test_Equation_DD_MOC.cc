//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  test_Equation_DD_MOC.cc
 *  @brief Test of Equation_DD_MOC.
 */
//----------------------------------------------------------------------------//

#define TEST_LIST                     \
        FUNC(test_Equation_DD_MOC)

#include "utilities/TestDriver.hh"
#include "transport/Equation_DD_MOC.hh"
#include "angle/ProductQuadratureAP.hh"
#include "geometry/Mesh2D.hh"
#include "material/Material.hh"

using namespace detran;
using namespace detran_angle;
using namespace detran_geometry;
using namespace detran_material;
using namespace detran_test;
using namespace detran_utilities;

int main(int argc, char *argv[])
{
  RUN(argc, argv);
}

//----------------------------------------------------------------------------//
int test_Equation_DD_MOC(int argc, char *argv[])
{
  Material::SP_material material(new Material(1, 1, "dd_moc"));
  material->set_sigma_t(0, 0, 1.25);
  material->compute_sigma_a();
  material->finalize();

  vec_dbl edges(2, 0.0);
  edges[1] = 1.0;
  vec_int mat_map(1, 0);
  Mesh::SP_mesh mesh(new Mesh2D(edges, edges, mat_map));

  ProductQuadrature::SP_quadrature quadrature(new Product_U_U(2, 1, 1));
  Equation_DD_MOC equation(mesh, material, quadrature, true);
  equation.setup_group(0);
  equation.setup_octant(0);
  equation.setup_azimuth(0);
  equation.setup_polar(0);

  Equation_DD_MOC::moments_type phi(mesh->number_cells(), 0.0);
  Equation_DD_MOC::angular_flux_type psi(mesh->number_cells(), 0.0);
  Equation_DD_MOC::moments_type source(mesh->number_cells(), 0.80);

  const double length = 0.60;
  const double width = 0.25;
  const double psi_incident = 0.20;
  double psi_in = psi_incident;
  double psi_out = 0.0;

  equation.solve(0, length, width, source, psi_in, psi_out, phi, psi);

  const double optical_length = length / quadrature->sin_theta(0);
  const double coef = 2.0 / optical_length;
  const double expected_average =
      (source[0] + coef * psi_incident) / (1.25 + coef);
  const double expected_out = 2.0 * expected_average - psi_incident;
  const double expected_contribution =
      expected_average * width * length / mesh->volume(0);
  const double expected_phi = quadrature->weight(0) * expected_contribution;

  TEST(soft_equiv(psi_out, expected_out));
  TEST(soft_equiv(equation.last_segment_angular_flux(), expected_average));
  TEST(soft_equiv(equation.last_segment_optical_length(), optical_length));
  TEST(soft_equiv(phi[0], expected_phi));
  TEST(soft_equiv(psi[0], expected_contribution));

  return 0;
}

//----------------------------------------------------------------------------//
//              end of test_Equation_DD_MOC.cc
//----------------------------------------------------------------------------//
