//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  test_BoundaryMOC.cc
 *  @brief Test of BoundaryMOC track pairing and interpolation.
 */
//----------------------------------------------------------------------------//

#define TEST_LIST                         \
        FUNC(test_BoundaryMOC_reflect)    \
        FUNC(test_BoundaryMOC_interpolate)\
        FUNC(test_BoundaryMOC_periodic)   \
        FUNC(test_BoundaryMOC_rotational) \
        FUNC(test_BoundaryMOC_angle_update_filter)\
        FUNC(test_BoundaryMOC_psi_reflect_round_trip)\
        FUNC(test_BoundaryMOC_psi_periodic_round_trip)\
        FUNC(test_BoundaryMOC_psi_rotational_round_trip)\
        FUNC(test_BoundaryMOC_psi_noncyclic_selection)\
        FUNC(test_BoundaryMOC_fixed)      \
        FUNC(test_BoundaryMOC_3d_reflect_exact)\
        FUNC(test_BoundaryMOC_3d_barycentric)\
        FUNC(test_BoundaryMOC_generated_reflective_tracks_have_feeds)

#include "TestDriver.hh"
#include "boundary/BoundaryMOC.hh"
#include "boundary/FixedBoundaryMOC.hh"
#include "geometry/Geometry.hh"
#include "geometry/Mesh2D.hh"
#include "geometry/Mesh3D.hh"
#include "geometry/TrackCollection.hh"
#include "geometry/Tracker.hh"
#include "angle/ProductQuadratureAP.hh"
#include "utilities/SoftEquivalence.hh"
#include <memory>

using namespace detran;
using namespace detran_angle;
using namespace detran_geometry;
using namespace detran_utilities;
using namespace detran_test;

int main(int argc, char *argv[])
{
  RUN(argc, argv);
}

namespace
{

InputDB::SP_input input_with_bc(const std::string &west)
{
  InputDB::SP_input input(new InputDB());
  input->put<int>("number_groups", 1);
  input->put<std::string>("bc_west", west);
  return input;
}

Mesh::SP_mesh unit_mesh()
{
  vec_dbl edges(2, 0.0);
  edges[1] = 1.0;
  vec_int mat(1, 0);
  return Mesh::SP_mesh(new Mesh2D(edges, edges, mat));
}

Mesh::SP_mesh unit_mesh3d()
{
  vec_dbl edges(2, 0.0);
  edges[1] = 1.0;
  vec_int mat(1, 0);
  return Mesh::SP_mesh(new Mesh3D(edges, edges, edges, mat));
}

ProductQuadrature::SP_quadrature product_quad()
{
  return std::make_shared<Product_U_U>(2, 1, 1);
}

ProductQuadrature::SP_quadrature product_quad3d()
{
  return std::make_shared<Product_U_U>(3, 1, 1);
}

InputDB::SP_input reflected_tracking_input()
{
  InputDB::SP_input input(new InputDB());
  input->put<int>("number_groups", 1);
  input->put<std::string>("bc_west", "reflect");
  input->put<std::string>("bc_east", "reflect");
  input->put<std::string>("bc_south", "reflect");
  input->put<std::string>("bc_north", "reflect");
  input->put<double>("tracker_maximum_spacing", 0.04);
  input->put<int>("tracker_minimum_number", 1);
  input->put<std::string>("tracker_spatial_quad_type", "uniform");
  return input;
}

Track::SP_track track(double x0, double y0, double x1, double y1)
{
  return std::make_shared<Track>(Point(x0, y0, 0.0),
                                 Point(x1, y1, 0.0),
                                 1.0);
}

Track::SP_track track3(double x0, double y0, double z0,
                       double x1, double y1, double z1)
{
  return std::make_shared<Track>(Point(x0, y0, z0),
                                 Point(x1, y1, z1),
                                 1.0);
}

TrackCollection::SP_trackcollection two_west_tracks()
{
  TrackCollection::map_track tracks;
  tracks[TrackCollection::key_type(0, 0)].push_back(track(0.0, 0.25, 1.0, 0.25));
  tracks[TrackCollection::key_type(0, 0)].push_back(track(0.0, 0.75, 1.0, 0.75));
  return std::make_shared<TrackCollection>(tracks);
}

} // namespace

//----------------------------------------------------------------------------//
int test_BoundaryMOC_reflect(int argc, char *argv[])
{
  TrackCollection::map_track tracks;
  tracks[TrackCollection::key_type(0, 0)].push_back(track(0.0, 0.25, 1.0, 0.25));
  tracks[TrackCollection::key_type(1, 0)].push_back(track(1.0, 0.25, 0.0, 0.25));
  auto collection = std::make_shared<TrackCollection>(tracks);

  BoundaryMOC<_2D> boundary(input_with_bc("reflect"),
                            unit_mesh(),
                            product_quad(),
                            collection);

  TEST(boundary.side_indices(Mesh::WEST).size() == 1);

  BoundaryMOC<_2D>::size_t o = 99;
  BoundaryMOC<_2D>::size_t a = 99;
  BoundaryMOC<_2D>::size_t t = 99;
  boundary.feed_from(0, 0, 0, o, a, t);
  TEST(o == 1);
  TEST(a == 0);
  TEST(t == 0);
  TEST(boundary.feed_terms(0, 0, 0).size() == 1);
  TEST(soft_equiv(boundary.feed_terms(0, 0, 0)[0].weight, 1.0));
  TEST(boundary.feed_terms(0, 0, 0)[0].exact);

  boundary(0, 1, 0, BoundaryMOC<_2D>::OUT, 0) = 4.25;
  boundary.update(0);
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 0), 4.25));

  boundary.clear(0);
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 0), 0.0));
  TEST(soft_equiv(boundary(0, 1, 0, BoundaryMOC<_2D>::OUT, 0), 0.0));
  return 0;
}

//----------------------------------------------------------------------------//
int test_BoundaryMOC_interpolate(int argc, char *argv[])
{
  TrackCollection::map_track tracks;
  tracks[TrackCollection::key_type(0, 0)].push_back(track(0.0, 0.50, 1.0, 0.50));
  tracks[TrackCollection::key_type(1, 0)].push_back(track(1.0, 0.25, 0.0, 0.25));
  tracks[TrackCollection::key_type(1, 0)].push_back(track(1.0, 0.75, 0.0, 0.75));
  auto collection = std::make_shared<TrackCollection>(tracks);

  BoundaryMOC<_2D> boundary(input_with_bc("reflect"),
                            unit_mesh(),
                            product_quad(),
                            collection);

  const auto &terms = boundary.feed_terms(0, 0, 0);
  TEST(terms.size() == 2);
  TEST(terms[0].octant == 1);
  TEST(terms[0].track == 0);
  TEST(soft_equiv(terms[0].weight, 0.5));
  TEST(!terms[0].exact);
  TEST(terms[1].octant == 1);
  TEST(terms[1].track == 1);
  TEST(soft_equiv(terms[1].weight, 0.5));
  TEST(!terms[1].exact);

  boundary(0, 1, 0, BoundaryMOC<_2D>::OUT, 0) = 2.0;
  boundary(0, 1, 0, BoundaryMOC<_2D>::OUT, 1) = 6.0;
  boundary.update(0);
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 0), 4.0));
  return 0;
}

//----------------------------------------------------------------------------//
int test_BoundaryMOC_periodic(int argc, char *argv[])
{
  TrackCollection::map_track tracks;
  tracks[TrackCollection::key_type(0, 0)].push_back(track(0.0, 0.50, 0.50, 1.0));
  tracks[TrackCollection::key_type(0, 0)].push_back(track(0.25, 0.0, 1.0, 0.75));
  tracks[TrackCollection::key_type(0, 0)].push_back(track(0.75, 0.0, 1.0, 0.25));
  auto collection = std::make_shared<TrackCollection>(tracks);

  BoundaryMOC<_2D> boundary(input_with_bc("periodic"),
                            unit_mesh(),
                            product_quad(),
                            collection);

  const auto &terms = boundary.feed_terms(0, 0, 0);
  TEST(terms.size() == 2);
  TEST(soft_equiv(terms[0].weight, 0.5));
  TEST(soft_equiv(terms[1].weight, 0.5));

  boundary(0, 0, 0, BoundaryMOC<_2D>::OUT, terms[0].track) = 3.0;
  boundary(0, 0, 0, BoundaryMOC<_2D>::OUT, terms[1].track) = 7.0;
  boundary.update(0);
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 0), 5.0));
  return 0;
}

//----------------------------------------------------------------------------//
int test_BoundaryMOC_rotational(int argc, char *argv[])
{
  TrackCollection::map_track tracks;
  tracks[TrackCollection::key_type(0, 0)].push_back(track(0.0, 0.25, 1.0, 0.75));
  tracks[TrackCollection::key_type(3, 0)].push_back(track(0.75, 1.0, 0.25, 0.0));
  auto collection = std::make_shared<TrackCollection>(tracks);

  BoundaryMOC<_2D> boundary(input_with_bc("rotational"),
                            unit_mesh(),
                            product_quad(),
                            collection);

  const auto &terms = boundary.feed_terms(0, 0, 0);
  TEST(terms.size() == 1);
  TEST(terms[0].octant == 3);
  TEST(terms[0].track == 0);
  TEST(terms[0].exact);

  boundary(0, 3, 0, BoundaryMOC<_2D>::OUT, 0) = 8.0;
  boundary.update(0);
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 0), 8.0));
  return 0;
}

//----------------------------------------------------------------------------//
int test_BoundaryMOC_angle_update_filter(int argc, char *argv[])
{
  TrackCollection::map_track tracks;
  tracks[TrackCollection::key_type(0, 0)].push_back(track(0.0, 0.25, 1.0, 0.25));
  tracks[TrackCollection::key_type(1, 0)].push_back(track(1.0, 0.25, 0.0, 0.25));
  tracks[TrackCollection::key_type(2, 0)].push_back(track(1.0, 0.75, 0.0, 0.75));
  tracks[TrackCollection::key_type(3, 0)].push_back(track(0.0, 0.75, 1.0, 0.75));
  auto collection = std::make_shared<TrackCollection>(tracks);

  BoundaryMOC<_2D> boundary(input_with_bc("reflect"),
                            unit_mesh(),
                            product_quad(),
                            collection);

  boundary(0, 1, 0, BoundaryMOC<_2D>::OUT, 0) = 4.0;
  boundary(0, 2, 0, BoundaryMOC<_2D>::OUT, 0) = 9.0;

  boundary.update(0, 0, 0);
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 0), 4.0));
  TEST(soft_equiv(boundary(0, 3, 0, BoundaryMOC<_2D>::IN, 0), 0.0));

  boundary.update(0, 3, 0);
  TEST(soft_equiv(boundary(0, 3, 0, BoundaryMOC<_2D>::IN, 0), 9.0));
  return 0;
}

//----------------------------------------------------------------------------//
int test_BoundaryMOC_psi_reflect_round_trip(int argc, char *argv[])
{
  TrackCollection::map_track tracks;
  tracks[TrackCollection::key_type(0, 0)].push_back(track(0.0, 0.25, 1.0, 0.25));
  tracks[TrackCollection::key_type(0, 0)].push_back(track(0.0, 0.75, 1.0, 0.75));
  tracks[TrackCollection::key_type(1, 0)].push_back(track(1.0, 0.25, 0.0, 0.25));
  tracks[TrackCollection::key_type(1, 0)].push_back(track(1.0, 0.75, 0.0, 0.75));
  auto collection = std::make_shared<TrackCollection>(tracks);

  BoundaryMOC<_2D> boundary(input_with_bc("reflect"),
                            unit_mesh(),
                            product_quad(),
                            collection);

  TEST(boundary.boundary_flux_size(Mesh::WEST) == 4);
  TEST(boundary.boundary_flux_size(Mesh::EAST) == 4);

  vec_dbl values(4, -1.0);
  values[1] = 11.0;
  values[2] = 22.0;
  boundary.psi(0, &values[1],
               BoundaryMOC<_2D>::IN,
               BoundaryMOC<_2D>::SET,
               true);
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 0), 11.0));
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 1), 22.0));

  vec_dbl readback(4, -1.0);
  boundary.psi(0, &readback[1],
               BoundaryMOC<_2D>::IN,
               BoundaryMOC<_2D>::GET,
               true);
  TEST(soft_equiv(readback[0], -1.0));
  TEST(soft_equiv(readback[1], 11.0));
  TEST(soft_equiv(readback[2], 22.0));
  TEST(soft_equiv(readback[3], -1.0));

  values[1] = 33.0;
  values[2] = 44.0;
  boundary.psi(0, &values[1],
               BoundaryMOC<_2D>::OUT,
               BoundaryMOC<_2D>::SET,
               true);
  boundary.psi(0, &readback[1],
               BoundaryMOC<_2D>::OUT,
               BoundaryMOC<_2D>::GET,
               true);
  TEST(soft_equiv(readback[1], 33.0));
  TEST(soft_equiv(readback[2], 44.0));

  return 0;
}

//----------------------------------------------------------------------------//
int test_BoundaryMOC_psi_periodic_round_trip(int argc, char *argv[])
{
  TrackCollection::map_track tracks;
  tracks[TrackCollection::key_type(0, 0)].push_back(track(0.0, 0.50, 0.50, 1.0));
  tracks[TrackCollection::key_type(0, 0)].push_back(track(0.25, 0.0, 1.0, 0.75));
  tracks[TrackCollection::key_type(0, 0)].push_back(track(0.75, 0.0, 1.0, 0.25));
  auto collection = std::make_shared<TrackCollection>(tracks);

  BoundaryMOC<_2D> boundary(input_with_bc("periodic"),
                            unit_mesh(),
                            product_quad(),
                            collection);

  TEST(boundary.boundary_flux_size(Mesh::WEST) == 2);

  vec_dbl values(3, -1.0);
  values[1] = 12.0;
  boundary.psi(0, &values[1],
               BoundaryMOC<_2D>::IN,
               BoundaryMOC<_2D>::SET,
               true);

  vec_dbl readback(3, -1.0);
  boundary.psi(0, &readback[1],
               BoundaryMOC<_2D>::IN,
               BoundaryMOC<_2D>::GET,
               true);
  TEST(soft_equiv(readback[0], -1.0));
  TEST(soft_equiv(readback[1], 12.0));
  TEST(soft_equiv(readback[2], -1.0));

  const auto &terms = boundary.feed_terms(0, 0, 0);
  boundary(0, 0, 0, BoundaryMOC<_2D>::OUT, terms[0].track) = 4.0;
  boundary(0, 0, 0, BoundaryMOC<_2D>::OUT, terms[1].track) = 8.0;
  boundary.update(0);
  boundary.psi(0, &readback[1],
               BoundaryMOC<_2D>::IN,
               BoundaryMOC<_2D>::GET,
               true);
  TEST(soft_equiv(readback[1], 6.0));

  return 0;
}

//----------------------------------------------------------------------------//
int test_BoundaryMOC_psi_rotational_round_trip(int argc, char *argv[])
{
  TrackCollection::map_track tracks;
  tracks[TrackCollection::key_type(0, 0)].push_back(track(0.0, 0.25, 1.0, 0.75));
  tracks[TrackCollection::key_type(3, 0)].push_back(track(0.75, 1.0, 0.25, 0.0));
  auto collection = std::make_shared<TrackCollection>(tracks);

  BoundaryMOC<_2D> boundary(input_with_bc("rotational"),
                            unit_mesh(),
                            product_quad(),
                            collection);

  TEST(boundary.boundary_flux_size(Mesh::WEST) == 2);

  vec_dbl values(3, -1.0);
  values[1] = 5.5;
  boundary.psi(0, &values[1],
               BoundaryMOC<_2D>::IN,
               BoundaryMOC<_2D>::SET,
               true);

  vec_dbl readback(3, -1.0);
  boundary.psi(0, &readback[1],
               BoundaryMOC<_2D>::IN,
               BoundaryMOC<_2D>::GET,
               true);
  TEST(soft_equiv(readback[1], 5.5));

  boundary(0, 3, 0, BoundaryMOC<_2D>::OUT, 0) = 7.5;
  boundary.update(0);
  boundary.psi(0, &readback[1],
               BoundaryMOC<_2D>::IN,
               BoundaryMOC<_2D>::GET,
               true);
  TEST(soft_equiv(readback[1], 7.5));

  return 0;
}

//----------------------------------------------------------------------------//
int test_BoundaryMOC_psi_noncyclic_selection(int argc, char *argv[])
{
  {
    BoundaryMOC<_2D> boundary(input_with_bc("fixed"),
                              unit_mesh(),
                              product_quad(),
                              two_west_tracks());

    TEST(!boundary.has_reflective());
    TEST(boundary.boundary_flux_size(Mesh::WEST) == 4);

    vec_dbl values(4, -1.0);
    values[1] = 1.25;
    values[2] = 2.50;
    boundary.psi(0, &values[1],
                 BoundaryMOC<_2D>::IN,
                 BoundaryMOC<_2D>::SET,
                 true);
    TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 0), 0.0));
    TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 1), 0.0));

    vec_dbl readback(4, -1.0);
    boundary.psi(0, &readback[1],
                 BoundaryMOC<_2D>::IN,
                 BoundaryMOC<_2D>::GET,
                 true);
    TEST(soft_equiv(readback[1], -1.0));
    TEST(soft_equiv(readback[2], -1.0));

    boundary.psi(0, &values[1],
                 BoundaryMOC<_2D>::IN,
                 BoundaryMOC<_2D>::SET,
                 false);
    boundary.psi(0, &readback[1],
                 BoundaryMOC<_2D>::IN,
                 BoundaryMOC<_2D>::GET,
                 false);
    TEST(soft_equiv(readback[1], 1.25));
    TEST(soft_equiv(readback[2], 2.50));
  }

  {
    BoundaryMOC<_2D> boundary(input_with_bc("vacuum"),
                              unit_mesh(),
                              product_quad(),
                              two_west_tracks());

    TEST(!boundary.has_reflective());
    TEST(boundary.boundary_flux_size(Mesh::WEST) == 4);

    vec_dbl values(4, -1.0);
    values[1] = 3.25;
    values[2] = 4.50;
    boundary.psi(0, &values[1],
                 BoundaryMOC<_2D>::IN,
                 BoundaryMOC<_2D>::SET,
                 true);
    TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 0), 0.0));
    TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 1), 0.0));

    vec_dbl readback(4, -1.0);
    boundary.psi(0, &readback[1],
                 BoundaryMOC<_2D>::IN,
                 BoundaryMOC<_2D>::GET,
                 true);
    TEST(soft_equiv(readback[1], -1.0));
    TEST(soft_equiv(readback[2], -1.0));
  }

  return 0;
}

//----------------------------------------------------------------------------//
int test_BoundaryMOC_fixed(int argc, char *argv[])
{
  TrackCollection::map_track tracks;
  tracks[TrackCollection::key_type(0, 0)].push_back(track(0.0, 0.25, 1.0, 0.25));
  tracks[TrackCollection::key_type(0, 0)].push_back(track(0.0, 0.75, 1.0, 0.75));
  auto collection = std::make_shared<TrackCollection>(tracks);

  BoundaryMOC<_2D> boundary(input_with_bc("fixed"),
                            unit_mesh(),
                            product_quad(),
                            collection);

  auto fixed =
    std::dynamic_pointer_cast<FixedBoundaryMOC<_2D> >(boundary.bc(Mesh::WEST));
  TEST(fixed.get() != 0);
  TEST(boundary.side_indices(Mesh::WEST).size() == 2);

  (*fixed)(0, 0, 0, 0) = 1.25;
  (*fixed)(0, 0, 0, 1) = 2.50;
  boundary.set(0);
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 0), 1.25));
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 1), 2.50));

  boundary(0, 0, 0, BoundaryMOC<_2D>::OUT, 0) = 9.0;
  boundary.update(0);
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 0), 1.25));
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 1), 2.50));

  boundary.clear(0);
  boundary.set(0);
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 0), 1.25));
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 1), 2.50));

  boundary.clear_bc();
  boundary.clear(0);
  boundary.set(0);
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 0), 0.0));
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_2D>::IN, 1), 0.0));
  return 0;
}

//----------------------------------------------------------------------------//
int test_BoundaryMOC_3d_reflect_exact(int argc, char *argv[])
{
  TrackCollection::map_track tracks;
  tracks[TrackCollection::key_type(0, 0)].push_back(
      track3(0.0, 0.25, 0.25, 1.0, 0.75, 0.75));
  tracks[TrackCollection::key_type(1, 0)].push_back(
      track3(1.0, 0.75, 0.75, 0.0, 0.25, 0.25));
  auto collection = std::make_shared<TrackCollection>(tracks);

  BoundaryMOC<_3D> boundary(input_with_bc("reflect"),
                            unit_mesh3d(),
                            product_quad3d(),
                            collection);

  const auto &terms = boundary.feed_terms(0, 0, 0);
  TEST(terms.size() == 1);
  TEST(terms[0].octant == 1);
  TEST(terms[0].track == 0);
  TEST(terms[0].exact);

  boundary(0, 1, 0, BoundaryMOC<_3D>::OUT, 0) = 6.5;
  boundary.update(0, 0, 0);
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_3D>::IN, 0), 6.5));
  return 0;
}

//----------------------------------------------------------------------------//
int test_BoundaryMOC_3d_barycentric(int argc, char *argv[])
{
  TrackCollection::map_track tracks;
  tracks[TrackCollection::key_type(0, 0)].push_back(
      track3(0.0, 0.25, 0.25, 1.0, 0.75, 0.75));
  tracks[TrackCollection::key_type(1, 0)].push_back(
      track3(1.0, 0.50, 0.50, 0.0, 0.00, 0.00));
  tracks[TrackCollection::key_type(1, 0)].push_back(
      track3(1.0, 0.50, 0.50, 0.0, 1.00, 0.00));
  tracks[TrackCollection::key_type(1, 0)].push_back(
      track3(1.0, 0.50, 0.50, 0.0, 0.00, 1.00));
  auto collection = std::make_shared<TrackCollection>(tracks);

  BoundaryMOC<_3D> boundary(input_with_bc("reflect"),
                            unit_mesh3d(),
                            product_quad3d(),
                            collection);

  const auto &terms = boundary.feed_terms(0, 0, 0);
  TEST(terms.size() == 3);
  double total = 0.0;
  for (const auto &term: terms)
  {
    TEST(!term.exact);
    total += term.weight;
  }
  TEST(soft_equiv(total, 1.0));

  boundary(0, 1, 0, BoundaryMOC<_3D>::OUT, 0) = 10.0;
  boundary(0, 1, 0, BoundaryMOC<_3D>::OUT, 1) = 20.0;
  boundary(0, 1, 0, BoundaryMOC<_3D>::OUT, 2) = 30.0;
  boundary.update(0, 0, 0);
  TEST(soft_equiv(boundary(0, 0, 0, BoundaryMOC<_3D>::IN, 0), 17.5));
  return 0;
}

//----------------------------------------------------------------------------//
int test_BoundaryMOC_generated_reflective_tracks_have_feeds(int argc, char *argv[])
{
  auto input = reflected_tracking_input();
  vec_int fm(1, 7);
  vec_dbl edges(2, 0.0);
  edges[1] = 1.0;
  vec_int mat(1, 0);
  Mesh::SP_mesh mesh(new Mesh2D(fm, fm, edges, edges, mat));
  ProductQuadrature::SP_quadrature quadrature(new Product_U_U(2, 8, 2));

  Tracker tracker(input, quadrature);
  auto tracks = tracker.track(std::make_shared<Geometry>(mesh));

  BoundaryMOC<_2D> boundary(input, mesh, quadrature, tracks);
  for (int side = Mesh::WEST; side <= Mesh::NORTH; ++side)
  {
    const auto &indices = boundary.side_indices(side);
    TEST(indices.size() > 0);
    for (const auto &index: indices)
    {
      const detran_utilities::size_t o = index[0];
      const detran_utilities::size_t a = index[1];
      const detran_utilities::size_t t = index[2];
      const auto &terms = boundary.feed_terms(o, a, t);
      TEST(terms.size() > 0);
      double total = 0.0;
      for (const auto &term: terms)
        total += term.weight;
      TEST(soft_equiv(total, 1.0));
    }
  }
  return 0;
}

//----------------------------------------------------------------------------//
//              end of test_BoundaryMOC.cc
//----------------------------------------------------------------------------//
