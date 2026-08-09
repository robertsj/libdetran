//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  test_Sweeper3DMOC.cc
 *  @brief Test of the product-track 3-D MOC sweeper.
 */
//----------------------------------------------------------------------------//

#define TEST_LIST                     \
        FUNC(test_Sweeper3DMOC_basic) \
        FUNC(test_Sweeper3DMOC_dd_basic) \
        FUNC(test_Sweeper3DMOC_segment_flux_edit) \
        FUNC(test_Sweeper3DMOC_boundary_matrix)

#include "utilities/TestDriver.hh"
#include "transport/Sweeper3DMOC.hh"
#include "transport/Equation_DD_MOC.hh"
#include "transport/Equation_SC_MOC.hh"
#include "angle/MomentIndexer.hh"
#include "angle/MomentToDiscrete.hh"
#include "angle/ProductQuadratureAP.hh"
#include "boundary/BoundaryMOC.hh"
#include "boundary/FixedBoundaryMOC.hh"
#include "external_source/ConstantSource.hh"
#include "geometry/Geometry.hh"
#include "geometry/Mesh3D.hh"
#include "geometry/Point.hh"
#include "geometry/Segment.hh"
#include "geometry/Track.hh"
#include "geometry/TrackCollection.hh"
#include "geometry/Tracking.hh"
#include "material/Material.hh"
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

using namespace detran;
using namespace detran_angle;
using namespace detran_external_source;
using namespace detran_geometry;
using namespace detran_material;
using namespace detran_test;
using namespace detran_utilities;

int main(int argc, char *argv[])
{
  RUN(argc, argv);
}

namespace
{

InputDB::SP_input one_group_input()
{
  InputDB::SP_input input(new InputDB());
  input->put<int>("number_groups", 1);
  return input;
}

Mesh::SP_mesh one_cell_cube()
{
  vec_dbl edges(2, 0.0);
  edges[1] = 1.0;
  vec_int mat_map(1, 0);
  return Mesh::SP_mesh(new Mesh3D(edges, edges, edges, mat_map));
}

Material::SP_material one_group_absorber()
{
  Material::SP_material material(new Material(1, 1, "moc_absorber"));
  material->set_sigma_t(0, 0, 1.0);
  material->compute_sigma_a();
  material->finalize();
  return material;
}

Material::SP_material homogeneous_absorber(double sigma_t)
{
  Material::SP_material material(new Material(1, 1, "moc_absorber"));
  material->set_sigma_t(0, 0, sigma_t);
  material->compute_sigma_a();
  material->finalize();
  return material;
}

Mesh::SP_mesh diced_cuboid(int nx, int ny, int nz)
{
  vec_dbl x(nx + 1, 0.0);
  vec_dbl y(ny + 1, 0.0);
  vec_dbl z(nz + 1, 0.0);
  for (int i = 0; i <= nx; ++i)
    x[i] = static_cast<double>(i) / nx;
  for (int j = 0; j <= ny; ++j)
    y[j] = static_cast<double>(j) / ny;
  for (int k = 0; k <= nz; ++k)
    z[k] = 1.25 * static_cast<double>(k) / nz;
  vec_int mat_map(nx * ny * nz, 0);
  return Mesh::SP_mesh(new Mesh3D(x, y, z, mat_map));
}

InputDB::SP_input boundary_input_3d(const std::vector<std::string> &bc)
{
  InputDB::SP_input input = one_group_input();
  input->put<std::string>("bc_west",   bc[Mesh::WEST]);
  input->put<std::string>("bc_east",   bc[Mesh::EAST]);
  input->put<std::string>("bc_south",  bc[Mesh::SOUTH]);
  input->put<std::string>("bc_north",  bc[Mesh::NORTH]);
  input->put<std::string>("bc_bottom", bc[Mesh::BOTTOM]);
  input->put<std::string>("bc_top",    bc[Mesh::TOP]);
  return input;
}

Track::SP_track centered_track(double mu, double eta, double xi)
{
  const Point center(0.5, 0.5, 0.5);
  const Point omega(mu, eta, xi);

  double t_min = -std::numeric_limits<double>::infinity();
  double t_max =  std::numeric_limits<double>::infinity();
  for (int d = 0; d < 3; ++d)
  {
    double t0 = (0.0 - center[d]) / omega[d];
    double t1 = (1.0 - center[d]) / omega[d];
    if (t0 > t1)
      std::swap(t0, t1);
    t_min = std::max(t_min, t0);
    t_max = std::min(t_max, t1);
  }

  const Point enter = center + omega * t_min;
  const Point exit  = center + omega * t_max;
  const double length = distance(enter, exit);
  Track::SP_track track(new Track(enter, exit, 1.0 / length));
  track->add_segment(Segment(0, length));
  return track;
}

TrackCollection::SP_trackcollection octant_tracks(
    ProductQuadrature::SP_quadrature quadrature)
{
  TrackCollection::map_track tracks;
  for (detran_utilities::size_t o = 0; o < quadrature->number_octants(); ++o)
  {
    for (detran_utilities::size_t a = 0;
         a < quadrature->number_angles_octant(); ++a)
    {
      tracks[TrackCollection::key_type(o, a)].push_back(
          centered_track(quadrature->mu(o, a),
                         quadrature->eta(o, a),
                         quadrature->xi(o, a)));
    }
  }
  return TrackCollection::SP_trackcollection(new TrackCollection(tracks));
}

TrackCollection::SP_trackcollection generated_tracks_3d(
    Mesh::SP_mesh mesh,
    ProductQuadrature::SP_quadrature quadrature,
    double spacing)
{
  TrackingOptions options;
  options.spacing = spacing;
  options.minimum_tracks = 2;

  Tracker3D tracker;
  return tracker.track(std::make_shared<Geometry3D>(mesh),
                       DirectionSet3D::from_product_quadrature(quadrature),
                       options);
}

SweepSource<_3D>::SP_sweepsource unit_moment_source_3d(
    State::SP_state state,
    Mesh::SP_mesh mesh,
    ProductQuadrature::SP_quadrature quadrature,
    Material::SP_material material)
{
  MomentIndexer::SP_momentindexer indexer(new MomentIndexer(3, 0));
  MomentToDiscrete::SP_MtoD m2d(new MomentToDiscrete(indexer));
  m2d->build(quadrature);

  ConstantSource::SP_externalsource source_moment(
      new ConstantSource(1, mesh, 1.0, quadrature));

  SweepSource<_3D>::SP_sweepsource source(
      new SweepSource<_3D>(state, mesh, quadrature, material, m2d));
  source->set_moment_source(source_moment);
  source->set_discrete_external_source_flag(false);
  source->build_fixed(0);
  return source;
}

double fixed_value_3d(ProductQuadrature::SP_quadrature quadrature,
                      TrackCollection::SP_trackcollection tracks,
                      int side,
                      int o,
                      int a,
                      int t)
{
  const Point &p = tracks->track(o, a, t)->enter();
  return 1.0
       + 0.029 * (side + 1)
       + 0.067 * (o + 1)
       + 0.041 * (a + 1)
       + 0.009 * (t + 1)
       + 0.157 * p.x()
       + 0.181 * p.y()
       + 0.211 * p.z()
       + 0.101 * quadrature->mu(o, a)
       + 0.127 * quadrature->eta(o, a)
       + 0.149 * quadrature->xi(o, a);
}

int prescribe_fixed_3d(BoundaryMOC<_3D>::SP_boundary boundary,
                       ProductQuadrature::SP_quadrature quadrature,
                       TrackCollection::SP_trackcollection tracks,
                       int side)
{
  auto fixed =
    std::dynamic_pointer_cast<FixedBoundaryMOC<_3D> >(boundary->bc(side));
  TEST(fixed.get() != 0);
  TEST(boundary->side_indices(side).size() > 0);

  const auto &indices = boundary->side_indices(side);
  for (const auto &index: indices)
  {
    const int o = index[0];
    const int a = index[1];
    const int t = index[2];
    (*fixed)(0, o, a, t) = fixed_value_3d(quadrature, tracks, side, o, a, t);
  }
  return 0;
}

bool cyclic_type(const std::string &bc)
{
  return bc == "reflect" || bc == "periodic";
}

int check_cyclic_feeds_3d(BoundaryMOC<_3D>::SP_boundary boundary,
                          const std::vector<std::string> &bc)
{
  for (int side = Mesh::WEST; side <= Mesh::TOP; ++side)
  {
    if (!cyclic_type(bc[side]))
      continue;

    const auto &indices = boundary->side_indices(side);
    TEST(indices.size() > 0);
    for (const auto &index: indices)
    {
      const auto &terms = boundary->feed_terms(index[0], index[1], index[2]);
      TEST(terms.size() > 0);
      double total = 0.0;
      for (const auto &term: terms)
        total += term.weight;
      TEST(soft_equiv(total, 1.0));
    }
  }
  return 0;
}

template <class EQ>
int check_segment_edit_3d(
    const Sweeper3DMOC<EQ> &sweeper,
    Mesh::SP_mesh mesh,
    ProductQuadrature::SP_quadrature quadrature,
    TrackCollection::SP_trackcollection tracks,
    const State::moments_type &phi)
{
  const auto &records = sweeper.segment_flux();
  TEST(records.size() == tracks->number_segments());

  State::moments_type rebuilt(mesh->number_cells(), 0.0);
  for (const auto &record: records)
  {
    TEST(record.group == 0);
    TEST(record.region < mesh->number_cells());
    TEST(record.length > 0.0);
    TEST(record.optical_length > 0.0);
    TEST(record.spatial_weight > 0.0);
    TEST(std::isfinite(record.psi_in));
    TEST(std::isfinite(record.psi_out));
    TEST(std::isfinite(record.psi_average));
    TEST(record.psi_in >= 0.0);
    TEST(record.psi_out >= 0.0);
    TEST(record.psi_average >= 0.0);
    TEST(soft_equiv(record.optical_length, record.length));

    const double contribution =
      record.psi_average *
      record.spatial_weight *
      record.length /
      mesh->volume(record.region);
    rebuilt[record.region] += quadrature->weight(record.angle) * contribution;
  }

  for (detran_utilities::size_t cell = 0; cell < phi.size(); ++cell)
    TEST(soft_equiv(rebuilt[cell], phi[cell]));
  return 0;
}

int check_boundary_fluxes_3d(BoundaryMOC<_3D>::SP_boundary boundary,
                             TrackCollection::SP_trackcollection tracks)
{
  for (const auto &angle_tracks: tracks->tracks())
  {
    const int o = angle_tracks.first.first;
    const int a = angle_tracks.first.second;
    for (int t = 0; t < angle_tracks.second.size(); ++t)
    {
      TEST(std::isfinite((*boundary)(0, o, a, BoundaryMOC<_3D>::IN, t)));
      TEST(std::isfinite((*boundary)(0, o, a, BoundaryMOC<_3D>::OUT, t)));
      TEST((*boundary)(0, o, a, BoundaryMOC<_3D>::IN, t) >= 0.0);
      TEST((*boundary)(0, o, a, BoundaryMOC<_3D>::OUT, t) >= 0.0);
    }
  }
  return 0;
}

void enumerate_boundary_cases_3d(std::vector<std::string> &bc,
                                 int side,
                                 int fixed_side,
                                 std::vector<std::vector<std::string> > &cases)
{
  static const char *choices[] = {"vacuum", "reflect", "periodic"};
  if (side == 6)
  {
    cases.push_back(bc);
    return;
  }
  if (side == fixed_side)
  {
    bc[side] = "fixed";
    enumerate_boundary_cases_3d(bc, side + 1, fixed_side, cases);
    return;
  }
  for (int i = 0; i < 3; ++i)
  {
    bc[side] = choices[i];
    enumerate_boundary_cases_3d(bc, side + 1, fixed_side, cases);
  }
}

} // namespace

//----------------------------------------------------------------------------//
int test_Sweeper3DMOC_basic(int argc, char *argv[])
{
  typedef Sweeper3DMOC<Equation_SC_MOC> Sweeper_T;

  Sweeper_T::SP_input input = one_group_input();
  Sweeper_T::SP_mesh mesh = one_cell_cube();
  Sweeper_T::SP_material material = one_group_absorber();
  Sweeper_T::SP_quadrature quadrature(new Product_U_U(3, 1, 1));
  TrackCollection::SP_trackcollection tracks = octant_tracks(quadrature);

  Sweeper_T::SP_state state(new State(input, mesh, quadrature));
  BoundaryMOC<_3D>::SP_boundary moc_boundary(
      new BoundaryMOC<_3D>(input, mesh, quadrature, tracks));
  Sweeper_T::SP_boundary boundary = moc_boundary;

  MomentIndexer::SP_momentindexer indexer(new MomentIndexer(3, 0));
  MomentToDiscrete::SP_MtoD m2d(new MomentToDiscrete(indexer));
  m2d->build(quadrature);

  ConstantSource::SP_externalsource source_moment(
      new ConstantSource(1, mesh, 1.0, quadrature));

  Sweeper_T::SP_sweepsource source(
      new SweepSource<_3D>(state, mesh, quadrature, material, m2d));
  source->set_moment_source(source_moment);
  source->set_discrete_external_source_flag(false);
  source->build_fixed(0);

  Sweeper_T sweeper(input, mesh, material, quadrature, state, boundary, source);
  sweeper.setup_group(0);

  State::moments_type phi(mesh->number_cells(), 0.0);
  sweeper.sweep(phi);

  const double length = tracks->track(0, 0, 0)->segment(0).length();
  const double A = std::exp(-length);
  const double B = 1.0 - A;
  const double C = length - B;
  const double discrete_source = (*m2d)(0, 0, 0, 0);
  const double psi_average = C * discrete_source / length;
  const double expected_phi =
      quadrature->number_octants() * quadrature->weight(0) * psi_average;
  const double expected_outgoing = B * discrete_source;

  TEST(phi.size() == 1);
  TEST(soft_equiv(phi[0], expected_phi));
  for (detran_utilities::size_t o = 0; o < quadrature->number_octants(); ++o)
  {
    TEST(soft_equiv((*moc_boundary)(0, o, 0, BoundaryMOC<_3D>::OUT, 0),
                    expected_outgoing));
  }
  TEST(sweeper.number_sweeps() == 1);

  return 0;
}

//----------------------------------------------------------------------------//
int test_Sweeper3DMOC_dd_basic(int argc, char *argv[])
{
  typedef Sweeper3DMOC<Equation_DD_MOC> Sweeper_T;

  Sweeper_T::SP_input input = one_group_input();
  Sweeper_T::SP_mesh mesh = one_cell_cube();
  Sweeper_T::SP_material material = one_group_absorber();
  Sweeper_T::SP_quadrature quadrature(new Product_U_U(3, 1, 1));
  TrackCollection::SP_trackcollection tracks = octant_tracks(quadrature);

  Sweeper_T::SP_state state(new State(input, mesh, quadrature));
  BoundaryMOC<_3D>::SP_boundary moc_boundary(
      new BoundaryMOC<_3D>(input, mesh, quadrature, tracks));
  Sweeper_T::SP_boundary boundary = moc_boundary;

  MomentIndexer::SP_momentindexer indexer(new MomentIndexer(3, 0));
  MomentToDiscrete::SP_MtoD m2d(new MomentToDiscrete(indexer));
  m2d->build(quadrature);

  ConstantSource::SP_externalsource source_moment(
      new ConstantSource(1, mesh, 1.0, quadrature));

  Sweeper_T::SP_sweepsource source(
      new SweepSource<_3D>(state, mesh, quadrature, material, m2d));
  source->set_moment_source(source_moment);
  source->set_discrete_external_source_flag(false);
  source->build_fixed(0);

  Sweeper_T sweeper(input, mesh, material, quadrature, state, boundary, source);
  sweeper.setup_group(0);

  State::moments_type phi(mesh->number_cells(), 0.0);
  sweeper.sweep(phi);

  const double length = tracks->track(0, 0, 0)->segment(0).length();
  const double coef = 2.0 / length;
  const double discrete_source = (*m2d)(0, 0, 0, 0);
  const double psi_average = discrete_source / (1.0 + coef);
  const double expected_phi =
      quadrature->number_octants() * quadrature->weight(0) * psi_average;
  const double expected_outgoing = 2.0 * psi_average;

  TEST(phi.size() == 1);
  TEST(soft_equiv(phi[0], expected_phi));
  for (detran_utilities::size_t o = 0; o < quadrature->number_octants(); ++o)
  {
    TEST(soft_equiv((*moc_boundary)(0, o, 0, BoundaryMOC<_3D>::OUT, 0),
                    expected_outgoing));
  }
  TEST(check_segment_edit_3d(sweeper, mesh, quadrature, tracks, phi) == 0);
  TEST(sweeper.number_sweeps() == 1);

  return 0;
}

//----------------------------------------------------------------------------//
int test_Sweeper3DMOC_segment_flux_edit(int argc, char *argv[])
{
  typedef Sweeper3DMOC<Equation_SC_MOC> Sweeper_T;

  Sweeper_T::SP_input input = one_group_input();
  Sweeper_T::SP_mesh mesh = diced_cuboid(2, 2, 2);
  Sweeper_T::SP_material material = homogeneous_absorber(1.75);
  Sweeper_T::SP_quadrature quadrature(new Product_U_U(3, 1, 2));
  TrackCollection::SP_trackcollection tracks =
    generated_tracks_3d(mesh, quadrature, 0.85);

  Sweeper_T::SP_state state(new State(input, mesh, quadrature));
  BoundaryMOC<_3D>::SP_boundary moc_boundary(
      new BoundaryMOC<_3D>(input, mesh, quadrature, tracks));
  Sweeper_T::SP_boundary boundary = moc_boundary;
  Sweeper_T::SP_sweepsource source =
    unit_moment_source_3d(state, mesh, quadrature, material);

  Sweeper_T sweeper(input, mesh, material, quadrature, state, boundary, source);
  sweeper.setup_group(0);

  State::moments_type phi(mesh->number_cells(), 0.0);
  sweeper.sweep(phi);

  TEST(check_segment_edit_3d(sweeper, mesh, quadrature, tracks, phi) == 0);
  TEST(sweeper.number_sweeps() == 1);
  return 0;
}

//----------------------------------------------------------------------------//
int test_Sweeper3DMOC_boundary_matrix(int argc, char *argv[])
{
  typedef Sweeper3DMOC<Equation_SC_MOC> Sweeper_T;

  std::vector<std::string> bc(6, "vacuum");
  std::vector<std::vector<std::string> > cases;
  enumerate_boundary_cases_3d(bc, 0, Mesh::WEST, cases);
  TEST(cases.size() == 243);

  for (const auto &bc_case: cases)
  {
    Sweeper_T::SP_input input = boundary_input_3d(bc_case);
    Sweeper_T::SP_mesh mesh = diced_cuboid(2, 2, 2);
    Sweeper_T::SP_material material = homogeneous_absorber(2.50);
    Sweeper_T::SP_quadrature quadrature(new Product_U_U(3, 1, 1));
    TrackCollection::SP_trackcollection tracks =
      generated_tracks_3d(mesh, quadrature, 0.95);

    Sweeper_T::SP_state state(new State(input, mesh, quadrature));
    BoundaryMOC<_3D>::SP_boundary moc_boundary(
        new BoundaryMOC<_3D>(input, mesh, quadrature, tracks));
    TEST(prescribe_fixed_3d(moc_boundary, quadrature, tracks, Mesh::WEST) == 0);
    TEST(check_cyclic_feeds_3d(moc_boundary, bc_case) == 0);

    Sweeper_T::SP_boundary boundary = moc_boundary;
    Sweeper_T::SP_sweepsource source =
      unit_moment_source_3d(state, mesh, quadrature, material);

    Sweeper_T sweeper(input, mesh, material, quadrature, state, boundary, source);
    sweeper.set_update_boundary(true);
    sweeper.setup_group(0);

    State::moments_type phi(mesh->number_cells(), 0.0);
    State::moments_type previous(mesh->number_cells(), 0.0);
    double delta = 0.0;
    for (int iteration = 0; iteration < 18; ++iteration)
    {
      moc_boundary->set(0);
      sweeper.sweep(phi);
      TEST(check_segment_edit_3d(sweeper, mesh, quadrature, tracks, phi) == 0);
      TEST(check_boundary_fluxes_3d(moc_boundary, tracks) == 0);

      delta = 0.0;
      if (iteration > 0)
      {
        for (detran_utilities::size_t cell = 0; cell < phi.size(); ++cell)
          delta = std::max(delta, std::fabs(phi[cell] - previous[cell]));
      }
      previous = phi;
    }
    TEST(delta < 1.0e-8);
  }
  return 0;
}

//----------------------------------------------------------------------------//
//              end of test_Sweeper3DMOC.cc
//----------------------------------------------------------------------------//
