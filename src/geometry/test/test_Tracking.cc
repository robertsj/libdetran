#include <gtest/gtest.h>

#include "Tracking.hh"
#include "Mesh2D.hh"
#include "Mesh3D.hh"
#include "QuadraticSurfaceFactory.hh"
#include "Region.hh"
#include "TrackDB.hh"
#include "TrackSegmenter.hh"
#include "angle/QuadratureFactory.hh"
#include "angle/ProductQuadrature.hh"
#include "utilities/GenException.hh"
#include "utilities/InputDB.hh"
#include <cmath>
#include <string>

using namespace detran_angle;
using namespace detran_geometry;
using namespace detran_utilities;

namespace
{

Region::SP_region
box_region(int material,
           double xmin,
           double xmax,
           double ymin,
           double ymax)
{
  typedef QuadraticSurfaceFactory QSF;

  const double eps = 1.0e-8;
  auto region = std::make_shared<Region>(material,
                                         Point(xmin, ymin, 0.0) - eps,
                                         Point(xmax, ymax, 0.0) + eps);
  region->append(QSF::CreatePlaneX(xmin), true);
  region->append(QSF::CreatePlaneX(xmax), false);
  region->append(QSF::CreatePlaneY(ymin), true);
  region->append(QSF::CreatePlaneY(ymax), false);
  return region;
}

Region::SP_region
box_region_3d(int material,
              double xmin,
              double xmax,
              double ymin,
              double ymax,
              double zmin,
              double zmax)
{
  typedef QuadraticSurfaceFactory QSF;

  const double eps = 1.0e-8;
  auto region = std::make_shared<Region>(material,
                                         Point(xmin, ymin, zmin) - eps,
                                         Point(xmax, ymax, zmax) + eps);
  region->append(QSF::CreatePlaneX(xmin), true);
  region->append(QSF::CreatePlaneX(xmax), false);
  region->append(QSF::CreatePlaneY(ymin), true);
  region->append(QSF::CreatePlaneY(ymax), false);
  region->append(QSF::CreatePlaneZ(zmin), true);
  region->append(QSF::CreatePlaneZ(zmax), false);
  return region;
}

Region::SP_region
sphere_region_3d(int material,
                 double x,
                 double y,
                 double z,
                 double radius)
{
  typedef QuadraticSurfaceFactory QSF;

  const double eps = 1.0e-8;
  auto region = std::make_shared<Region>(
      material,
      Point(x - radius, y - radius, z - radius) - eps,
      Point(x + radius, y + radius, z + radius) + eps);
  region->append(QSF::CreateSphere(x, y, z, radius), false);
  return region;
}

Region::SP_region
box_minus_sphere_region_3d(int material,
                           double xmin,
                           double xmax,
                           double ymin,
                           double ymax,
                           double zmin,
                           double zmax,
                           double x,
                           double y,
                           double z,
                           double radius)
{
  typedef QuadraticSurfaceFactory QSF;

  auto region = box_region_3d(material, xmin, xmax, ymin, ymax, zmin, zmax);
  region->append(QSF::CreateSphere(x, y, z, radius), true);
  return region;
}

Geometry2D::SP_geometry2d one_region_square()
{
  auto geometry = std::make_shared<Geometry2D>(1.0, 1.0);
  geometry->add_region(box_region(7, 0.0, 1.0, 0.0, 1.0));
  return geometry;
}

Geometry2D::SP_geometry2d split_square()
{
  auto geometry = std::make_shared<Geometry2D>(1.0, 1.0);
  geometry->add_region(box_region(11, 0.0, 0.5, 0.0, 1.0));
  geometry->add_region(box_region(22, 0.5, 1.0, 0.0, 1.0));
  return geometry;
}

Geometry3D::SP_geometry3d sphere_in_unit_box()
{
  auto geometry = std::make_shared<Geometry3D>(1.0, 1.0, 1.0);
  geometry->add_region(sphere_region_3d(7, 0.5, 0.5, 0.5, 0.49));
  geometry->add_region(box_minus_sphere_region_3d(
      3, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.5, 0.5, 0.5, 0.49));
  return geometry;
}

void expect_point_near(const Point &p,
                       double x,
                       double y,
                       double z = 0.0,
                       double eps = 1.0e-12)
{
  EXPECT_NEAR(p.x(), x, eps);
  EXPECT_NEAR(p.y(), y, eps);
  EXPECT_NEAR(p.z(), z, eps);
}

} // namespace

TEST(TrackingApi, BaseAndTypedGeometryConstructorsPreserveDimension)
{
  Geometry inferred_2d(2.0, 3.0, 0.0);
  EXPECT_EQ(inferred_2d.dimension(), 2);
  EXPECT_DOUBLE_EQ(inferred_2d.width_z(), 0.0);

  Geometry inferred_3d(2.0, 3.0, 4.0);
  EXPECT_EQ(inferred_3d.dimension(), 3);
  EXPECT_DOUBLE_EQ(inferred_3d.width_z(), 4.0);

  vec_int fm(1, 1);
  vec_dbl x_edges(2, 0.0);
  vec_dbl y_edges(2, 0.0);
  x_edges[1] = 2.0;
  y_edges[1] = 3.0;
  vec_int material_2d(1, 4);

  auto mesh_2d = std::make_shared<Mesh2D>(fm, fm, x_edges, y_edges, material_2d);
  Geometry2D typed_2d(mesh_2d);
  EXPECT_EQ(typed_2d.dimension(), 2);
  EXPECT_DOUBLE_EQ(typed_2d.width_x(), 2.0);
  EXPECT_DOUBLE_EQ(typed_2d.width_y(), 3.0);
  EXPECT_EQ(typed_2d.material_index(0), 4);

  vec_dbl z_edges(2, 0.0);
  z_edges[1] = 5.0;
  vec_int material_3d(1, 6);

  auto mesh_3d = std::make_shared<Mesh3D>(fm,
                                          fm,
                                          fm,
                                          x_edges,
                                          y_edges,
                                          z_edges,
                                          material_3d);
  Geometry3D typed_3d(mesh_3d);
  EXPECT_EQ(typed_3d.dimension(), 3);
  EXPECT_DOUBLE_EQ(typed_3d.width_z(), 5.0);
  EXPECT_EQ(typed_3d.material_index(0), 6);
}

TEST(TrackingApi, Geometry2DHasExplicitDimension)
{
  auto geometry = one_region_square();

  EXPECT_EQ(geometry->dimension(), 2);
  EXPECT_DOUBLE_EQ(geometry->width_x(), 1.0);
  EXPECT_DOUBLE_EQ(geometry->width_y(), 1.0);
  EXPECT_DOUBLE_EQ(geometry->width_z(), 0.0);
  EXPECT_EQ(geometry->number_regions(), 1);
  EXPECT_EQ(geometry->find(Point(0.5, 0.5)), 0);
  EXPECT_EQ(geometry->material_index(0), 7);
}

TEST(TrackingApi, RegionContainsUsesBoundingBoxAsHardReject)
{
  typedef QuadraticSurfaceFactory QSF;

  Region region(7, Point(0.0, 0.0, -0.1), Point(1.0, 1.0, 0.1));
  region.append(QSF::CreateSphere(0.0, 0.0, 0.0, 100.0), false);

  EXPECT_TRUE(region.contains(Point(0.5, 0.5, 0.0)));
  EXPECT_FALSE(region.contains(Point(1.5, 0.5, 0.0)));
  EXPECT_FALSE(region.contains(Point(0.5, 1.5, 0.0)));
  EXPECT_FALSE(region.contains(Point(0.5, 0.5, 0.5)));
}

TEST(TrackingApi, ExtrudeAndSliceClassifyThroughGeometry3D)
{
  auto geometry_2d = one_region_square();

  auto geometry_3d = extrude(geometry_2d, 0.5, 2.0);
  EXPECT_EQ(geometry_3d->dimension(), 3);
  EXPECT_DOUBLE_EQ(geometry_3d->width_z(), 2.0);
  EXPECT_EQ(geometry_3d->number_regions(), 1);
  EXPECT_EQ(geometry_3d->find(Point(0.5, 0.5, 1.0)), 0);
  EXPECT_EQ(geometry_3d->find(Point(0.5, 0.5, 0.25)), -1);
  EXPECT_EQ(geometry_3d->find(Point(0.5, 0.5, 2.5)), -1);

  auto slice = slice_xy(geometry_3d, 1.25);
  EXPECT_EQ(slice->dimension(), 2);
  EXPECT_DOUBLE_EQ(slice->width_z(), 0.0);
  EXPECT_EQ(slice->number_regions(), 1);
  EXPECT_EQ(slice->region(0), geometry_3d->region(0));
  EXPECT_EQ(slice->find(Point(0.5, 0.5)), 0);
  EXPECT_EQ(slice->material_index(0), 7);
}

TEST(TrackingApi, DirectionAndDirectionSetsNormalizeAndStoreValues)
{
  Direction d2(3, 4, Point(3.0, 4.0, 0.0), 0.25);
  EXPECT_EQ(d2.key0, 3);
  EXPECT_EQ(d2.key1, 4);
  EXPECT_NEAR(d2.omega.x(), 0.6, 1.0e-12);
  EXPECT_NEAR(d2.omega.y(), 0.8, 1.0e-12);
  EXPECT_DOUBLE_EQ(d2.omega.z(), 0.0);
  EXPECT_DOUBLE_EQ(d2.weight, 0.25);

  DirectionSet2D directions_2d;
  EXPECT_TRUE(directions_2d.empty());
  directions_2d.add(d2);
  EXPECT_FALSE(directions_2d.empty());
  EXPECT_EQ(directions_2d.size(), 1);
  EXPECT_EQ(directions_2d.directions()[0].key1, 4);

  DirectionSet3D directions_3d;
  EXPECT_TRUE(directions_3d.empty());
  directions_3d.add(Direction(8, 9, Point(1.0, 2.0, 2.0), 0.75));
  EXPECT_EQ(directions_3d.size(), 1);
  EXPECT_NEAR(directions_3d.directions()[0].omega.z(), 2.0 / 3.0, 1.0e-12);
  EXPECT_DOUBLE_EQ(directions_3d.directions()[0].weight, 0.75);
}

TEST(TrackingApi, TrackingOptionsHaveStableDefaults)
{
  TrackingOptions options;
  EXPECT_DOUBLE_EQ(options.spacing, 0.1);
  EXPECT_EQ(options.minimum_tracks, 1);
  EXPECT_FALSE(options.symmetric_tracks);
  EXPECT_FALSE(options.normalize_lengths);
}

TEST(TrackingApi, DirectionSetCanBridgeLegacyProductQuadrature)
{
  auto db = std::make_shared<InputDB>();
  db->put<std::string>("quad_type", "u-dgl");
  db->put<int>("quad_number_azimuth_octant", 1);

  auto q = std::dynamic_pointer_cast<ProductQuadrature>(
      QuadratureFactory::build(db, 2));
  auto directions = DirectionSet2D::from_product_quadrature(q);

  EXPECT_EQ(directions.size(), 4);
  EXPECT_EQ(directions.directions()[0].key0, 0);
  EXPECT_EQ(directions.directions()[0].key1, 0);
  double norm = std::sqrt(q->mu(0, 0) * q->mu(0, 0) +
                          q->eta(0, 0) * q->eta(0, 0));
  EXPECT_NEAR(directions.directions()[0].omega.x(), q->mu(0, 0) / norm, 1.0e-12);
  EXPECT_NEAR(directions.directions()[0].omega.y(), q->eta(0, 0) / norm, 1.0e-12);
  EXPECT_DOUBLE_EQ(directions.directions()[0].weight, q->weight(0));
}

TEST(TrackingApi, DirectionSet3DCanBridgeLegacyProductQuadrature)
{
  auto db = std::make_shared<InputDB>();
  db->put<std::string>("quad_type", "u-dgl");
  db->put<int>("quad_number_azimuth_octant", 1);
  db->put<int>("quad_number_polar_octant", 1);

  auto q = std::dynamic_pointer_cast<ProductQuadrature>(
      QuadratureFactory::build(db, 3));
  auto directions = DirectionSet3D::from_product_quadrature(q);

  EXPECT_EQ(directions.size(), 8);
  EXPECT_EQ(directions.directions()[0].key0, 0);
  EXPECT_EQ(directions.directions()[0].key1, 0);
  EXPECT_NEAR(directions.directions()[0].omega.x(), q->mu(0, 0), 1.0e-12);
  EXPECT_NEAR(directions.directions()[0].omega.y(), q->eta(0, 0), 1.0e-12);
  EXPECT_NEAR(directions.directions()[0].omega.z(), q->xi(0, 0), 1.0e-12);
  EXPECT_DOUBLE_EQ(directions.directions()[0].weight, q->weight(0));
}

TEST(TrackCollection, TracksWeightsVolumeNormalizeAndDisplay)
{
  auto track_a = std::make_shared<Track>(Point(0.0, 0.0),
                                         Point(1.0, 0.0),
                                         0.5);
  track_a->add_segment(Segment(0, 1.0));
  track_a->add_segment(Segment(1, 2.0));

  auto track_b = std::make_shared<Track>(Point(0.0, 0.5),
                                         Point(1.0, 0.5),
                                         0.25);
  track_b->add_segment(Segment(0, 4.0));

  TrackCollection::map_track tracks;
  tracks[TrackCollection::key_type(0, 0)].push_back(track_a);
  tracks[TrackCollection::key_type(0, 1)].push_back(track_b);

  TrackCollection collection(tracks);
  const TrackCollection &const_collection = collection;

  EXPECT_EQ(collection.tracks(0, 0).size(), 1);
  EXPECT_TRUE(collection.tracks(9, 9).empty());
  EXPECT_EQ(collection.number_tracks(), 2);
  EXPECT_EQ(collection.number_tracks(0, 0), 1);
  EXPECT_EQ(collection.number_segments(), 3);
  EXPECT_EQ(collection.track(0, 0, 0), track_a);
  EXPECT_EQ(const_collection.tracks().size(), 2);
  EXPECT_FALSE(collection.has_weight(0, 1));
  EXPECT_DOUBLE_EQ(collection.weight(0, 1), 1.0);

  collection.set_weight(0, 0, 2.0);
  EXPECT_TRUE(collection.has_weight(0, 0));
  EXPECT_DOUBLE_EQ(collection.weight(0, 0), 2.0);

  auto volume = collection.volume();
  ASSERT_EQ(volume.size(), 2);
  EXPECT_NEAR(volume[0], 2.0 / 3.0, 1.0e-12);
  EXPECT_NEAR(volume[1], 2.0 / 3.0, 1.0e-12);

  collection.normalize(std::vector<double>{1.0, 2.0});
  volume = collection.volume();
  ASSERT_EQ(volume.size(), 2);
  EXPECT_NEAR(volume[0], 1.0, 1.0e-12);
  EXPECT_NEAR(volume[1], 2.0, 1.0e-12);
  EXPECT_NEAR(track_a->segment(0).length(), 1.5, 1.0e-12);
  EXPECT_NEAR(track_a->segment(1).length(), 6.0, 1.0e-12);
  EXPECT_NEAR(track_b->segment(0).length(), 6.0, 1.0e-12);

  testing::internal::CaptureStdout();
  collection.display();
  std::string output = testing::internal::GetCapturedStdout();
  EXPECT_NE(output.find("TrackCollection data"), std::string::npos);
  EXPECT_NE(output.find("octant =  0  angle = 0"), std::string::npos);
}

TEST(TrackCollection, NormalizeScalesSharedReverseSegmentsOnce)
{
  auto forward = std::make_shared<Track>(Point(0.0, 0.5),
                                         Point(1.0, 0.5),
                                         1.0);
  forward->add_segment(Segment(0, 1.0));
  auto reverse = forward->reverse();

  TrackCollection::map_track tracks;
  tracks[TrackCollection::key_type(0, 0)].push_back(forward);
  tracks[TrackCollection::key_type(2, 0)].push_back(reverse);

  TrackCollection collection(tracks);
  collection.set_weight(0, 0, 1.0);
  collection.set_weight(2, 0, 1.0);

  auto volume = collection.volume();
  ASSERT_EQ(volume.size(), 1);
  EXPECT_NEAR(volume[0], 1.0, 1.0e-12);

  collection.normalize(std::vector<double>{2.0});
  volume = collection.volume();

  ASSERT_EQ(volume.size(), 1);
  EXPECT_NEAR(volume[0], 2.0, 1.0e-12);
  EXPECT_NEAR(forward->segment(0).length(), 2.0, 1.0e-12);
  EXPECT_NEAR(reverse->segment(0).length(), 2.0, 1.0e-12);
}

TEST(TrackCollection, AdaptsToLegacyTrackDBForMOCAccess)
{
  auto db = std::make_shared<InputDB>();
  db->put<std::string>("quad_type", "u-dgl");
  db->put<int>("quad_number_azimuth_octant", 1);

  auto q = std::dynamic_pointer_cast<ProductQuadrature>(
      QuadratureFactory::build(db, 2));

  auto track = std::make_shared<Track>(Point(0.0, 0.5),
                                       Point(1.0, 0.5),
                                       1.0);
  track->add_segment(Segment(0, 1.0));

  TrackCollection::map_track tracks;
  tracks[TrackCollection::key_type(0, 0)].push_back(track);
  TrackCollection collection(tracks);
  collection.set_weight(0, 0, 0.125);

  TrackDB trackdb(q, collection);

  EXPECT_EQ(trackdb.number_tracks(), 1);
  EXPECT_EQ(trackdb.number_tracks(0, 0), 1);
  EXPECT_EQ(trackdb.number_segments(), 1);
  EXPECT_EQ(trackdb.track(0, 0, 0)->segment(0).region(), 0);
  EXPECT_DOUBLE_EQ(trackdb.weight(0, 0), q->weight(0));
}

TEST(TrackCollection, ZeroTotalWeightProducesZeroVolume)
{
  auto track = std::make_shared<Track>(Point(0.0, 0.0),
                                       Point(1.0, 0.0),
                                       1.0);
  track->add_segment(Segment(0, 1.0));

  TrackCollection collection;
  collection.tracks()[TrackCollection::key_type(0, 0)].push_back(track);
  collection.set_weight(0, 0, 0.0);

  auto volume = collection.volume();
  ASSERT_EQ(volume.size(), 1);
  EXPECT_DOUBLE_EQ(volume[0], 0.0);
}

TEST(TrackSegmenter, SegmentsDiagonalAcrossTwoSimpleRegions)
{
  auto geometry = split_square();
  auto track = std::make_shared<Track>(Point(0.0, 0.0),
                                       Point(1.0, 1.0),
                                       1.0);

  TrackSegmenter::segmentize(geometry, track);

  ASSERT_EQ(track->number_segments(), 2);
  EXPECT_EQ(track->segment(0).region(), 0);
  EXPECT_EQ(track->segment(1).region(), 1);
  EXPECT_NEAR(track->segment(0).length(), std::sqrt(2.0) / 2.0, 1.0e-12);
  EXPECT_NEAR(track->segment(1).length(), std::sqrt(2.0) / 2.0, 1.0e-12);
}

TEST(TrackSegmenter, CollectionSegmentsForwardTrackAndSkipsReverseAlias)
{
  auto geometry = split_square();
  auto forward = std::make_shared<Track>(Point(0.0, 0.5),
                                         Point(1.0, 0.5),
                                         1.0);
  auto reverse = forward->reverse();

  TrackCollection::map_track tracks;
  tracks[TrackCollection::key_type(0, 0)].push_back(forward);
  tracks[TrackCollection::key_type(0, 0)].push_back(reverse);
  TrackCollection collection(tracks);

  TrackSegmenter::segmentize(geometry, collection);

  ASSERT_EQ(forward->number_segments(), 2);
  ASSERT_EQ(reverse->number_segments(), 2);
  EXPECT_EQ(forward->segment(0).region(), 0);
  EXPECT_EQ(forward->segment(1).region(), 1);
  EXPECT_EQ(reverse->segment(0).region(), 1);
  EXPECT_EQ(reverse->segment(1).region(), 0);
  EXPECT_NEAR(forward->segment(0).length(), 0.5, 1.0e-12);
  EXPECT_NEAR(forward->segment(1).length(), 0.5, 1.0e-12);
}

TEST(TrackSegmenter, SkipsRegionsOutsideTrackBoundingBox)
{
  auto geometry = split_square();
  auto track = std::make_shared<Track>(Point(0.75, 0.0),
                                       Point(0.75, 1.0),
                                       1.0);

  TrackSegmenter::segmentize(geometry, track);

  ASSERT_EQ(track->number_segments(), 1);
  EXPECT_EQ(track->segment(0).region(), 1);
  EXPECT_NEAR(track->segment(0).length(), 1.0, 1.0e-12);
}

TEST(TrackSegmenter, RecomputingTrackDoesNotDuplicateSegments)
{
  auto geometry = split_square();
  auto track = std::make_shared<Track>(Point(0.0, 0.5),
                                       Point(1.0, 0.5),
                                       1.0);

  TrackSegmenter::segmentize(geometry, track);
  TrackSegmenter::segmentize(geometry, track);

  ASSERT_EQ(track->number_segments(), 2);
  EXPECT_EQ(track->segment(0).region(), 0);
  EXPECT_EQ(track->segment(1).region(), 1);
  EXPECT_NEAR(track->segment(0).length(), 0.5, 1.0e-12);
  EXPECT_NEAR(track->segment(1).length(), 0.5, 1.0e-12);
}

TEST(TrackingApi, Tracker2DUsesExplicitDirections)
{
  auto geometry = one_region_square();

  DirectionSet2D directions;
  directions.add(Direction(0, 0, Point(1.0, 0.0, 0.0), 1.0));
  directions.add(Direction(0, 1, Point(0.0, 1.0, 0.0), 1.0));

  TrackingOptions options;
  options.spacing = 0.5;
  options.minimum_tracks = 2;

  Tracker2D tracker;
  auto tracks = tracker.track(geometry, directions, options);

  EXPECT_EQ(tracks->tracks(0, 0).size(), 2);
  EXPECT_EQ(tracks->tracks(0, 1).size(), 2);
  EXPECT_TRUE(tracks->has_weight(0, 0));
  EXPECT_DOUBLE_EQ(tracks->weight(0, 1), 1.0);

  for (const auto &track: tracks->tracks(0, 0))
  {
    EXPECT_EQ(track->number_segments(), 1);
    EXPECT_EQ(track->segment(0).region(), 0);
    EXPECT_NEAR(track->enter().x(), 0.0, 1.0e-12);
    EXPECT_NEAR(track->exit().x(), 1.0, 1.0e-12);
    EXPECT_NEAR(track->segment(0).length(), 1.0, 1.0e-12);
    EXPECT_NEAR(track->spatial_weight(), 0.5, 1.0e-12);
  }
}

TEST(TrackingApi, Tracker2DClipsNegativeDirectionToBox)
{
  auto geometry = one_region_square();

  DirectionSet2D directions;
  directions.add(Direction(1, 0, Point(-1.0, 0.0, 0.0), 1.0));

  TrackingOptions options;
  options.spacing = 0.5;
  options.minimum_tracks = 2;

  Tracker2D tracker;
  auto tracks = tracker.track(geometry, directions, options);
  auto negative_x_tracks = tracks->tracks(1, 0);

  ASSERT_EQ(negative_x_tracks.size(), 2);
  expect_point_near(negative_x_tracks[0]->enter(), 1.0, 0.75);
  expect_point_near(negative_x_tracks[0]->exit(),  0.0, 0.75);
  expect_point_near(negative_x_tracks[1]->enter(), 1.0, 0.25);
  expect_point_near(negative_x_tracks[1]->exit(),  0.0, 0.25);
}

TEST(TrackingApi, Tracker2DSegmentsDiagonalAndNormalizesComputedVolumes)
{
  auto geometry = split_square();

  DirectionSet2D directions;
  directions.add(Direction(3, 5, Point(1.0, 1.0, 0.0), 2.0));

  TrackingOptions options;
  options.spacing = 10.0;
  options.minimum_tracks = 1;
  options.normalize_lengths = true;

  Tracker2D tracker;
  auto collection = tracker.track(geometry, directions, options);
  auto tracks = collection->tracks(3, 5);

  ASSERT_EQ(tracks.size(), 1);
  expect_point_near(tracks[0]->enter(), 0.0, 0.0);
  expect_point_near(tracks[0]->exit(),  1.0, 1.0);
  EXPECT_NEAR(tracks[0]->spatial_weight(), std::sqrt(2.0), 1.0e-12);
  ASSERT_EQ(tracks[0]->number_segments(), 2);
  EXPECT_EQ(tracks[0]->segment(0).region(), 0);
  EXPECT_EQ(tracks[0]->segment(1).region(), 1);
  EXPECT_NEAR(tracks[0]->segment(0).length(), std::sqrt(2.0) / 2.0, 1.0e-12);
  EXPECT_NEAR(tracks[0]->segment(1).length(), std::sqrt(2.0) / 2.0, 1.0e-12);
  EXPECT_DOUBLE_EQ(collection->weight(3, 5), 2.0);

  auto volume = collection->volume();
  ASSERT_EQ(volume.size(), 2);
  EXPECT_NEAR(volume[0], 1.0, 1.0e-12);
  EXPECT_NEAR(volume[1], 1.0, 1.0e-12);
}

TEST(TrackingApi, Tracker3DUsesAreaWeightsForAxisAlignedCube)
{
  auto geometry_3d = extrude(one_region_square(), 0.0, 1.0);

  DirectionSet3D directions;
  directions.add(Direction(0, 0, Point(1.0, 0.0, 0.0), 2.0));

  TrackingOptions options;
  options.spacing = 0.5;
  options.minimum_tracks = 2;

  Tracker3D tracker;
  auto collection = tracker.track(geometry_3d, directions, options);
  auto tracks = collection->tracks(0, 0);

  ASSERT_EQ(tracks.size(), 4);
  EXPECT_TRUE(collection->has_weight(0, 0));
  EXPECT_DOUBLE_EQ(collection->weight(0, 0), 2.0);

  expect_point_near(tracks[0]->enter(), 0.0, 0.25, 0.25);
  expect_point_near(tracks[0]->exit(),  1.0, 0.25, 0.25);
  expect_point_near(tracks[1]->enter(), 0.0, 0.25, 0.75);
  expect_point_near(tracks[1]->exit(),  1.0, 0.25, 0.75);
  expect_point_near(tracks[2]->enter(), 0.0, 0.75, 0.25);
  expect_point_near(tracks[2]->exit(),  1.0, 0.75, 0.25);
  expect_point_near(tracks[3]->enter(), 0.0, 0.75, 0.75);
  expect_point_near(tracks[3]->exit(),  1.0, 0.75, 0.75);

  for (const auto &track: tracks)
  {
    ASSERT_EQ(track->number_segments(), 1);
    EXPECT_EQ(track->segment(0).region(), 0);
    EXPECT_NEAR(track->segment(0).length(), 1.0, 1.0e-12);
    EXPECT_NEAR(track->spatial_weight(), 0.25, 1.0e-12);
  }

  auto volume = collection->volume();
  ASSERT_EQ(volume.size(), 1);
  EXPECT_NEAR(volume[0], 1.0, 1.0e-12);
}

TEST(TrackingApi, Tracker3DOrientsNegativeDirectionFromEntryToExit)
{
  auto geometry_3d = extrude(one_region_square(), 0.0, 1.0);

  DirectionSet3D directions;
  directions.add(Direction(1, 0, Point(0.0, 0.0, -1.0), 1.0));

  TrackingOptions options;
  options.spacing = 10.0;
  options.minimum_tracks = 1;

  Tracker3D tracker;
  auto tracks = tracker.track(geometry_3d, directions, options)->tracks(1, 0);

  ASSERT_EQ(tracks.size(), 1);
  expect_point_near(tracks[0]->enter(), 0.5, 0.5, 1.0);
  expect_point_near(tracks[0]->exit(),  0.5, 0.5, 0.0);
  ASSERT_EQ(tracks[0]->number_segments(), 1);
  EXPECT_NEAR(tracks[0]->segment(0).length(), 1.0, 1.0e-12);
  EXPECT_NEAR(tracks[0]->spatial_weight(), 1.0, 1.0e-12);
}

TEST(TrackingApi, Tracker3DSegmentsSphereLatticeWithGrazingMisses)
{
  auto geometry = sphere_in_unit_box();

  DirectionSet3D directions;
  directions.add(Direction(3, 0, Point(1.0, 0.0, 0.0), 1.0));
  directions.add(Direction(3, 1, Point(0.0, 1.0, 0.0), 1.0));
  directions.add(Direction(3, 2, Point(0.0, 0.0, 1.0), 1.0));

  TrackingOptions options;
  options.spacing = 0.25;
  options.minimum_tracks = 1;

  Tracker3D tracker;
  auto collection = tracker.track(geometry, directions, options);

  std::size_t number_tracks = 0;
  std::size_t number_segments = 0;
  std::size_t sphere_crossing_tracks = 0;
  for (const auto &entry: collection->tracks())
  {
    EXPECT_EQ(entry.second.size(), 16);
    number_tracks += entry.second.size();
    for (const auto &track: entry.second)
    {
      ASSERT_GT(track->number_segments(), 0);
      number_segments += track->number_segments();
      if (track->number_segments() == 3)
      {
        ++sphere_crossing_tracks;
        EXPECT_EQ(track->segment(0).region(), 1);
        EXPECT_EQ(track->segment(1).region(), 0);
        EXPECT_EQ(track->segment(2).region(), 1);
      }
      else
      {
        ASSERT_EQ(track->number_segments(), 1);
        EXPECT_EQ(track->segment(0).region(), 1);
      }
    }
  }

  EXPECT_EQ(number_tracks, 48);
  EXPECT_EQ(sphere_crossing_tracks, 36);
  EXPECT_EQ(number_segments, 120);
}

TEST(TrackingApi, Tracker3DSegmentsBodyDiagonalAcrossSplitExtrusion)
{
  auto geometry_3d = extrude(split_square(), 0.0, 1.0);

  DirectionSet3D directions;
  directions.add(Direction(2, 0, Point(1.0, 1.0, 1.0), 1.0));

  TrackingOptions options;
  options.spacing = 10.0;
  options.minimum_tracks = 1;

  Tracker3D tracker;
  auto collection = tracker.track(geometry_3d, directions, options);
  auto tracks = collection->tracks(2, 0);

  ASSERT_EQ(tracks.size(), 1);
  expect_point_near(tracks[0]->enter(), 0.0, 0.0, 0.0);
  expect_point_near(tracks[0]->exit(),  1.0, 1.0, 1.0);
  EXPECT_NEAR(tracks[0]->spatial_weight(), 4.0 / std::sqrt(3.0), 1.0e-12);

  ASSERT_EQ(tracks[0]->number_segments(), 2);
  EXPECT_EQ(tracks[0]->segment(0).region(), 0);
  EXPECT_EQ(tracks[0]->segment(1).region(), 1);
  EXPECT_NEAR(tracks[0]->segment(0).length(), std::sqrt(3.0) / 2.0, 1.0e-12);
  EXPECT_NEAR(tracks[0]->segment(1).length(), std::sqrt(3.0) / 2.0, 1.0e-12);
}
