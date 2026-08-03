//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  Tracking.hh
 *  @brief Explicit geometry tracking API.
 */
//----------------------------------------------------------------------------//

#ifndef detran_geometry_TRACKING_HH_
#define detran_geometry_TRACKING_HH_

#include "geometry/Geometry.hh"
#include "geometry/Point.hh"
#include "geometry/TrackCollection.hh"
#include "geometry/geometry_export.hh"
#include <memory>
#include <vector>

namespace detran_angle
{
class ProductQuadrature;
}

namespace detran_geometry
{

/**
 *  @defgroup detran_geometry_csg_tracking CSG Geometry and Tracking
 *  @brief Backend-neutral CSG geometry and deterministic track products.
 *
 *  This layer separates three concerns that were historically coupled in the
 *  legacy Tracker path:
 *
 *  - analytic geometry queries, represented by Geometry2D and Geometry3D;
 *  - deterministic track products, represented by TrackCollection and Track;
 *  - generation policy, represented by DirectionSet2D/3D, TrackingOptions,
 *    Tracker2D, and Tracker3D.
 *
 *  The intended data flow for new CSG tracking code is:
 *
 *  @code
 *  auto geometry = std::make_shared<Geometry2D>(x_width, y_width);
 *  // Add Region objects to geometry.
 *
 *  DirectionSet2D directions;
 *  directions.add(Direction(0, 0, Point(1.0, 0.0, 0.0), 1.0));
 *
 *  TrackingOptions options;
 *  options.spacing = 0.25;
 *
 *  Tracker2D tracker;
 *  auto tracks = tracker.track(geometry, directions, options);
 *  @endcode
 *
 *  TrackCollection is the stable product boundary.  It can be produced by CSG,
 *  CAD, mesh, or random-ray backends and then consumed by transport, HDF5 I/O,
 *  or Python visualization without depending on how tracks were generated.
 *  The Python bindings expose both explicit CSG tracks and legacy mesh tracks
 *  through this product schema, so scalar overlays such as region or cell flux
 *  plots can be layered on top by consumers rather than coupled to C++ plotting
 *  libraries.
 *
 *  The legacy Tracker and TrackDB classes remain available for existing
 *  InputDB/ProductQuadrature workflows.  They should be treated as adapters
 *  over the neutral product model rather than the preferred extension point.
 *
 *  Tracker2D places one-dimensional track families over the projection of the
 *  2-D bounding box.  Tracker3D places a two-dimensional lattice in the plane
 *  normal to each requested direction and clips those rays to the 3-D bounding
 *  box.
 */

/**
 *  @struct Direction
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Backend-neutral tracking direction.
 *
 *  A Direction is a pure geometry/tracking object.  It carries two integer keys
 *  used to group tracks in TrackCollection, a normalized direction vector, and
 *  an optional direction weight.  The key meanings are backend-defined; the
 *  legacy bridge uses `(octant, angle)` to preserve Detran's historical
 *  ProductQuadrature indexing.
 */
struct GEOMETRY_EXPORT Direction
{
  /**
   *  @brief Construct a direction.
   *  @param key0    First backend-defined direction key.
   *  @param key1    Second backend-defined direction key.
   *  @param omega   Direction vector.  It is normalized on construction.
   *  @param weight  Optional angular or sampling weight for the direction.
   */
  Direction(int key0, int key1, const Point &omega, double weight = 1.0);

  /// First backend-defined direction key.
  int    key0;
  /// Second backend-defined direction key.
  int    key1;
  /// Unit direction vector.
  Point  omega;
  /// Optional direction weight.
  double weight;
};

/**
 *  @class DirectionSet2D
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Explicit set of 2-D tracking directions.
 *
 *  DirectionSet2D is intentionally independent of InputDB and quadrature
 *  classes.  It accepts directions in the x-y plane and provides a convenience
 *  bridge from ProductQuadrature for legacy callers.
 */
class GEOMETRY_EXPORT DirectionSet2D
{
public:

  typedef std::vector<Direction> vec_direction;

  /// Add a direction.  The z component must be zero.
  void add(const Direction &direction);
  /// Return all directions in insertion order.
  const vec_direction& directions() const {return d_directions;}
  /// True when no directions have been added.
  bool empty() const {return d_directions.empty();}
  /// Number of stored directions.
  size_t size() const {return d_directions.size();}

  /**
   *  @brief Build a 2-D direction set from a ProductQuadrature.
   *
   *  The resulting Direction values use the normalized x-y projection of the
   *  quadrature direction cosines.  The keys preserve `(octant, angle)`, and
   *  the ProductQuadrature weight is copied into Direction::weight.
   */
  static DirectionSet2D
  from_product_quadrature(std::shared_ptr<detran_angle::ProductQuadrature> q);

private:

  vec_direction d_directions;
};

/**
 *  @class DirectionSet3D
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Explicit set of 3-D tracking directions.
 *
 *  DirectionSet3D is intentionally independent of InputDB and quadrature
 *  classes.  It accepts arbitrary 3-D directions and provides a convenience
 *  bridge from ProductQuadrature for legacy callers.
 */
class GEOMETRY_EXPORT DirectionSet3D
{
public:

  typedef std::vector<Direction> vec_direction;

  /// Add a direction.
  void add(const Direction &direction);
  /// Return all directions in insertion order.
  const vec_direction& directions() const {return d_directions;}
  /// True when no directions have been added.
  bool empty() const {return d_directions.empty();}
  /// Number of stored directions.
  size_t size() const {return d_directions.size();}

  /**
   *  @brief Build a 3-D direction set from a ProductQuadrature.
   *
   *  The resulting Direction values use the normalized 3-D quadrature direction
   *  cosines.  The keys preserve `(octant, angle)`, and the ProductQuadrature
   *  weight is copied into Direction::weight.
   */
  static DirectionSet3D
  from_product_quadrature(std::shared_ptr<detran_angle::ProductQuadrature> q);

private:

  vec_direction d_directions;
};

/**
 *  @struct TrackingOptions
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Track generation controls independent of Detran InputDB.
 */
struct GEOMETRY_EXPORT TrackingOptions
{
  TrackingOptions();

  /// Target distance between parallel tracks.
  double spacing;
  /// Minimum number of tracks for any direction.
  int minimum_tracks;
  /// Keep for API symmetry; current Tracker2D generates all directions given.
  bool symmetric_tracks;
  /// Normalize to the computed volume after segmentization.
  bool normalize_lengths;
};

/**
 *  @class Tracker2D
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Quadrature-independent Cartesian track generator for Geometry2D.
 *
 *  Tracker2D creates parallel tracks for every Direction in a DirectionSet2D,
 *  clips them to the rectangular Geometry2D bounding box, and delegates CSG
 *  region segmentation to TrackSegmenter.  It returns a TrackCollection rather
 *  than a TrackDB so callers can consume the backend-neutral product directly.
 */
class GEOMETRY_EXPORT Tracker2D
{
public:

  /**
   *  @brief Generate and segment tracks through a 2-D geometry.
   *  @param geometry    Analytic 2-D CSG geometry.
   *  @param directions  Explicit tracking directions.
   *  @param options     Track spacing and normalization controls.
   *  @return Backend-neutral collection of direction-keyed tracks.
   */
  TrackCollection::SP_trackcollection
  track(Geometry2D::SP_geometry2d geometry,
        const DirectionSet2D &directions,
        const TrackingOptions &options = TrackingOptions()) const;
};

/**
 *  @class Tracker3D
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Quadrature-independent Cartesian track generator for Geometry3D.
 *
 *  Tracker3D creates a transverse lattice for every Direction in a
 *  DirectionSet3D, clips each ray to the rectangular Geometry3D bounding box,
 *  and delegates CSG region segmentation to TrackSegmenter.  It returns a
 *  TrackCollection rather than a TrackDB so callers can consume the
 *  backend-neutral product directly.
 */
class GEOMETRY_EXPORT Tracker3D
{
public:

  /**
   *  @brief Generate and segment tracks through a 3-D geometry.
   *  @param geometry    Analytic 3-D CSG geometry.
   *  @param directions  Explicit tracking directions.
   *  @param options     Track spacing and normalization controls.
   *  @return Backend-neutral collection of direction-keyed tracks.
   */
  TrackCollection::SP_trackcollection
  track(Geometry3D::SP_geometry3d geometry,
        const DirectionSet3D &directions,
        const TrackingOptions &options = TrackingOptions()) const;
};

} // end namespace detran_geometry

#endif // detran_geometry_TRACKING_HH_

//----------------------------------------------------------------------------//
//              end of file Tracking.hh
//----------------------------------------------------------------------------//
