//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  TrackSegmenter.hh
 *  @brief CSG segmentization for neutral track collections.
 */
//----------------------------------------------------------------------------//

#ifndef detran_geometry_TRACKSEGMENTER_HH_
#define detran_geometry_TRACKSEGMENTER_HH_

#include "geometry/geometry_export.hh"
#include "geometry/Track.hh"
#include "geometry/TrackCollection.hh"
#include <memory>

namespace detran_geometry
{

class Geometry;

/**
 *  @class TrackSegmenter
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Converts tracks through a CSG geometry into region-length segments.
 *
 *  TrackSegmenter is the reusable part of CSG tracking.  Track generation
 *  decides where track entrance and exit points are placed; TrackSegmenter then
 *  casts those tracks through the Geometry regions, collects CSG intersections,
 *  tests interval midpoints, and appends ordered Segment objects to each
 *  forward Track.
 *
 *  The segmentizer works on TrackCollection so it can be shared by the legacy
 *  Tracker path, the explicit Tracker2D API, and future backends that can
 *  provide analytic region intersections.
 */
class GEOMETRY_EXPORT TrackSegmenter
{

public:

  typedef std::shared_ptr<Geometry>  SP_geometry;

  /**
   *  @brief Segmentize all forward tracks in a collection.
   *
   *  Reversed tracks share the forward track's segment storage and are skipped
   *  by the single-track overload.
   */
  static void segmentize(SP_geometry geometry, TrackCollection &tracks);

  /// Segmentize one forward track through a geometry.
  static void segmentize(SP_geometry geometry, Track::SP_track track);

};

} // end namespace detran_geometry

#endif // detran_geometry_TRACKSEGMENTER_HH_

//----------------------------------------------------------------------------//
//              end of file TrackSegmenter.hh
//----------------------------------------------------------------------------//
