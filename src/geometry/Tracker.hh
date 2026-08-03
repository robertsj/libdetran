//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  Tracker.hh
 *  @brief Tracker class definition
 *  @note  Copyright (C) 2012-2013 Jeremy Roberts
 */
//----------------------------------------------------------------------------//

#ifndef detran_geometry_TRACKER_HH_
#define detran_geometry_TRACKER_HH_

#include "Track.hh"
#include "TrackCollection.hh"
#include "TrackDB.hh"
#include "angle/ProductQuadrature.hh"
#include "utilities/DBC.hh"
#include "utilities/InputDB.hh"
#include <memory>
#include <vector>
#include <map>

namespace detran_geometry
{

class Geometry;
class Mesh;

/**
 *  @class Tracker
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Track a Cartesian mesh or a CSG-based geometry in two
 *         or three dimensions.
 *
 *  Tracker is the legacy InputDB/ProductQuadrature entry point.  It now
 *  produces a TrackCollection internally and adapts it to TrackDB for older
 *  MOC-style consumers.  New code that does not need ProductQuadrature should
 *  prefer Tracker2D/3D, DirectionSet2D/3D, and TrackingOptions from
 *  Tracking.hh.
 *
 *  @warning The active legacy InputDB/ProductQuadrature generator is 2-D only.
 *  Use Tracker3D from Tracking.hh for explicit 3-D CSG tracking.
 *
 *  Relevant database entries:
 *    - tracker_maximum_spacing   [double]
 *    - tracker_minimum_number    [int]
 *    - tracker_spatial_quad_type [string]
 *    - tracker_normalize_lengths [int]
 *    - tracker_symmetric_tracks  [int]
 */
class GEOMETRY_EXPORT Tracker
{

public:

  //--------------------------------------------------------------------------//
  // TYPEDEFS
  //--------------------------------------------------------------------------//

  typedef detran_utilities::InputDB::SP_input             SP_db;
  typedef detran_angle::ProductQuadrature::SP_quadrature  SP_quadrature;
  typedef std::vector<std::shared_ptr<Track>>                 vec_track;
  typedef std::map<std::pair<int, int>, vec_track>            map_track;

  //--------------------------------------------------------------------------//
  // CONSTRUCTOR & DESTRUCTOR
  //--------------------------------------------------------------------------//

  /**
   *  @brief Constructor
   *  @param    db    Parameter database
   *  @param    q     Product quadrature used for angular distribution of tracks
   */
  Tracker(SP_db db, SP_quadrature q);

  //--------------------------------------------------------------------------//
  // PUBLIC FUNCTIONS
  //--------------------------------------------------------------------------//

  /// Track a CSG tree and return the neutral track product.
  std::shared_ptr<TrackCollection> track(std::shared_ptr<Geometry> geo);

  /// Track a Cartesian mesh and return the legacy TrackDB adapter.
  std::shared_ptr<TrackDB> trackit(std::shared_ptr<Mesh> mesh);

  /// Track a CSG tree and return the legacy TrackDB adapter.
  std::shared_ptr<TrackDB> trackit(std::shared_ptr<Geometry> geo);

private:

  //--------------------------------------------------------------------------//
  // DATA
  //--------------------------------------------------------------------------//

  /// Angular quadrature that *must* be a product quadrature
  SP_quadrature d_quadrature;
  /// Desired average distance between any two parallel tracks
  double d_average_width;
  /// Minimum number of entry points on an incident surface for any angle
  int d_minimum_number;
  /// Quadrature used to define track spatial distribution
  std::string d_spatial_quad_type;
  /// Flag to indicate symmetric tracking is to be done in 3-D
  bool d_symmetric_tracks;
  /// Geometry to be tracked
  std::shared_ptr<Geometry> d_geometry;
  //@{
  ///  Bounding box dimensions
  double d_X;
  double d_Y;
  double d_Z;
  //@}

  /// map of octant,angle indices to vector of tracks.
  std::shared_ptr<TrackCollection> d_trackcollection;
  std::shared_ptr<TrackDB> d_trackdb;
  map_track d_tracks;

  //--------------------------------------------------------------------------//
  // IMPLEMENTATION
  //--------------------------------------------------------------------------//

  // Given an entry and direction on the bounding box, find the exit.
  Point find_exit(const Point &entry, const Point &direction);

  /// generate track points for a 2D cartesian geometry
  void generate_tracks_2D_cartesian();

  /// generate track points for a 3D cartesian geometry
  void generate_tracks_3D_cartesian();

};

} // end namespace detran_geometry

#endif /* detran_geometry_TRACKER_HH_ */

//----------------------------------------------------------------------------//
//              end of file Tracker.hh
//----------------------------------------------------------------------------//
