//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  TrackCollection.hh
 *  @brief Transport-neutral collection of tracks.
 */
//----------------------------------------------------------------------------//

#ifndef detran_geometry_TRACKCOLLECTION_HH_
#define detran_geometry_TRACKCOLLECTION_HH_

#include "geometry/geometry_export.hh"
#include "geometry/Track.hh"
#include "utilities/DBC.hh"
#include "utilities/Definitions.hh"
#include <map>
#include <memory>
#include <utility>
#include <vector>

namespace detran_geometry
{

/**
 *  @class TrackCollection
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Tracks indexed by a geometry/backend-defined direction key.
 *
 *  TrackCollection is the transport-neutral tracking payload: a set of tracks,
 *  each made of region-length segments, grouped by an integer direction key.
 *  A backend may attach quadrature or sampling weights.
 *
 *  The direction key is deliberately a pair of integers.  This supports the
 *  common `(octant, angle)` convention for angular quadratures.
 *
 *  HDF5 export writes this payload under `/geometry/products/tracks` using
 *  separate direction, track, and segment tables.  That schema is intended as
 *  the interchange boundary for CSG, CAD, mesh-derived, and random-ray
 *  backends.
 */
class GEOMETRY_EXPORT TrackCollection
{

public:

  //--------------------------------------------------------------------------//
  // TYPEDEFS
  //--------------------------------------------------------------------------//

  typedef std::shared_ptr<TrackCollection>             SP_trackcollection;
  typedef Track::SP_track                              SP_track;
  typedef std::vector<SP_track>                        vec_track;
  typedef std::pair<int, int>                          key_type;
  typedef std::map<key_type, vec_track>                map_track;
  typedef std::map<key_type, double>                   map_weight;
  typedef detran_utilities::size_t                     size_t;

  //--------------------------------------------------------------------------//
  // CONSTRUCTOR & DESTRUCTOR
  //--------------------------------------------------------------------------//

  TrackCollection();
  explicit TrackCollection(const map_track& tracks);

  //--------------------------------------------------------------------------//
  // PUBLIC FUNCTIONS
  //--------------------------------------------------------------------------//

  /// Get all tracks indexed by direction key.
  const map_track& tracks() const {return d_tracks;}
  /// Get mutable tracks indexed by direction key.
  map_track& tracks() {return d_tracks;}

  /// Get tracks for one direction key.
  vec_track tracks(const int o, const int a) const;
  /// Return the total number of tracks in all direction keys.
  size_t number_tracks() const;
  /// Return the number of tracks for one direction key.
  size_t number_tracks(const int o, const int a) const;
  /// Get one track by direction key and local index.
  SP_track track(const int o, const int a, const int t) const;
  /// Return the total number of segments in all tracks.
  size_t number_segments() const;

  /// Set optional direction weight for one direction key.
  void set_weight(const int o, const int a, const double weight);
  /// Return true when a direction key has an attached weight.
  bool has_weight(const int o, const int a) const;
  /// Return optional direction weight for one direction key.
  double weight(const int o, const int a) const;

  /// Compute volume estimate for every region from weights and segment lengths.
  std::vector<double> volume() const;

  /// Normalize track segment lengths to reference region volumes.
  void normalize(const std::vector<double> &volume);

  /// Pretty display of all tracks.
  void display() const;

private:

  //--------------------------------------------------------------------------//
  // DATA
  //--------------------------------------------------------------------------//

  /// Map of direction keys to track vectors.
  map_track d_tracks;
  /// Optional direction weights.
  map_weight d_weights;

};

GEOMETRY_TEMPLATE_EXPORT(detran_utilities::SP<TrackCollection>)

} // end namespace detran_geometry

#endif // detran_geometry_TRACKCOLLECTION_HH_

//----------------------------------------------------------------------------//
//              end of file TrackCollection.hh
//----------------------------------------------------------------------------//
