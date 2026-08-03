//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  TrackSegmenter.cc
 *  @brief TrackSegmenter member definitions
 */
//----------------------------------------------------------------------------//

#include "TrackSegmenter.hh"
#include "Geometry.hh"
#include "utilities/MathUtilities.hh"
#include "utilities/SoftEquivalence.hh"
#include <algorithm>
#include <cmath>

namespace detran_geometry
{

namespace
{

//----------------------------------------------------------------------------//
bool track_and_region_bounds_overlap(Region::SP_region region,
                                     const Point &p0,
                                     const Point &p1,
                                     const double eps)
{
  Require(region);
  if (!region->has_bounding_box())
    return true;

  const Point b_min = region->bound_min();
  const Point b_max = region->bound_max();
  for (size_t d = 0; d < 3; ++d)
  {
    if (d == 2 && !region->has_bounding_box_z())
      continue;
    const double track_min = std::min(p0[d], p1[d]) - eps;
    const double track_max = std::max(p0[d], p1[d]) + eps;
    if (track_max < b_min[d] || track_min > b_max[d])
      return false;
  }
  return true;
}

} // namespace

//----------------------------------------------------------------------------//
// contain a segment with its midpoint along the track
struct MidpointSegment
{
  MidpointSegment(const Point &p, const size_t reg, const double length)
    : midpoint(p), segment(reg, length) {/* ... */}
  Point   midpoint;
  Segment segment;
};

//----------------------------------------------------------------------------//
// compares two segments based on their midpoints w/r to the track origin
struct MidpointSegmentCompare
{
  MidpointSegmentCompare(const Point &o) : d_origin(o) {/* ... */}
  bool operator() (const MidpointSegment &r0, const MidpointSegment &r1)
  {
    return distance(r0.midpoint, d_origin) < distance(r1.midpoint, d_origin);
  }
  const Point &d_origin;
};

//----------------------------------------------------------------------------//
void TrackSegmenter::segmentize(SP_geometry geometry, TrackCollection &tracks)
{
  Require(geometry);
  for (auto &angle_track: tracks.tracks())
  {
    for (auto &track: angle_track.second)
      segmentize(geometry, track);
  }
}

//----------------------------------------------------------------------------//
void TrackSegmenter::segmentize(SP_geometry geometry, Track::SP_track track)
{
  Require(geometry);
  Require(track);
  if (track->reversed())
    return;
  using detran_utilities::soft_equiv;
  typedef CSG_Node::vec_point vec_point;
  track->clear_segments();

  // starting point, end point, track length, and direction
  Point P0 = track->enter();
  Point P1 = track->exit();
  double L = distance(P0, P1);
  Point  D = (P1 - P0) * (1.0 / L);

  // define the ray to start just slightly behind the entrance so the first
  // intersection is automatically included in the intersections, and correct
  // the maximum length to go just beyond the exit to ensure it's included.
  double eps = 1.0e-9;
  Ray ray(P0 - eps*D, D);
  double ray_length = L + 2.0*eps;

  // vector of segments with their midpoints
  std::vector<MidpointSegment> segments;

  // loop through all the regions
  bool found = false;
  for (size_t r = 0; r < geometry->number_regions(); ++r)
  {
    auto region = geometry->region(r);

    if (!track_and_region_bounds_overlap(region, P0, P1, eps))
      continue;

    if (!region->intersects_bounding_box(ray, ray_length))
      continue;

    // get all intersections with the node constituents
    vec_point points = region->top_node()->intersections(ray, ray_length);

    if (points.size() < 2)
      continue;
    found = true;
    for (size_t i = 0; i + 1 < points.size(); ++i)
    {
      if (soft_equiv(std::abs(distance(points[i], points[i+1])), 0.0)) continue;

      // make sure we have proper order
      Assert(distance(points[i], P0) < distance(points[i+1], P0));

      // compute the midpoint
      Point midpoint = 0.5 * (points[i] + points[i+1]);

      // compute and add the segment if the region contains the midpoint
      if (region->contains(midpoint))
      {
        double segment_length = distance(points[i], points[i+1]);
        segments.push_back(MidpointSegment(midpoint, r, segment_length));
      }
    } // end points
  } // end regions
  Assert(found);
  // sort the segments in the order they appear in the track
  std::sort(segments.begin(), segments.end(), MidpointSegmentCompare(P0));

#ifdef DETRAN_ENABLE_DEBUG
  double track_length = 0;
  double ref_track_length = distance(track->enter(), track->exit());
  for (size_t i = 0; i < segments.size(); ++i)
    track_length += segments[i].segment.length();
  Ensurev(soft_equiv(track_length, ref_track_length, 1e-12),
          "Actual length:   " + AsString(ref_track_length) +
          "Computed length: " + AsString(track_length));
#endif

  // add them to the track
  for (size_t i = 0; i < segments.size(); ++i)
    track->add_segment(segments[i].segment);
}

} // end namespace detran_geometry

//----------------------------------------------------------------------------//
//              end of file TrackSegmenter.cc
//----------------------------------------------------------------------------//
