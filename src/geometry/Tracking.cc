//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  Tracking.cc
 *  @brief Explicit geometry tracking API implementation.
 */
//----------------------------------------------------------------------------//

#include "geometry/Tracking.hh"
#include "geometry/Track.hh"
#include "geometry/TrackSegmenter.hh"
#include "angle/ProductQuadrature.hh"
#include "utilities/DBC.hh"
#include "utilities/SoftEquivalence.hh"
#include <algorithm>
#include <cmath>
#include <limits>

namespace detran_geometry
{

namespace
{

//----------------------------------------------------------------------------//
Point normalized(const Point &omega)
{
  double n = distance(omega);
  Require(n > 0.0);
  return omega * (1.0 / n);
}

//----------------------------------------------------------------------------//
double clamp(double v, double lo, double hi)
{
  return std::min(std::max(v, lo), hi);
}

//----------------------------------------------------------------------------//
double dot(const Point &a, const Point &b)
{
  return a.x() * b.x() + a.y() * b.y() + a.z() * b.z();
}

//----------------------------------------------------------------------------//
Point cross(const Point &a, const Point &b)
{
  return Point(a.y() * b.z() - a.z() * b.y(),
               a.z() * b.x() - a.x() * b.z(),
               a.x() * b.y() - a.y() * b.x());
}

//----------------------------------------------------------------------------//
Point clamp_to_box(const Point &p, const Point &upper)
{
  return Point(clamp(p.x(), 0.0, upper.x()),
               clamp(p.y(), 0.0, upper.y()),
               clamp(p.z(), 0.0, upper.z()));
}

//----------------------------------------------------------------------------//
bool clip_axis(double origin,
               double direction,
               double lo,
               double hi,
               double &t_min,
               double &t_max)
{
  const double eps = 1.0e-14;
  if (std::fabs(direction) < eps)
    return origin >= lo - eps && origin <= hi + eps;

  double t0 = (lo - origin) / direction;
  double t1 = (hi - origin) / direction;
  if (t0 > t1) std::swap(t0, t1);
  t_min = std::max(t_min, t0);
  t_max = std::min(t_max, t1);
  return t_min <= t_max;
}

//----------------------------------------------------------------------------//
bool clip_line_to_box(const Point &base,
                      const Point &direction,
                      const Point &upper,
                      Point &enter,
                      Point &exit)
{
  double t_min = -std::numeric_limits<double>::infinity();
  double t_max =  std::numeric_limits<double>::infinity();

  for (int d = 0; d < 3; ++d)
  {
    if (!clip_axis(base[d], direction[d], 0.0, upper[d], t_min, t_max))
      return false;
  }
  if (t_max <= t_min)
    return false;

  enter = clamp_to_box(base + direction * t_min, upper);
  exit  = clamp_to_box(base + direction * t_max, upper);
  return distance(enter, exit) > 0.0;
}

//----------------------------------------------------------------------------//
bool clip_line_to_box_2d(const Point &base,
                         const Point &direction,
                         double x,
                         double y,
                         Point &enter,
                         Point &exit)
{
  return clip_line_to_box(base, direction, Point(x, y, 0.0), enter, exit);
}

//----------------------------------------------------------------------------//
std::vector<Point> box_corners(const Point &upper)
{
  std::vector<Point> corners;
  corners.reserve(8);
  for (int k = 0; k < 2; ++k)
  {
    for (int j = 0; j < 2; ++j)
    {
      for (int i = 0; i < 2; ++i)
      {
        corners.push_back(Point(i ? upper.x() : 0.0,
                                j ? upper.y() : 0.0,
                                k ? upper.z() : 0.0));
      }
    }
  }
  return corners;
}

//----------------------------------------------------------------------------//
void normal_basis(const Point &omega, Point &u, Point &v)
{
  Point reference = std::fabs(omega.z()) < 0.9 ? Point(0.0, 0.0, 1.0)
                                               : Point(0.0, 1.0, 0.0);
  u = normalized(cross(reference, omega));
  v = normalized(cross(omega, u));
}

} // namespace

//----------------------------------------------------------------------------//
Direction::Direction(int k0, int k1, const Point &w, double wt)
  : key0(k0)
  , key1(k1)
  , omega(normalized(w))
  , weight(wt)
{
  Require(weight >= 0.0);
}

//----------------------------------------------------------------------------//
void DirectionSet2D::add(const Direction &direction)
{
  Require(detran_utilities::soft_equiv(direction.omega.z(), 0.0));
  d_directions.push_back(direction);
}

//----------------------------------------------------------------------------//
DirectionSet2D
DirectionSet2D::from_product_quadrature(
    std::shared_ptr<detran_angle::ProductQuadrature> q)
{
  Require(q);
  Require(q->dimension() == 2);

  DirectionSet2D directions;
  for (size_t o = 0; o < q->number_octants(); ++o)
  {
    for (size_t a = 0; a < q->number_angles_octant(); ++a)
    {
      directions.add(Direction(o,
                               a,
                               Point(q->mu(o, a), q->eta(o, a), 0.0),
                               q->weight(a)));
    }
  }
  return directions;
}

//----------------------------------------------------------------------------//
void DirectionSet3D::add(const Direction &direction)
{
  d_directions.push_back(direction);
}

//----------------------------------------------------------------------------//
DirectionSet3D
DirectionSet3D::from_product_quadrature(
    std::shared_ptr<detran_angle::ProductQuadrature> q)
{
  Require(q);
  Require(q->dimension() == 3);

  DirectionSet3D directions;
  for (size_t o = 0; o < q->number_octants(); ++o)
  {
    for (size_t a = 0; a < q->number_angles_octant(); ++a)
    {
      directions.add(Direction(o,
                               a,
                               Point(q->mu(o, a), q->eta(o, a), q->xi(o, a)),
                               q->weight(a)));
    }
  }
  return directions;
}

//----------------------------------------------------------------------------//
TrackingOptions::TrackingOptions()
  : spacing(0.1)
  , minimum_tracks(1)
  , symmetric_tracks(false)
  , normalize_lengths(false)
{
  /* ... */
}

//----------------------------------------------------------------------------//
TrackCollection::SP_trackcollection
Tracker2D::track(Geometry2D::SP_geometry2d geometry,
                 const DirectionSet2D &directions,
                 const TrackingOptions &options) const
{
  Require(geometry);
  Require(geometry->dimension() == 2);
  Require(!directions.empty());
  Require(options.spacing > 0.0);
  Require(options.minimum_tracks > 0);
  Assertv(!options.symmetric_tracks,
          "Tracker2D expects every requested direction to be listed explicitly.");

  TrackCollection::map_track track_map;
  const double x = geometry->width_x();
  const double y = geometry->width_y();

  for (const auto &direction: directions.directions())
  {
    const Point omega = direction.omega;
    const Point normal(-omega.y(), omega.x(), 0.0);
    double projection[4] =
    {
      0.0,
      x * normal.x(),
      y * normal.y(),
      x * normal.x() + y * normal.y()
    };
    double p_min = *std::min_element(projection, projection + 4);
    double p_max = *std::max_element(projection, projection + 4);
    double span = p_max - p_min;
    int number_tracks = std::max(options.minimum_tracks,
                                 static_cast<int>(std::ceil(span / options.spacing)));
    double width = span / number_tracks;

    TrackCollection::vec_track tracks;
    for (int n = 0; n < number_tracks; ++n)
    {
      double offset = p_min + (n + 0.5) * width;
      Point base = normal * offset;
      Point enter, exit;
      if (clip_line_to_box_2d(base, omega, x, y, enter, exit))
      {
        tracks.push_back(std::make_shared<Track>(enter, exit, width));
      }
    }
    track_map[{direction.key0, direction.key1}] = tracks;
  }

  auto collection = std::make_shared<TrackCollection>(track_map);
  for (const auto &direction: directions.directions())
    collection->set_weight(direction.key0, direction.key1, direction.weight);

  TrackSegmenter::segmentize(geometry, *collection);
  if (options.normalize_lengths)
    collection->normalize(collection->volume());
  return collection;
}

//----------------------------------------------------------------------------//
TrackCollection::SP_trackcollection
Tracker3D::track(Geometry3D::SP_geometry3d geometry,
                 const DirectionSet3D &directions,
                 const TrackingOptions &options) const
{
  Require(geometry);
  Require(geometry->dimension() == 3);
  Require(!directions.empty());
  Require(options.spacing > 0.0);
  Require(options.minimum_tracks > 0);
  Assertv(!options.symmetric_tracks,
          "Tracker3D expects every requested direction to be listed explicitly.");

  TrackCollection::map_track track_map;
  const Point upper(geometry->width_x(), geometry->width_y(), geometry->width_z());
  const auto corners = box_corners(upper);

  for (const auto &direction: directions.directions())
  {
    Point u, v;
    normal_basis(direction.omega, u, v);

    double u_min =  std::numeric_limits<double>::infinity();
    double u_max = -std::numeric_limits<double>::infinity();
    double v_min =  std::numeric_limits<double>::infinity();
    double v_max = -std::numeric_limits<double>::infinity();
    for (const auto &corner: corners)
    {
      double pu = dot(corner, u);
      double pv = dot(corner, v);
      u_min = std::min(u_min, pu);
      u_max = std::max(u_max, pu);
      v_min = std::min(v_min, pv);
      v_max = std::max(v_max, pv);
    }

    const double u_span = u_max - u_min;
    const double v_span = v_max - v_min;
    int number_u = std::max(options.minimum_tracks,
                            static_cast<int>(std::ceil(u_span / options.spacing)));
    int number_v = std::max(options.minimum_tracks,
                            static_cast<int>(std::ceil(v_span / options.spacing)));
    const double du = u_span / number_u;
    const double dv = v_span / number_v;
    const double spatial_weight = du * dv;

    TrackCollection::vec_track tracks;
    for (int i = 0; i < number_u; ++i)
    {
      const double u_offset = u_min + (i + 0.5) * du;
      for (int j = 0; j < number_v; ++j)
      {
        const double v_offset = v_min + (j + 0.5) * dv;
        Point base = u * u_offset + v * v_offset;
        Point enter, exit;
        if (clip_line_to_box(base, direction.omega, upper, enter, exit))
        {
          tracks.push_back(
              std::make_shared<Track>(enter, exit, spatial_weight));
        }
      }
    }
    track_map[{direction.key0, direction.key1}] = tracks;
  }

  auto collection = std::make_shared<TrackCollection>(track_map);
  for (const auto &direction: directions.directions())
    collection->set_weight(direction.key0, direction.key1, direction.weight);

  TrackSegmenter::segmentize(geometry, *collection);
  if (options.normalize_lengths)
    collection->normalize(collection->volume());
  return collection;
}

} // namespace detran_geometry

//----------------------------------------------------------------------------//
//              end of file Tracking.cc
//----------------------------------------------------------------------------//
