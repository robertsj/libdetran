//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  QuadraticFeature.hh
 *  @brief Analytic conic features from quadratic surfaces.
 */
//----------------------------------------------------------------------------//

#ifndef detran_geometry_QUADRATICFEATURE_HH_
#define detran_geometry_QUADRATICFEATURE_HH_

#include "geometry/QuadraticSurface.hh"
#include "geometry/geometry_export.hh"
#include <array>
#include <string>
#include <vector>

namespace detran_geometry
{

/**
 *  @class Conic2D
 *  @ingroup detran_geometry_csg_tracking
 *  @brief A two-dimensional conic in real model coordinates.
 *
 *  The coefficients define
 *  @f[
 *      A u^2 + B u v + C v^2 + D u + E v + F = 0
 *  @f]
 *  on one of the coordinate planes `xy`, `xz`, or `yz`.  Conics are produced
 *  by analytic plane slices and orthographic projections of QuadraticSurface
 *  objects.  For ellipses, the center, semi-axes, and rotation angle are
 *  available directly for visualization and mesh-feature seeding.
 */
class GEOMETRY_EXPORT Conic2D
{

public:

  typedef std::array<double, 2>  Point2;
  typedef std::array<double, 4>  Bounds;
  typedef std::array<double, 6>  Coefficients;
  typedef std::vector<Point2>    VecPoint2;

  /// Construct a conic from coefficients on a coordinate plane.
  Conic2D(const std::string &plane,
          const Coefficients &coefficients,
          int material = -1,
          const std::string &source = "quadratic");

  /// Coordinate plane name: `xy`, `xz`, or `yz`.
  const std::string& plane() const { return d_plane; }
  /// Axis labels corresponding to the two conic coordinates.
  std::array<std::string, 2> axis_labels() const;
  /// Raw conic coefficients.
  const Coefficients& coefficients() const { return d_coefficients; }
  /// Ellipse center or tangent point when available.
  const Point2& center() const { return d_center; }
  /// Semi-axis lengths for bounded real ellipses; zero for a tangent point.
  const Point2& axes() const { return d_axes; }
  /// Rotation angle of the first semi-axis relative to the first plane axis.
  double angle() const { return d_angle; }
  /// Optional material identifier attached by the caller.
  int material() const { return d_material; }
  /// Caller-defined provenance label.
  const std::string& source() const { return d_source; }

  /// True if the conic has a real locus.
  bool has_real_points() const { return d_real; }
  /// True if the conic is a bounded ellipse with nonzero area.
  bool is_ellipse() const;
  /// True if the conic collapsed to a single tangent point.
  bool is_point() const;
  /// True if the classified conic is bounded.
  bool is_bounded() const { return d_bounded; }

  /// Evaluate the conic residual at `(u, v)`.
  double evaluate(double u, double v) const;
  /// Return true when `(u, v)` is inside or on a bounded footprint.
  bool contains(double u, double v, double tolerance = 1.0e-12) const;
  /// Bounding box `(umin, umax, vmin, vmax)` for bounded conics.
  Bounds bounds() const;
  /// Ordered boundary samples for plotting bounded conics.
  VecPoint2 sample_points(size_t number = 96) const;

private:

  void classify();

  std::string  d_plane;
  Coefficients d_coefficients;
  Point2       d_center;
  Point2       d_axes;
  double       d_angle;
  int          d_material;
  std::string  d_source;
  bool         d_real;
  bool         d_bounded;

};

/// Validate and normalize a coordinate plane name.
GEOMETRY_EXPORT std::string normalize_coordinate_plane(const std::string &plane);

/**
 *  @brief Slice a quadratic surface by a coordinate plane.
 *
 *  The returned Conic2D is exact for the surface coefficients.  No ray tracing
 *  or sampling is involved.
 */
GEOMETRY_EXPORT Conic2D
slice_quadratic_surface(const QuadraticSurface &surface,
                        const std::string &plane,
                        double coordinate,
                        int material = -1,
                        const std::string &source = "quadratic_slice");

/**
 *  @brief Orthographically project a quadratic surface onto a coordinate plane.
 *
 *  The silhouette is formed by substituting
 *  `p(u,v,t) = p0 + u e1 + v e2 + t d` into the surface and setting the
 *  quadratic discriminant in `t` to zero.  For ellipsoids this returns the exact
 *  projected footprint boundary.
 */
GEOMETRY_EXPORT Conic2D
project_quadratic_surface(const QuadraticSurface &surface,
                          const std::string &plane,
                          int material = -1,
                          const std::string &source = "quadratic_projection");

} // end namespace detran_geometry

#endif // detran_geometry_QUADRATICFEATURE_HH_

//----------------------------------------------------------------------------//
//              end of file QuadraticFeature.hh
//----------------------------------------------------------------------------//
