//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  QuadraticFeature.cc
 *  @brief Analytic conic features from quadratic surfaces.
 */
//----------------------------------------------------------------------------//

#include "QuadraticFeature.hh"
#include "utilities/DBC.hh"
#include <algorithm>
#include <cctype>
#include <cmath>

namespace detran_geometry
{

namespace
{

const double eps = 1.0e-12;

std::array<int, 3>
plane_axes(const std::string &plane)
{
  const std::string p = normalize_coordinate_plane(plane);
  if (p == "xy") return {{0, 1, 2}};
  if (p == "xz") return {{0, 2, 1}};
  return {{1, 2, 0}};
}

std::array<double, 4>
axis_column(const int axis)
{
  std::array<double, 4> column = {{0.0, 0.0, 0.0, 0.0}};
  column[axis] = 1.0;
  return column;
}

double
quadratic_form(const std::array<double, 16> &q,
               const std::array<double, 4> &a,
               const std::array<double, 4> &b)
{
  double value = 0.0;
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j)
      value += a[i] * q[4*i + j] * b[j];
  return value;
}

Conic2D::Coefficients
coefficients_from_matrix(const double s[3][3])
{
  return {{s[0][0], 2.0*s[0][1], s[1][1],
           2.0*s[0][2], 2.0*s[1][2], s[2][2]}};
}

} // namespace

//----------------------------------------------------------------------------//
std::string
normalize_coordinate_plane(const std::string &plane)
{
  std::string p = plane;
  std::transform(p.begin(), p.end(), p.begin(), ::tolower);
  Insist(p == "xy" || p == "xz" || p == "yz",
         "coordinate plane must be xy, xz, or yz.");
  return p;
}

//----------------------------------------------------------------------------//
Conic2D::Conic2D(const std::string &plane,
                 const Coefficients &coefficients,
                 const int material,
                 const std::string &source)
  : d_plane(normalize_coordinate_plane(plane)),
    d_coefficients(coefficients),
    d_center({{0.0, 0.0}}),
    d_axes({{0.0, 0.0}}),
    d_angle(0.0),
    d_material(material),
    d_source(source),
    d_real(false),
    d_bounded(false)
{
  for (double &coefficient : d_coefficients)
    if (std::abs(coefficient) < 1.0e-14) coefficient = 0.0;
  classify();
}

//----------------------------------------------------------------------------//
std::array<std::string, 2>
Conic2D::axis_labels() const
{
  if (d_plane == "xy") return {{"x", "y"}};
  if (d_plane == "xz") return {{"x", "z"}};
  return {{"y", "z"}};
}

//----------------------------------------------------------------------------//
bool Conic2D::is_ellipse() const
{
  return d_real && d_bounded && d_axes[0] > eps && d_axes[1] > eps;
}

//----------------------------------------------------------------------------//
bool Conic2D::is_point() const
{
  return d_real && d_bounded && d_axes[0] <= eps && d_axes[1] <= eps;
}

//----------------------------------------------------------------------------//
double Conic2D::evaluate(const double u, const double v) const
{
  const double A = d_coefficients[0];
  const double B = d_coefficients[1];
  const double C = d_coefficients[2];
  const double D = d_coefficients[3];
  const double E = d_coefficients[4];
  const double F = d_coefficients[5];
  return A*u*u + B*u*v + C*v*v + D*u + E*v + F;
}

//----------------------------------------------------------------------------//
bool Conic2D::contains(const double u,
                       const double v,
                       const double tolerance) const
{
  return d_real && d_bounded && evaluate(u, v) <= tolerance;
}

//----------------------------------------------------------------------------//
Conic2D::Bounds Conic2D::bounds() const
{
  Insist(d_real && d_bounded, "bounds require a bounded real conic.");
  const double ca = std::cos(d_angle);
  const double sa = std::sin(d_angle);
  const double du = std::sqrt((d_axes[0]*ca)*(d_axes[0]*ca) +
                              (d_axes[1]*sa)*(d_axes[1]*sa));
  const double dv = std::sqrt((d_axes[0]*sa)*(d_axes[0]*sa) +
                              (d_axes[1]*ca)*(d_axes[1]*ca));
  return {{d_center[0] - du, d_center[0] + du,
           d_center[1] - dv, d_center[1] + dv}};
}

//----------------------------------------------------------------------------//
Conic2D::VecPoint2
Conic2D::sample_points(const size_t number) const
{
  Insist(number >= 4, "at least four conic sample points are required.");
  Insist(d_real && d_bounded, "sampling requires a bounded real conic.");
  if (is_point()) return VecPoint2(1, d_center);

  VecPoint2 points;
  points.reserve(number);
  const double ca = std::cos(d_angle);
  const double sa = std::sin(d_angle);
  const double two_pi = 2.0 * std::acos(-1.0);
  for (size_t i = 0; i < number; ++i)
  {
    const double theta = two_pi * static_cast<double>(i) /
                         static_cast<double>(number);
    const double du = d_axes[0] * std::cos(theta);
    const double dv = d_axes[1] * std::sin(theta);
    points.push_back({{d_center[0] + ca*du - sa*dv,
                       d_center[1] + sa*du + ca*dv}});
  }
  return points;
}

//----------------------------------------------------------------------------//
void Conic2D::classify()
{
  const double A = d_coefficients[0];
  const double B = d_coefficients[1];
  const double C = d_coefficients[2];
  const double D = d_coefficients[3];
  const double E = d_coefficients[4];
  const double h = 0.5 * B;
  const double det = A*C - h*h;

  if (std::abs(det) <= eps)
  {
    d_real = false;
    d_bounded = false;
    return;
  }

  d_center[0] = 0.5 * (h*E - C*D) / det;
  d_center[1] = 0.5 * (h*D - A*E) / det;
  const double k = evaluate(d_center[0], d_center[1]);
  if (std::abs(k) <= eps)
  {
    d_real = true;
    d_bounded = true;
    d_axes = {{0.0, 0.0}};
    return;
  }

  const double trace = A + C;
  const double delta = std::sqrt((A - C)*(A - C) + B*B);
  double lambda0 = 0.5 * (trace + delta);
  double lambda1 = 0.5 * (trace - delta);

  if (std::abs(B) <= eps && A <= C)
  {
    lambda0 = A;
    lambda1 = C;
    d_angle = 0.0;
  }
  else if (std::abs(B) <= eps)
  {
    lambda0 = A;
    lambda1 = C;
    d_angle = 0.0;
  }
  else
  {
    const double vx = h;
    const double vy = lambda0 - A;
    d_angle = std::atan2(vy, vx);
  }

  if (lambda0 * lambda1 <= 0.0)
  {
    d_real = true;
    d_bounded = false;
    return;
  }

  const double a2 = -k / lambda0;
  const double b2 = -k / lambda1;
  if (a2 < -eps || b2 < -eps)
  {
    d_real = false;
    d_bounded = true;
    return;
  }

  d_real = true;
  d_bounded = true;
  d_axes[0] = std::sqrt(std::max(0.0, a2));
  d_axes[1] = std::sqrt(std::max(0.0, b2));
}

//----------------------------------------------------------------------------//
Conic2D
slice_quadratic_surface(const QuadraticSurface &surface,
                        const std::string &plane,
                        const double coordinate,
                        const int material,
                        const std::string &source)
{
  const auto axes = plane_axes(plane);
  const auto q = surface.homogeneous_matrix();
  std::array<double, 4> columns[3] =
      {axis_column(axes[0]), axis_column(axes[1]), {{0.0, 0.0, 0.0, 1.0}}};
  columns[2][axes[2]] = coordinate;

  double s[3][3] = {{0.0, 0.0, 0.0},
                    {0.0, 0.0, 0.0},
                    {0.0, 0.0, 0.0}};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      s[i][j] = quadratic_form(q, columns[i], columns[j]);
  return Conic2D(plane, coefficients_from_matrix(s), material, source);
}

//----------------------------------------------------------------------------//
Conic2D
project_quadratic_surface(const QuadraticSurface &surface,
                          const std::string &plane,
                          const int material,
                          const std::string &source)
{
  const auto axes = plane_axes(plane);
  const auto q = surface.homogeneous_matrix();
  std::array<double, 4> columns[3] =
      {axis_column(axes[0]), axis_column(axes[1]), {{0.0, 0.0, 0.0, 1.0}}};
  const std::array<double, 4> direction = axis_column(axes[2]);

  double c[3][3] = {{0.0, 0.0, 0.0},
                    {0.0, 0.0, 0.0},
                    {0.0, 0.0, 0.0}};
  double b[3] = {0.0, 0.0, 0.0};
  const double a = quadratic_form(q, direction, direction);
  for (int i = 0; i < 3; ++i)
  {
    b[i] = 2.0 * quadratic_form(q, direction, columns[i]);
    for (int j = 0; j < 3; ++j)
      c[i][j] = quadratic_form(q, columns[i], columns[j]);
  }

  double s[3][3] = {{0.0, 0.0, 0.0},
                    {0.0, 0.0, 0.0},
                    {0.0, 0.0, 0.0}};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      s[i][j] = 4.0 * a * c[i][j] - b[i] * b[j];
  return Conic2D(plane, coefficients_from_matrix(s), material, source);
}

} // end namespace detran_geometry

//----------------------------------------------------------------------------//
//              end of file QuadraticFeature.cc
//----------------------------------------------------------------------------//
