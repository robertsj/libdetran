//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  QuadraticSurface.cc
 *  @brief QuadraticSurface member definition
 *  @note  Copyright (C) 2013 Jeremy Roberts
 */
//----------------------------------------------------------------------------//

#include "QuadraticSurface.hh"
#include "utilities/SoftEquivalence.hh"
#include <cmath>

namespace detran_geometry
{

//----------------------------------------------------------------------------//
QuadraticSurface::
QuadraticSurface(c_double A, c_double B, c_double C, c_double D, c_double E,
                 c_double F, c_double G, c_double H, c_double I, c_double J)
  : d_A(A), d_B(B), d_C(C),
    d_D(D), d_E(E), d_F(F),
    d_G(G), d_H(H), d_I(I),
    d_J(J),
    d_M()
{
  double m[] = {2*d_A,   d_D,   d_E,   d_G,
                  d_D, 2*d_B,   d_F,   d_H,
                  d_E,   d_F, 2*d_C,   d_I,
                  d_G,   d_H,   d_I, 2*d_J};
  for (size_t i = 0; i < d_M.size(); ++i) d_M[i] = m[i];
}

//----------------------------------------------------------------------------//
double QuadraticSurface::f(const Point &r)
{
  double x = r.x(), y = r.y(), z = r.z();
  return d_A*x*x + d_B*y*y + d_C*z*z + d_D*x*y + d_E*x*z + d_F*y*z +
         d_G*x + d_H*y + d_I*z + d_J;
}

//----------------------------------------------------------------------------//
QuadraticSurface::vec_point
QuadraticSurface::intersections(const Ray     &r,
                                const double   max_t)
{
  double R_a[4] = {r.origin.x(),    r.origin.y(),    r.origin.z(),    1.0};
  double D_a[4] = {r.direction.x(), r.direction.y(), r.direction.z(), 0.0};
  double M_R[4] = {0.0, 0.0, 0.0, 0.0};
  double M_D[4] = {0.0, 0.0, 0.0, 0.0};
  for (size_t i = 0; i < 4; ++i)
  {
    for (size_t j = 0; j < 4; ++j)
    {
      M_R[i] += d_M[4*i + j] * R_a[j];
      M_D[i] += d_M[4*i + j] * D_a[j];
    }
  }
  double a = 0.0;
  double b = 0.0;
  double c = 0.0;
  for (size_t i = 0; i < 4; ++i)
  {
    a += D_a[i] * M_D[i];
    b += D_a[i] * M_R[i] + R_a[i] * M_D[i];
    c += R_a[i] * M_R[i];
  }
  double t[] = {0.0, 0.0};

  if (std::abs(a) < 1.0e-13)
  {
    // for a ~ 0, reduces to linear
    if (std::abs(b) > 1.0e-13) t[0] = -c / b;
  }
  else if (b*b > 4.0*a*c)
  {
    t[0] = (-b + std::sqrt(b*b - 4.0*a*c)) / (2.0*a);
    t[1] = (-b - std::sqrt(b*b - 4.0*a*c)) / (2.0*a);
  }

  vec_point points;
  bool idx[] = {t[1] <= t[0], t[1] > t[0]};
  for (size_t i = 0; i < 2; ++i)
  {
    double tt = t[idx[i]];
    if (tt <= 0.0) continue; // neglect intersections behind us
    if (max_t < 0 || tt <= max_t) points.push_back(r.origin + tt*r.direction);
  }
  return points;
}

//----------------------------------------------------------------------------//
std::array<double, 10>
QuadraticSurface::coefficients() const
{
  return {{d_A, d_B, d_C, d_D, d_E, d_F, d_G, d_H, d_I, d_J}};
}

//----------------------------------------------------------------------------//
std::array<double, 16>
QuadraticSurface::homogeneous_matrix() const
{
  std::array<double, 16> q;
  for (size_t i = 0; i < d_M.size(); ++i) q[i] = 0.5 * d_M[i];
  return q;
}

} // end namespace detran_geometry

//----------------------------------------------------------------------------//
//              end of file QuadraticSurface.hh
//----------------------------------------------------------------------------//
