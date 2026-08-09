//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   Equation_DD_MOC.hh
 *  @brief  Equation_DD_MOC class definition.
 */
//---------------------------------------------------------------------------//

#ifndef detran_EQUATION_DD_MOC_HH_
#define detran_EQUATION_DD_MOC_HH_

#include "Equation_MOC.hh"

namespace detran
{

//---------------------------------------------------------------------------//
/**
 *  @class Equation_DD_MOC
 *  @brief Diamond-difference discretization for MOC track segments.
 *
 *  For a flat source over a track segment, this applies the same
 *  diamond-difference relation used by the one-dimensional SN equation:
 *  @f[
 *      \bar{\psi} =
 *      \frac{Q + (2/l)\psi_{in}}{\Sigma_t + 2/l},
 *      \qquad
 *      \psi_{out} = 2\bar{\psi} - \psi_{in}.
 *  @f]
 *  In 2-D product-quadrature MOC, \f$l\f$ is the true path length through
 *  the extruded segment, i.e. the projected track length divided by
 *  \f$\sin\theta\f$.
 *
 *  Reference: A. Hebert, <em>Applied Reactor Physics</em>.
 *
 *  @sa Equation_SC_MOC
 */
//---------------------------------------------------------------------------//

class TRANSPORT_EXPORT Equation_DD_MOC: public Equation_MOC
{

public:

  typedef Equation_MOC Base;

  /// Constructor.
  Equation_DD_MOC(SP_mesh mesh,
                  SP_material material,
                  SP_quadrature quadrature,
                  const bool update_psi);

  /// Solve for the segment-average and outgoing angular fluxes.
  inline void solve(const size_t       region,
                    const double       length,
                    const double       width,
                    moments_type      &source,
                    double            &psi_in,
                    double            &psi_out,
                    moments_type      &phi,
                    angular_flux_type &psi);

  /// Setup the equations for a group.
  void setup_group(const size_t g);

  /// Setup the equations for an octant.
  void setup_octant(const size_t o);

  /// Setup the equations for an azimuth.
  void setup_azimuth(const size_t a);

  /// Setup the equations for a polar angle.
  void setup_polar(const size_t p);

  /// Return the unweighted average angular flux from the last segment solve.
  double last_segment_angular_flux() const
  {
    return d_last_segment_angular_flux;
  }

  /// Return the optical length used by the last segment solve.
  double last_segment_optical_length() const
  {
    return d_last_segment_optical_length;
  }

private:

  /// Inverse polar sines.
  detran_utilities::vec_dbl d_inv_sin;

  /// Last unweighted segment-average angular flux.
  double d_last_segment_angular_flux;

  /// Last segment optical length.
  double d_last_segment_optical_length;

};

} // end namespace detran

//---------------------------------------------------------------------------//
// INLINE FUNCTIONS
//---------------------------------------------------------------------------//

#include "Equation_DD_MOC.i.hh"

#endif // detran_EQUATION_DD_MOC_HH_

//---------------------------------------------------------------------------//
//              end of Equation_DD_MOC.hh
//---------------------------------------------------------------------------//
