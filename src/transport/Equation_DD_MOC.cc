//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   Equation_DD_MOC.cc
 *  @brief  Equation_DD_MOC member definitions.
 */
//---------------------------------------------------------------------------//

#include "Equation_DD_MOC.hh"

namespace detran
{

//---------------------------------------------------------------------------//
Equation_DD_MOC::Equation_DD_MOC(SP_mesh       mesh,
                                 SP_material   material,
                                 SP_quadrature quadrature,
                                 const bool    update_psi)
  : Equation_MOC(mesh, material, quadrature, update_psi)
  , d_inv_sin(quadrature->number_polar_octant(), 0.0)
  , d_last_segment_angular_flux(0.0)
  , d_last_segment_optical_length(0.0)
{
  for (size_t p = 0; p < d_quadrature->number_polar_octant(); ++p)
    d_inv_sin[p] = 1.0 / d_quadrature->sin_theta(p);
}

//---------------------------------------------------------------------------//
void Equation_DD_MOC::setup_group(const size_t g)
{
  Require(g < d_material->number_groups());
  d_g = g;
}

//---------------------------------------------------------------------------//
void Equation_DD_MOC::setup_octant(const size_t octant)
{
  Require(octant < d_quadrature->number_octants());
  d_octant = octant;
}

//---------------------------------------------------------------------------//
void Equation_DD_MOC::setup_azimuth(const size_t a)
{
  Require(a < d_quadrature->number_azimuths_octant());
  d_azimuth = a;
}

//---------------------------------------------------------------------------//
void Equation_DD_MOC::setup_polar(const size_t p)
{
  Require(p < d_quadrature->number_polar_octant());
  d_polar = p;
  d_angle = d_quadrature->angle(d_azimuth, d_polar);
}

} // end namespace detran

//---------------------------------------------------------------------------//
//              end of Equation_DD_MOC.cc
//---------------------------------------------------------------------------//
