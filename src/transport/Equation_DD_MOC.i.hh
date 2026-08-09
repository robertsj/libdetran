//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   Equation_DD_MOC.i.hh
 *  @brief  Equation_DD_MOC inline member definitions.
 */
//---------------------------------------------------------------------------//

#ifndef detran_EQUATION_DD_MOC_I_HH_
#define detran_EQUATION_DD_MOC_I_HH_

namespace detran
{

//---------------------------------------------------------------------------//
inline void Equation_DD_MOC::solve(const size_t       region,
                                   const double       length,
                                   const double       width,
                                   moments_type      &source,
                                   double            &psi_in,
                                   double            &psi_out,
                                   moments_type      &phi,
                                   angular_flux_type &psi)
{
  Require(region < d_mesh->number_cells());
  Require(length > 0.0);

  const double sigma = d_material->sigma_t(d_mat_map[region], d_g);
  double optical_length = length;
  if (d_mesh->dimension() == 2)
    optical_length *= d_inv_sin[d_polar];
  d_last_segment_optical_length = optical_length;

  const double coef = 2.0 / optical_length;
  const double psi_average =
      (source[region] + coef * psi_in) / (sigma + coef);
  d_last_segment_angular_flux = psi_average;

  psi_out = 2.0 * psi_average - psi_in;

  const double contribution =
      psi_average * width * length / d_mesh->volume(region);
  phi[region] += d_quadrature->weight(d_angle) * contribution;

  if (d_update_psi)
    psi[region] += contribution;
}

} // end namespace detran

#endif // detran_EQUATION_DD_MOC_I_HH_

//---------------------------------------------------------------------------//
//              end of Equation_DD_MOC.i.hh
//---------------------------------------------------------------------------//
