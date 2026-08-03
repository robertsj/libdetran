//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   Equation_SC_MOC.i.hh
 *  @author Jeremy Roberts
 *  @date   Mar 31, 2012
 *  @brief  Equation_SC_MOC inline member definitions.
 */
//---------------------------------------------------------------------------//

#ifndef detran_EQUATION_SC_MOC_I_HH_
#define detran_EQUATION_SC_MOC_I_HH_

#include <iostream>

namespace detran
{

//---------------------------------------------------------------------------//
inline void Equation_SC_MOC::solve(const size_t       region,
                                   const double       length,
                                   const double       width,
                                   moments_type      &source,
                                   double            &psi_in,
                                   double            &psi_out,
                                   moments_type      &phi,
                                   angular_flux_type &psi)
{
  using std::cout;
  using std::endl;

  // Preconditions.
  Require(region < d_mesh->number_cells());

  double sigma = d_material->sigma_t(d_mat_map[region], d_g);
  // 2-D tracks are projected onto x-y; 3-D tracks are full paths already.
  double optical_length = length;
  if (d_mesh->dimension() == 2)
    optical_length *= d_inv_sin[d_polar];
  d_last_segment_optical_length = optical_length;
  double inv_volume = 1.0 / d_mesh->volume(region);

  // Coefficients from Hebert.
  double A = std::exp(-sigma * optical_length);
  double B = (1.0 - A) / sigma;
  double C = (optical_length / sigma) * (1.0 - B / optical_length);
  //double C = (optical_length / sigma) * (1.0 - (1.0-A)/(optical_length*sigma));

  // Segment outgoing angular flux.
  psi_out = A * psi_in + B * source[region];


//  if (!(source[region] > 0.0 ? psi_out > 0.0 : true))
//  {
//    cout << "  region = " << region << endl;
//    cout << "  psi_in = " << psi_in << endl;
//    cout << " psi_out = " << psi_out << endl;
//    cout << "   sigma = " << sigma << endl;
//    cout << " optical length = " << optical_length << endl;
//    cout << "       A = " << A << endl;
//    cout << "       B = " << B << endl;
//    cout << "  source = " << source[region] << endl;
//  }
//  Ensure(source[region] > 0.0 ? psi_out > 0.0 : true);

  // Segment average angular flux.
  double psi_average = (1.0 / optical_length) * (B * psi_in + C * source[region]);
  d_last_segment_angular_flux = psi_average;

//  cout << "        t = " << optical_length << endl;
//  cout << "        A = " << A << endl;
//  cout << "        B = " << B << endl;
//  cout << "        C = " << C << endl;
//  cout << "   source = " << source[region] << endl;
//  cout << "  psi_in  = " << psi_in  << endl;
//  cout << "  psi_out = " << psi_out << endl;
//  cout << "  psi_seg = " << psi_average << endl;
//  cout << "   length = " << length << endl;
//  cout << "    space = " << d_spacing << endl;

  // Contribution to region average angular flux.
  psi_average *= width * length * inv_volume;

  // Contribution to region average scalar flux.
  phi[region] += d_quadrature->weight(d_angle) * psi_average;

//  cout << "  psi_reg = " << psi_average << endl;
//  cout << "   weight = " << d_quadrature->weight(d_angle) << endl;
//  cout << "  phi_reg = " << phi[region] << endl;

  // Store angular flux if needed.
  if (d_update_psi) psi[region] += psi_average;

}

} // end namespace detran

#endif /* detran_EQUATION_SC_MOC_I_HH_ */

//---------------------------------------------------------------------------//
//              end of Equation_SC_MOC.i.hh
//---------------------------------------------------------------------------//
