//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   Sweeper2DMOC.cc
 *  @author robertsj
 *  @date   Nov 7, 2012
 *  @brief  Sweeper2DMOC class definition.
 */
//---------------------------------------------------------------------------//

#include "transport/Sweeper2DMOC.hh"
#include "transport/Equation_DD_MOC.hh"
#include "transport/Equation_SC_MOC.hh"

#include <iostream>
#ifdef DETRAN_ENABLE_OPENMP
#include <omp.h>
#endif

namespace detran
{

//---------------------------------------------------------------------------//
template <class EQ>
Sweeper2DMOC<EQ>::Sweeper2DMOC(SP_input input,
                               SP_mesh mesh,
                               SP_material material,
                               SP_quadrature quadrature,
                               SP_state state,
                               BoundaryBase<_2D>::SP_boundary boundary,
                               SP_sweepsource sweepsource)
  : Base(input, mesh, material, quadrature, state, boundary, sweepsource)
  , d_boundary(std::dynamic_pointer_cast<Boundary_T>(boundary))
{
  Require(d_boundary);
}

//---------------------------------------------------------------------------//
template <class EQ>
void Sweeper2DMOC<EQ>::sweep(moments_type &phi)
{
  SP_trackcollection tracks = d_boundary->tracks();
  Require(tracks);

  // Reset the flux moments accumulated by this sweep.
  phi.assign(d_mesh->number_cells(), 0.0);
  d_segment_flux.clear();
  d_segment_flux.reserve(tracks->number_segments());

  SP_quadrature q = std::dynamic_pointer_cast<detran_angle::ProductQuadrature>(
      d_quadrature);
  Require(q);

  Equation_T equation(d_mesh, d_material, q, d_update_psi);
  equation.setup_group(d_g);

  SweepSource<_2D>::sweep_source_type source(d_mesh->number_cells(), 0.0);

  for (size_t oo = 0; oo < q->number_octants(); ++oo)
  {
    size_t o = d_ordered_octants[oo];
    equation.setup_octant(o);

    for (size_t a = 0; a < q->number_angles_octant(); ++a)
    {
      equation.setup_azimuth(q->azimuth(a));
      equation.setup_polar(q->polar(a));

      d_sweepsource->source(d_g, o, a, source);

      State::angular_flux_type psi;
      if (d_update_psi)
        psi.assign(d_mesh->number_cells(), 0.0);

      if (d_update_boundary)
        d_boundary->update(d_g, o, a);

      const auto angle_tracks = tracks->tracks(o, a);
      for (size_t t = 0; t < angle_tracks.size(); ++t)
      {
        SP_track track = angle_tracks[t];
        double psi_out = (*d_boundary)(d_g, o, a, BoundaryMOC<_2D>::IN, t);

        for (int s = 0; s < track->number_segments(); ++s)
        {
          double psi_in = psi_out;
          const auto &segment = track->segment(s);
          equation.solve(segment.region(),
                         segment.length(),
                         track->spatial_weight(),
                         source,
                         psi_in,
                         psi_out,
                         phi,
                         psi);
          MOCSegmentFlux record;
          record.group = d_g;
          record.octant = o;
          record.angle = a;
          record.track = t;
          record.segment = s;
          record.region = segment.region();
          record.length = segment.length();
          record.optical_length = equation.last_segment_optical_length();
          record.spatial_weight = track->spatial_weight();
          record.psi_in = psi_in;
          record.psi_out = psi_out;
          record.psi_average = equation.last_segment_angular_flux();
          d_segment_flux.push_back(record);
        }

        (*d_boundary)(d_g, o, a, BoundaryMOC<_2D>::OUT, t) = psi_out;
      }

      if (d_update_psi)
        d_state->psi(d_g, o, a) = psi;
    }
  }

  ++d_number_sweeps;
}

//---------------------------------------------------------------------------//
// EXPLICIT INSTANTIATIONS
//---------------------------------------------------------------------------//

TRANSPORT_INSTANTIATE_EXPORT(Sweeper2DMOC<Equation_SC_MOC>)
TRANSPORT_INSTANTIATE_EXPORT(Sweeper2DMOC<Equation_DD_MOC>)
TRANSPORT_TEMPLATE_EXPORT(detran_utilities::SP<Sweeper2DMOC<Equation_SC_MOC> >)
TRANSPORT_TEMPLATE_EXPORT(detran_utilities::SP<Sweeper2DMOC<Equation_DD_MOC> >)

} // end namespace detran
