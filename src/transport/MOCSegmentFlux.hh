//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   MOCSegmentFlux.hh
 *  @brief  Raw per-segment MOC sweep diagnostic records.
 */
//---------------------------------------------------------------------------//

#ifndef detran_MOCSEGMENTFLUX_HH_
#define detran_MOCSEGMENTFLUX_HH_

#include "transport/transport_export.hh"
#include "utilities/Definitions.hh"
#include <vector>

namespace detran
{

/**
 *  @struct MOCSegmentFlux
 *  @brief One solved characteristic segment from the most recent MOC sweep.
 *
 *  MOC stores cell-average angular flux in State when requested, but the
 *  characteristic solve naturally produces a richer segment-local view.  These
 *  records keep that raw view available for edit-style diagnostics without
 *  changing the primary solver state.
 */
struct TRANSPORT_EXPORT MOCSegmentFlux
{
  typedef detran_utilities::size_t size_t;

  MOCSegmentFlux()
    : group(0)
    , octant(0)
    , angle(0)
    , track(0)
    , segment(0)
    , region(0)
    , length(0.0)
    , optical_length(0.0)
    , spatial_weight(0.0)
    , psi_in(0.0)
    , psi_out(0.0)
    , psi_average(0.0)
  {
    /* ... */
  }

  size_t group;
  size_t octant;
  size_t angle;
  size_t track;
  size_t segment;
  size_t region;
  double length;
  double optical_length;
  double spatial_weight;
  double psi_in;
  double psi_out;
  double psi_average;
};

typedef std::vector<MOCSegmentFlux> vec_moc_segment_flux;

} // namespace detran

#endif // detran_MOCSEGMENTFLUX_HH_

//---------------------------------------------------------------------------//
//              end of file MOCSegmentFlux.hh
//---------------------------------------------------------------------------//
