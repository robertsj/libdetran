//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   Sweeper3DMOC.hh
 *  @brief  Sweeper3DMOC class definition.
 */
//---------------------------------------------------------------------------//

#ifndef detran_SWEEPER3DMOC_HH_
#define detran_SWEEPER3DMOC_HH_

#include "transport/Sweeper.hh"
#include "transport/MOCSegmentFlux.hh"
#include "angle/ProductQuadrature.hh"
#include "boundary/BoundaryMOC.hh"
#include "geometry/Mesh.hh"
#include "geometry/Track.hh"
#include "geometry/TrackCollection.hh"

namespace detran
{

/**
 *  @class Sweeper3DMOC
 *  @brief Sweeper for 3-D MOC problems using product track data.
 */
template <class EQ>
class Sweeper3DMOC: public Sweeper<_3D>
{

public:

  typedef std::shared_ptr<Sweeper3DMOC>                SP_sweeper;
  typedef Sweeper<_3D>                                 Base;
  typedef typename Base::SP_state                      SP_state;
  typedef typename Base::SP_input                      SP_input;
  typedef typename Base::SP_material                   SP_material;
  typedef typename Base::SP_sweepsource                SP_sweepsource;
  typedef typename Base::moments_type                  moments_type;
  typedef typename Base::angular_flux_type             angular_flux_type;
  typedef typename Base::SP_tally                      SP_tally;
  typedef typename Base::vec_int                       vec_int;
  typedef typename Base::vec2_int                      vec2_int;
  typedef typename Base::vec3_int                      vec3_int;
  typedef typename Base::size_t                        size_t;
  typedef EQ                                           Equation_T;
  typedef BoundaryMOC<_3D>                             Boundary_T;
  typedef typename Boundary_T::SP_boundary             SP_moc_boundary;
  typedef detran_geometry::Mesh::SP_mesh               SP_mesh;
  typedef detran_angle::ProductQuadrature::SP_quadrature SP_quadrature;
  typedef detran_geometry::TrackCollection             TrackCollection;
  typedef TrackCollection::SP_trackcollection          SP_trackcollection;
  typedef detran_geometry::Track::SP_track             SP_track;
  typedef vec_moc_segment_flux                         segment_flux_type;

  /**
   *  @brief Constructor.
   *  @param    input       User input database.
   *  @param    mesh        Tracked mesh.
   *  @param    material    Material database.
   *  @param    quadrature  Angular quadrature for MOC.
   *  @param    state       State vectors.
   *  @param    boundary    Boundary based on tracks.
   *  @param    sweepsource Sweep source constructor.
   */
  Sweeper3DMOC(SP_input input,
               SP_mesh mesh,
               SP_material material,
               SP_quadrature quadrature,
               SP_state state,
               BoundaryBase<_3D>::SP_boundary boundary,
               SP_sweepsource sweepsource);

  /// Virtual destructor.
  virtual ~Sweeper3DMOC(){}

  /// Sweep.
  void sweep(moments_type &phi);

  /// Raw segment flux records from the most recent sweep.
  const segment_flux_type& segment_flux() const
  {
    return d_segment_flux;
  }

private:

  /// MOC boundary.
  SP_moc_boundary d_boundary;

  /// Raw per-segment diagnostic records for edit-style postprocessing.
  segment_flux_type d_segment_flux;

};

} // end namespace detran

#endif // detran_SWEEPER3DMOC_HH_

//---------------------------------------------------------------------------//
//              end of file Sweeper3DMOC.hh
//---------------------------------------------------------------------------//
