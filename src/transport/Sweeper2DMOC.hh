//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   Sweeper2DMOC.hh
 *  @author Jeremy Roberts
 *  @date   Mar 24, 2012
 *  @brief  Sweeper2DMOC class definition.
 */
//---------------------------------------------------------------------------//

#ifndef detran_SWEEPER2DMOC_HH_
#define detran_SWEEPER2DMOC_HH_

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
 *  @class Sweeper2DMOC
 *  @brief Sweeper for 2D MOC problems.
 */

template <class EQ>
class Sweeper2DMOC: public Sweeper<_2D>
{

public:
  //-------------------------------------------------------------------------//
  // TYPEDEFS
  //-------------------------------------------------------------------------//

  typedef std::shared_ptr<Sweeper2DMOC>	                SP_sweeper;
  typedef Sweeper<_2D>                                  Base;
  typedef typename Base::SP_state                       SP_state;
  typedef typename Base::SP_input                       SP_input;
  typedef typename Base::SP_material                    SP_material;
  typedef typename Base::SP_sweepsource                 SP_sweepsource;
  typedef typename Base::moments_type                   moments_type;
  typedef typename Base::angular_flux_type              angular_flux_type;
  typedef typename Base::SP_tally                       SP_tally;
  typedef typename Base::vec_int                        vec_int;
  typedef typename Base::vec2_int                       vec2_int;
  typedef typename Base::vec3_int                       vec3_int;
  typedef typename Base::size_t                         size_t;
  typedef EQ                                            Equation_T;
  typedef BoundaryMOC<_2D>                              Boundary_T;
  typedef typename Boundary_T::SP_boundary              SP_moc_boundary;
  typedef detran_geometry::Mesh::SP_mesh                SP_mesh;
  typedef detran_angle::ProductQuadrature::SP_quadrature SP_quadrature;
  typedef detran_geometry::TrackCollection              TrackCollection;
  typedef TrackCollection::SP_trackcollection           SP_trackcollection;
  typedef detran_geometry::Track::SP_track              SP_track;
  typedef vec_moc_segment_flux                          segment_flux_type;

  //-------------------------------------------------------------------------//
  // CONSTRUCTOR & DESTRUCTOR
  //-------------------------------------------------------------------------//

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
  Sweeper2DMOC(SP_input input,
               SP_mesh mesh,
               SP_material material,
               SP_quadrature quadrature,
               SP_state state,
               BoundaryBase<_2D>::SP_boundary boundary,
               SP_sweepsource sweepsource);

  /// Virtual destructor
  virtual ~Sweeper2DMOC(){}

  //-------------------------------------------------------------------------//
  // ABSTRACT INTERFACE -- ALL SWEEPERS MUST IMPLEMENT THESE
  //-------------------------------------------------------------------------//

  /// Sweep.
  void sweep(moments_type &phi);

  /// Raw segment flux records from the most recent sweep.
  const segment_flux_type& segment_flux() const
  {
    return d_segment_flux;
  }

private:

  //-------------------------------------------------------------------------//
  // DATA
  //-------------------------------------------------------------------------//

  // MOC boundary
  SP_moc_boundary d_boundary;

  /// Raw per-segment diagnostic records for edit-style postprocessing.
  segment_flux_type d_segment_flux;

};

} // end namespace detran

#endif /* detran_SWEEPER2DMOC_HH_ */
