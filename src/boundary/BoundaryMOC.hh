//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   BoundaryMOC.hh
 *  @brief  BoundaryMOC class definition
 *  @author Jeremy Roberts
 *  @date   Jun 25, 2012
 */
//---------------------------------------------------------------------------//

#ifndef detran_BOUNDARYMOC_HH_
#define detran_BOUNDARYMOC_HH_

#include "boundary/BoundaryBase.hh"
#include "boundary/BoundaryConditionMOC.hh"
#include "geometry/Mesh.hh"
#include "geometry/TrackCollection.hh"
#include "angle/ProductQuadrature.hh"
#include <string>

namespace detran
{

/**
 *  @class BoundaryMOC
 *  @brief Boundary flux container for MOC problems.
 *
 *  The method of characteristics solves the transport equation
 *  by sweeping along fixed tracks crossing the domain.  Tracks
 *  begin and end at a global boundary.  This class stores the
 *  angular flux for each track.
 */

template <class D>
class BoundaryMOC : public BoundaryBase<D>
{

public:

  //-------------------------------------------------------------------------//
  // TYPEDEFS
  //-------------------------------------------------------------------------//

  typedef BoundaryBase<D>                       Base;
  typedef typename Base::SP_boundary            SP_base;
  typedef std::shared_ptr<BoundaryMOC<D> >     	SP_boundary;
  typedef typename Base::SP_input               SP_input;
  typedef detran_geometry::Mesh                 Mesh;
  typedef Mesh::SP_mesh                         SP_mesh;
  typedef detran_angle::ProductQuadrature       QuadratureMOC;
  typedef std::shared_ptr<QuadratureMOC>	SP_quadrature;
  typedef BoundaryConditionMOC<D>               BC_T;
  typedef typename BC_T::SP_bc                  SP_bc;
  typedef detran_utilities::size_t              size_t;
  typedef detran_utilities::vec_int             vec_int;
  typedef detran_utilities::vec2_int            vec2_int;
  typedef detran_utilities::vec3_int            vec3_int;
  typedef detran_utilities::vec2_dbl            vec2_dbl;
  typedef detran_utilities::vec3_dbl            vec3_dbl;
  typedef std::vector<vec3_dbl>                 bf_type;
  typedef detran_geometry::TrackCollection      TrackCollection;
  typedef TrackCollection::SP_trackcollection   SP_trackcollection;
  typedef D                                     D_T;

  /**
   *  @struct FeedTerm
   *  @brief One outgoing track contribution to an incident boundary value.
   *
   *  Exact cyclic, reflective, or rotational maps contain a single exact term
   *  with unit weight.  When two track grids do not line up exactly,
   *  BoundaryMOC stores the interpolating outgoing tracks here.  In 2-D that
   *  is a one-dimensional boundary interpolation; in 3-D it is a face
   *  interpolation.  Fixed and vacuum boundaries do not use feed terms: fixed
   *  data is copied into incident track slots by the boundary condition's
   *  set(g), and vacuum slots remain zero unless a client writes them directly.
   */
  struct FeedTerm
  {
    FeedTerm()
      : octant(0), angle(0), track(0), weight(0.0), exact(false)
    {
      /* ... */
    }
    FeedTerm(size_t o, size_t a, size_t t, double w, bool e = false)
      : octant(o), angle(a), track(t), weight(w), exact(e)
    {
      /* ... */
    }
    size_t octant;
    size_t angle;
    size_t track;
    double weight;
    bool exact;
  };

  typedef std::vector<FeedTerm> vec_feed;
  typedef std::vector<vec_feed> vec_feed_track;
  typedef std::vector<vec_feed_track> vec_feed_angle;
  typedef std::vector<vec_feed_angle> vec_feed_octant;

  using Base::IN;
  using Base::OUT;

  //-------------------------------------------------------------------------//
  // CONSTRUCTORS & DESTRUCTORS
  //-------------------------------------------------------------------------//

  /**
   *  @brief Constructor.
   *  @param    input       User input database.
   *  @param    mesh        Cartesian mesh.
   *  @param    quadrature  Angular quadrature.
   */
  BoundaryMOC(SP_input        input,
              SP_mesh         mesh,
              SP_quadrature   quadrature);

  /**
   *  @brief Constructor with an explicit track product.
   *
   *  The track collection defines the number of boundary unknowns and the
   *  geometric pairing/interpolation map used by reflective, periodic, and
   *  rotational boundary conditions.
   */
  BoundaryMOC(SP_input          input,
              SP_mesh           mesh,
              SP_quadrature     quadrature,
              SP_trackcollection tracks);
  //-------------------------------------------------------------------------//
  // ABSTRACT INTERFACE -- ALL BOUNDARY TYPES MUST IMPLEMENT THESE
  //-------------------------------------------------------------------------//

  /// Set the boundaries for a within-group solve.
  void set(const size_t g);

  /// Update the boundaries for each sweep.
  void update(const size_t g);

  /// brief Update the boundaries for a single angle.
  void update(const size_t g, const size_t o, const size_t a);

  /// Clear the boundary container for a group.
  void clear(const size_t g);

  /// Set the entire group boundary flux for reflecting sides.
  void psi(const size_t g, double *v, const int inout, const int gs,
           bool onlyref = true);

  //-------------------------------------------------------------------------//
  // BOUNDARY FLUX ACCESS
  //-------------------------------------------------------------------------//

  /**
   *  @brief Const access to a boundary flux using cardinal indices.
   *
   *  This (and the mutable version) interface is for use
   *  in sweeping, where octants and angles are cycled.
   *
   *  @param    g     Energy group.
   *  @param    o     Octant index.
   *  @param    a     Angle index (within octant).
   *  @param    t     Track index for angle.
   *  @return         Constant reference to boundary flux.
   */
  const double&
  operator()(const size_t g, const size_t o, const size_t a,
             const size_t inout, const size_t t) const;

  /// Mutable access to boundary flux using cardinal indices.
  double&
  operator()(const size_t g, const size_t o, const size_t a,
             const size_t inout, const size_t t);

  /// Attach/rebuild the track product used for boundary indexing.
  void set_tracks(SP_trackcollection tracks);

  /// Return the attached track product.
  SP_trackcollection tracks() const {return d_tracks;}

  /**
   *  @brief Assign the octant, angle, and track fed by an octant,
   *         angle, and track
   *
   *  To make the boundary condition as independent as
   *  possible, BoundaryMOC knows what to do with the
   *  cardinal angle within an octant (i.e. with polar implicit)
   *
   *  @param o1   Incident octant
   *  @param a1   Incident angle within octant
   *  @param t1   Incident track
   *  @param o2   Outgoing octant
   *  @param a2   Outgoing angle within octant
   *  @param t2   Outgoing track
   */
  void feed_into(const size_t o1, const size_t a1, const size_t t1,
                 size_t &o2, size_t &a2, size_t &t2);

  /**
   *  @brief Assign the octant, angle, and track feeding an octant,
   *         angle, and track
   *  @param o1   Outgoing octant
   *  @param a1   Outgoing angle within octant
   *  @param t1   Outgoing track
   *  @param o2   Incident octant
   *  @param a2   Incident angle within octant
   *  @param t2   Incident track
   */
  void feed_from(const size_t o1, const size_t a1, const size_t t1,
                 size_t &o2, size_t &a2, size_t &t2);

  /// Return the outgoing tracks and interpolation weights feeding a track.
  const vec_feed&
  feed_terms(const size_t o, const size_t a, const size_t t) const;

  /// Return vector of octant, azimuth, track triplets for a side.
  const vec2_int& side_indices(const size_t side) const
  {
    return d_side_index[side];
  }

  /// Clear any fixed boundary condition data.
  void clear_bc()
  {
    for (size_t side = 0; side < d_bc.size(); ++side)
      d_bc[side]->clear();
  }

  /// Set a boundary condition object.
  void set_bc(const size_t side, SP_bc b)
  {
    Require(side < D::dimension*2);
    Require(b);
    d_bc[side] = b;
  }

  /// Return a boundary condition object.
  SP_bc bc(const size_t side)
  {
    Require(side < D::dimension*2);
    return d_bc[side];
  }

private:

  //-------------------------------------------------------------------------//
  // DATA
  //-------------------------------------------------------------------------//

  // Expose base class members.
  using Base::d_input;
  using Base::d_mesh;
  using Base::d_number_groups;
  using Base::d_has_reflective;
  using Base::d_is_reflective;
  using Base::d_has_vacuum;
  using Base::d_boundary_flux_size;

  /// MOC Quadrature
  SP_quadrature d_quadrature;
  /// Boundary-indexed track product.
  SP_trackcollection d_tracks;
  /// Boundary flux [energy, angle, inout, track]
  bf_type d_boundary_flux;
  /// Vector of boundary conditions.
  std::vector<SP_bc> d_bc;
  /// d_feed_into[o0][a0][t0][o1 a1 t1] says track a0, t0 feeds into track a1, t1
  std::vector<vec3_int> d_feed_into;
  /// d_feed_from[a0][t0][a1 t1] says track a0, t0 feeds from track a1, t1
  std::vector<vec3_int> d_feed_from;
  /// d_side_index[side][o a t]
  vec3_int d_side_index;
  /// Interpolation feed terms [octant][angle][track][term].
  vec_feed_octant d_feed_terms;
  /// Boundary condition type for each side.
  std::vector<std::string> d_bc_type;

  //-------------------------------------------------------------------------//
  // IMPLEMENTATION
  //-------------------------------------------------------------------------//

  /// Size the boundaries, etc.
  void initialize();

  /**
   *  @brief Setup boundary interpolation stencils.
   *
   *  For every incident track on a cyclic side, the track entrance point and
   *  direction are mapped through the side's boundary transform.  The mapped
   *  target selects a source direction and the outgoing tracks exiting the
   *  target side in that direction.  Exact endpoint matches become one
   *  unit-weight FeedTerm.  Otherwise, 2-D faces use linear interpolation along
   *  the boundary coordinate; 3-D faces try line interpolation, then
   *  barycentric interpolation on the boundary face, then nearest-track
   *  fallback.  The resulting weights are consumed by ReflectiveMOC and
   *  PeriodicMOC as sum(weight * outgoing source flux).
   */
  void setup_indices();

  /// Setup indices for an incident side.
  void setup_side_indices();

};

} // end namespace detran

//---------------------------------------------------------------------------//
// INLINE FUNCTIONS
//---------------------------------------------------------------------------//

#include "BoundaryMOC.i.hh"

#endif // detran_BOUNDARYMOC_HH_

//---------------------------------------------------------------------------//
//              end of file BoundaryMOC.hh
//---------------------------------------------------------------------------//
