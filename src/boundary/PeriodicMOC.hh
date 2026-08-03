//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   PeriodicMOC.hh
 *  @brief  PeriodicMOC class definition.
 */
//---------------------------------------------------------------------------//

#ifndef detran_PERIODICMOC_HH_
#define detran_PERIODICMOC_HH_

#include "BoundaryConditionMOC.hh"

namespace detran
{

/**
 *  @class PeriodicMOC
 *  @brief Cyclic boundary condition for MOC track products.
 *
 *  BoundaryMOC owns the geometric mapping and interpolation weights.  The
 *  condition simply copies the interpolated outgoing flux into each incident
 *  track on its side.  Periodic and rotational maps both use this update.
 */
template <class D>
class PeriodicMOC : public BoundaryConditionMOC<D>
{

public:

  typedef BoundaryConditionMOC<D>             Base;
  typedef typename Base::SP_bc                SP_bc;
  typedef typename Base::Boundary_T           Boundary_T;
  typedef typename Base::SP_input             SP_input;
  typedef typename Base::SP_mesh              SP_mesh;
  typedef typename Base::SP_quadrature        SP_quadrature;
  typedef detran_utilities::vec2_int          vec2_int;
  typedef typename Base::size_t               size_t;

  PeriodicMOC(Boundary_T& boundary,
              const size_t side,
              SP_input input,
              SP_mesh mesh,
              SP_quadrature quadrature)
    : Base(boundary, side, input, mesh, quadrature)
  {
    /* ... */
  }

  /// Periodic boundaries are updated from outgoing track fluxes.
  void set(const size_t g) {}

  /// Update all incident tracks on this side.
  void update(const size_t g);

  /// Update this side for a single octant/angle.
  void update(const size_t g, const size_t o, const size_t a);

private:

  using Base::d_boundary;
  using Base::d_side;
  using Base::d_input;
  using Base::d_mesh;
  using Base::d_quadrature;

};

template <class D>
void PeriodicMOC<D>::update(const size_t g)
{
  const vec2_int &side_index = d_boundary.side_indices(d_side);
  for (int i = 0; i < side_index.size(); i++)
  {
    const size_t o = side_index[i][0];
    const size_t a = side_index[i][1];
    const size_t t = side_index[i][2];
    const typename Boundary_T::vec_feed &feed_terms =
      d_boundary.feed_terms(o, a, t);

    double psi = 0.0;
    for (const auto &term: feed_terms)
    {
      psi += term.weight *
        d_boundary(g,
                   term.octant,
                   term.angle,
                   BoundaryMOC<D>::OUT,
                   term.track);
    }
    d_boundary(g, o, a, BoundaryMOC<D>::IN, t) = psi;
  }
}

template <class D>
void PeriodicMOC<D>::update(const size_t g, const size_t o, const size_t a)
{
  const vec2_int &side_index = d_boundary.side_indices(d_side);
  for (int i = 0; i < side_index.size(); i++)
  {
    if (side_index[i][0] != o || side_index[i][1] != a)
      continue;

    const size_t t = side_index[i][2];
    const typename Boundary_T::vec_feed &feed_terms =
      d_boundary.feed_terms(o, a, t);

    double psi = 0.0;
    for (const auto &term: feed_terms)
    {
      psi += term.weight *
        d_boundary(g,
                   term.octant,
                   term.angle,
                   BoundaryMOC<D>::OUT,
                   term.track);
    }
    d_boundary(g, o, a, BoundaryMOC<D>::IN, t) = psi;
  }
}

} // namespace detran

#endif // detran_PERIODICMOC_HH_

//---------------------------------------------------------------------------//
//              end of file PeriodicMOC.hh
//---------------------------------------------------------------------------//
