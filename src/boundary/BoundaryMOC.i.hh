//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   BoundaryMOC.i.hh
 *  @brief  BoundaryMOC inline member definitions.
 *  @author Jeremy Roberts
 *  @date   Jun 26, 2012
 */
//---------------------------------------------------------------------------//

#ifndef detran_BOUNDARYMOC_I_HH_
#define detran_BOUNDARYMOC_I_HH_

#include <algorithm>
#include <iostream>

namespace detran
{


//---------------------------------------------------------------------------//
// INHERITED INTERFACE
//---------------------------------------------------------------------------//

//---------------------------------------------------------------------------//
template <class D>
inline void BoundaryMOC<D>::set(const size_t g)
{
  for(int side = 0; side < 2*D::dimension; side++)
    d_bc[side]->set(g);
}

//---------------------------------------------------------------------------//
template <class D>
inline void BoundaryMOC<D>::update(const size_t g)
{
  for(int side = 0; side < 2*D::dimension; side++)
    d_bc[side]->update(g);
}

//---------------------------------------------------------------------------//
template <class D>
inline void BoundaryMOC<D>::update(const size_t g, const size_t o, const size_t a)
{
  for(int side = 0; side < 2*D::dimension; side++)
    d_bc[side]->update(g, o, a);
}

//---------------------------------------------------------------------------//
template <class D>
inline void BoundaryMOC<D>::clear(const size_t g)
{
  Require(g < d_boundary_flux.size());
  for (size_t angle = 0; angle < d_boundary_flux[g].size(); ++angle)
  {
    for (size_t inout = 0; inout < d_boundary_flux[g][angle].size(); ++inout)
    {
      std::fill(d_boundary_flux[g][angle][inout].begin(),
                d_boundary_flux[g][angle][inout].end(),
                0.0);
    }
  }
}

//---------------------------------------------------------------------------//
// BOUNDARY FLUX ACCESS
//---------------------------------------------------------------------------//

//---------------------------------------------------------------------------//
template <class D>
inline const double&
BoundaryMOC<D>::operator()(const size_t g, const size_t o, const size_t a,
                           const size_t inout, const size_t t) const
{
  Require(d_quadrature->valid_index(o, a));
  Require(g < d_number_groups);
  Require(inout < 2);
  size_t angle = d_quadrature->index(o, a);
  //std::cout << " t = " << t << " size = "
  //          << d_boundary_flux[g][angle][inout].size() << std::endl;
  Require(t < d_boundary_flux[g][angle][inout].size());
  return d_boundary_flux[g][angle][inout][t];
}

//---------------------------------------------------------------------------//
template <class D>
inline double&
BoundaryMOC<D>::operator()(const size_t g, const size_t o, const size_t a,
                           const size_t inout, const size_t t)
{
  // Cast away return type
  return const_cast<double&>
  (
    // Add const to *this's type and call const version
    static_cast<const BoundaryMOC<D>&>(*this)(g, o, a, inout, t)
  );
}

//---------------------------------------------------------------------------//
// INDEXING
//---------------------------------------------------------------------------//

//---------------------------------------------------------------------------//
template <class D>
inline void
BoundaryMOC<D>::feed_into(const size_t  o1, const size_t  a1, const size_t  t1,
                                size_t &o2,       size_t &a2,       size_t &t2)
{
  Require(o1 < d_feed_into.size());
  Require(a1 < d_feed_into[o1].size());
  Require(t1 < d_feed_into[o1][a1].size());
  o2 = d_feed_into[o1][a1][t1][0];
  a2 = d_feed_into[o1][a1][t1][1];
  t2 = d_feed_into[o1][a1][t1][2];
}

//---------------------------------------------------------------------------//
template <class D>
inline void
BoundaryMOC<D>::feed_from(const size_t  o1, const size_t  a1, const size_t  t1,
                                size_t &o2,       size_t &a2,       size_t &t2)
{
  Require(o1 < d_feed_from.size());
  Require(a1 < d_feed_from[o1].size());
  Require(t1 < d_feed_from[o1][a1].size());
  o2 = d_feed_from[o1][a1][t1][0];
  a2 = d_feed_from[o1][a1][t1][1];
  t2 = d_feed_from[o1][a1][t1][2];
}

//---------------------------------------------------------------------------//
template <class D>
inline const typename BoundaryMOC<D>::vec_feed&
BoundaryMOC<D>::feed_terms(const size_t o, const size_t a, const size_t t) const
{
  Require(o < d_feed_terms.size());
  Require(a < d_feed_terms[o].size());
  Require(t < d_feed_terms[o][a].size());
  return d_feed_terms[o][a][t];
}

} // end namespace detran

#endif // detran_BOUNDARYMOC_I_HH_

//---------------------------------------------------------------------------//
//              end of file BoundaryMOC.i.hh
//---------------------------------------------------------------------------//
