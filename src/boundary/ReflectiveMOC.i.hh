//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   ReflectiveMOC.i.hh
 *  @brief  ReflectiveMOC inline member definitions
 *  @author Jeremy Roberts
 *  @date   Jun 27, 2012
 */
//---------------------------------------------------------------------------//

#ifndef detran_REFLECTIVEMOC_I_HH_
#define detran_REFLECTIVEMOC_I_HH_

#include <iostream>

namespace detran
{

template <class D>
void ReflectiveMOC<D>::update(const size_t g)
{
  // List of (o, az, t) indices incident on my side
  const vec2_int &side_index = d_boundary.side_indices(d_side);

  int nt = side_index.size();

  for (int i = 0; i < nt; i++)
  {

    // Incident indices
    size_t o = side_index[i][0];
    size_t a = side_index[i][1];
    size_t t = side_index[i][2];

    //for (int p = 0; p < d_quadrature->number_polar_octant(); p++)
    {
      const typename Boundary_T::vec_feed &feed_terms =
        d_boundary.feed_terms(o, a, t);
//      cout << "*** i = " << i
//           << " o = " << o
//           << " a = " << a
//           << " t = " << t << endl
//           << " feeds from "
//           << " oo = " << oo
//           << " aa = " << aa
//           << " tt = " << tt << endl;
//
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

}

template <class D>
void ReflectiveMOC<D>::update(const size_t g, const size_t o, const size_t a)
{
  const vec2_int &side_index = d_boundary.side_indices(d_side);

  int nt = side_index.size();

  for (int i = 0; i < nt; i++)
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

//---------------------------------------------------------------------------//
// EXPLICIT INSTANTIATIONS
//---------------------------------------------------------------------------//

template class ReflectiveMOC<_2D>;
template class ReflectiveMOC<_3D>;

} // end namespace detran

#endif // detran_REFLECTIVEMOC_I_HH_

//---------------------------------------------------------------------------//
//              end of file ReflectiveMOC.i.hh
//---------------------------------------------------------------------------//
