//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  TrackDB.cc
 *  @brief TrackDB member definitions
 *  @note  Copyright (C) 2012-2013 Jeremy Roberts
 */
//----------------------------------------------------------------------------//

#include "TrackDB.hh"
#include "angle/ProductQuadrature.hh"
#include "utilities/TinyVector.hh"
#include <algorithm>

namespace detran_geometry
{

//----------------------------------------------------------------------------//
TrackDB::TrackDB(SP_quadrature q, const map_track& tracks)
  : Base(tracks)
  , d_quadrature(q)
{
  Require(d_quadrature);
  set_quadrature_weights();
}

//----------------------------------------------------------------------------//
TrackDB::TrackDB(SP_quadrature q, const TrackCollection& tracks)
  : Base(tracks)
  , d_quadrature(q)
{
  Require(d_quadrature);
  set_quadrature_weights();
}

//----------------------------------------------------------------------------//
void TrackDB::set_quadrature_weights()
{
  for (auto &angle_tracks: tracks())
  {
    int o = angle_tracks.first.first;
    int a = angle_tracks.first.second;
    set_weight(o, a, d_quadrature->weight(a));
  }
}

//----------------------------------------------------------------------------//
struct TrackEntranceCompare
{
  typedef detran_utilities::TinyVector<int, 3> TV;
  TrackEntranceCompare(const int quadrant)
  {
    const int X=1, Y=2, Z=3;
    if      (quadrant == 0)
      d_order = TV( X,-Y, Z);
    else if (quadrant == 1)
      d_order = TV( X, Y, Z);
    else if (quadrant == 2)
      d_order = TV( Y,-X, Z);
    else if (quadrant == 3)
      d_order = TV(-X,-Y, Z);
    d_sign = TV(d_order[0] > 0, d_order[1] > 0, d_order[2] > 0);
  }
  bool operator()(Track::SP_track a, Track::SP_track b)
  {
    //COUT("lala")
    Point Pa = a->enter();
    Point Pb = b->enter();
    for (int d = 0; d < 3; ++d)
    {

      int  i = std::abs(d_order[d])-1;
      //COUT("tv  d = " << d << " i=" << i)
      bool L = Pa[i] < Pb[i];
      bool G = Pa[i] > Pb[i];
      if      (d_sign[d] ? L : G)
      {
        return true;
      }
      else if (d_sign[d] ? G : L)
      {
         return false;
      }
    }
    return false;
  }
  TV d_order;
  TV d_sign;
};

//----------------------------------------------------------------------------//
void TrackDB::sort()
{
  // \todo Ensure this sort is needed or delete.
//  size_t nq = (d_dimension == 2) ? 2 : 4;
//  size_t na = d_quadrature->number_azimuths_octant();
//  for (size_t q = 0; q < nq; ++q)
//  {
//    for (size_t a = 0; a < na; ++a)
//    {
//      for (size_t p = 0; p < d_quadrature->number_polar_octant(); ++p)
//      {
//        std::sort(d_tracks[a+na*q][p].begin(),
//                  d_tracks[a+na*q][p].end(),
//                  TrackEntranceCompare(q));
//      }
//    }
//  }
}

} // end namespace detran_geometry

//---------------------------------------------------------------------------//
//              end of file TrackDB.cc
//---------------------------------------------------------------------------//
