//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  TrackCollection.cc
 *  @brief TrackCollection member definitions
 */
//----------------------------------------------------------------------------//

#include "TrackCollection.hh"
#include <algorithm>
#include <iostream>

namespace detran_geometry
{

//----------------------------------------------------------------------------//
TrackCollection::TrackCollection()
{
  /* ... */
}

//----------------------------------------------------------------------------//
TrackCollection::TrackCollection(const map_track& tracks)
  : d_tracks(tracks)
{
  /* ... */
}

//----------------------------------------------------------------------------//
TrackCollection::vec_track
TrackCollection::tracks(const int o, const int a) const
{
  key_type key(o, a);
  if (d_tracks.count(key))
    return d_tracks.at(key);
  return vec_track(0);
}

//----------------------------------------------------------------------------//
TrackCollection::size_t TrackCollection::number_tracks() const
{
  size_t count = 0;
  for (const auto &angle_tracks: d_tracks)
    count += angle_tracks.second.size();
  return count;
}

//----------------------------------------------------------------------------//
TrackCollection::size_t
TrackCollection::number_tracks(const int o, const int a) const
{
  return tracks(o, a).size();
}

//----------------------------------------------------------------------------//
TrackCollection::SP_track
TrackCollection::track(const int o, const int a, const int t) const
{
  Require(t >= 0);
  vec_track selected = tracks(o, a);
  Require(t < selected.size());
  return selected[t];
}

//----------------------------------------------------------------------------//
TrackCollection::size_t TrackCollection::number_segments() const
{
  size_t count = 0;
  for (const auto &angle_tracks: d_tracks)
    for (const auto &track: angle_tracks.second)
      count += track->number_segments();
  return count;
}

//----------------------------------------------------------------------------//
void TrackCollection::set_weight(const int o, const int a, const double weight)
{
  Require(weight >= 0.0);
  d_weights[key_type(o, a)] = weight;
}

//----------------------------------------------------------------------------//
bool TrackCollection::has_weight(const int o, const int a) const
{
  return d_weights.count(key_type(o, a)) > 0;
}

//----------------------------------------------------------------------------//
double TrackCollection::weight(const int o, const int a) const
{
  key_type key(o, a);
  if (d_weights.count(key))
    return d_weights.at(key);
  return 1.0;
}

//----------------------------------------------------------------------------//
std::vector<double> TrackCollection::volume() const
{
  std::map<int, double> volume_appx;
  double total_weight = 0.0;
  for (auto &angle_tracks: d_tracks)
  {
    int o = angle_tracks.first.first;
    int a = angle_tracks.first.second;
    double angle_weight = weight(o, a);
    total_weight += angle_weight;
    for (auto track: angle_tracks.second)
    {
      for (auto segment: track->segments())
      {
        int region = segment.region();
        double dV = segment.length() * track->spatial_weight() * angle_weight;
        if (volume_appx.count(region) == 0)
          volume_appx[region] = 0.0;
        volume_appx[region] += dV;
      }
    }
  }

  int max_region = -1;
  for (auto &v: volume_appx)
    max_region = std::max(max_region, v.first);

  std::vector<double> volume_appx_v(max_region + 1, 0.0);
  for (auto &v: volume_appx)
  {
    auto r = v.first;
    Assertv(r < volume_appx_v.size(), "missing region?");
    if (total_weight > 0.0)
      volume_appx_v[r] = v.second / total_weight;
  }
  return volume_appx_v;
}

//----------------------------------------------------------------------------//
void TrackCollection::normalize(const std::vector<double> &ref_volume)
{
  std::vector<double> appx_volume = volume();
  Assert(ref_volume.size() == appx_volume.size());

  for (auto &angle_tracks: d_tracks)
  {
    for (auto track: angle_tracks.second)
    {
      if (track->reversed())
        continue;
      for (auto& segment: track->segments())
      {
        int r = segment.region();
        Insist(appx_volume[r] > 0.0,
               "Cannot normalize tracks for a region with no approximate volume.");
        segment.scale(ref_volume[r] / appx_volume[r]);
      }
    }
  }
}

//----------------------------------------------------------------------------//
void TrackCollection::display() const
{
  using std::cout;
  using std::endl;
  cout << endl;
  cout << "--------------------" << endl;
  cout << "TrackCollection data" << endl;
  cout << "--------------------" << endl;
  cout << endl << endl;
  for (auto &angle_tracks : d_tracks)
  {
    int o = angle_tracks.first.first;
    int a = angle_tracks.first.second;
    cout << "  octant =  " << o << "  angle = " << a << endl;
    for (auto track : angle_tracks.second)
    {
      cout << *track << endl;
    }
  }
}

} // end namespace detran_geometry

//---------------------------------------------------------------------------//
//              end of file TrackCollection.cc
//---------------------------------------------------------------------------//
