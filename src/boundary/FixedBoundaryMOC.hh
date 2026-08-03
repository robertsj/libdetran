//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   FixedBoundaryMOC.hh
 *  @brief  FixedBoundaryMOC class definition.
 */
//---------------------------------------------------------------------------//

#ifndef detran_FIXEDBOUNDARYMOC_HH_
#define detran_FIXEDBOUNDARYMOC_HH_

#include "BoundaryConditionMOC.hh"
#include <algorithm>

namespace detran
{

/**
 *  @class FixedBoundaryMOC
 *  @brief Fixed incident boundary condition for MOC track products.
 *
 *  Fixed MOC data is indexed by the actual MOC track key, not by a mesh-face
 *  cell.  Users fill values as (group, octant, angle-within-octant, track).
 *  During BoundaryMOC::set(g), values for tracks incident on this side are
 *  copied into the incident boundary flux container.
 */
template <class D>
class FixedBoundaryMOC : public BoundaryConditionMOC<D>
{

public:

  typedef BoundaryConditionMOC<D>             Base;
  typedef typename Base::SP_bc                SP_bc;
  typedef typename Base::Boundary_T           Boundary_T;
  typedef typename Base::SP_input             SP_input;
  typedef typename Base::SP_mesh              SP_mesh;
  typedef typename Base::SP_quadrature        SP_quadrature;
  typedef typename Base::size_t               size_t;
  typedef typename Boundary_T::vec2_int       vec2_int;
  typedef typename Boundary_T::vec3_dbl       vec3_dbl;

  FixedBoundaryMOC(Boundary_T& boundary,
                   const size_t side,
                   SP_input input,
                   SP_mesh mesh,
                   SP_quadrature quadrature)
    : Base(boundary, side, input, mesh, quadrature)
    , d_number_groups(input->template get<int>("number_groups"))
    , d_psi()
  {
    /* ... */
  }

  /// Copy fixed incident values into BoundaryMOC for the current group.
  void set(const size_t g);

  /// Fixed boundaries do not couple outgoing flux back to incident flux.
  void update(const size_t g) {}

  /// Fixed boundaries do not couple outgoing flux back to incident flux.
  void update(const size_t g, const size_t o, const size_t a) {}

  /// Const access to a fixed incident track value.
  const double&
  operator()(const size_t g,
             const size_t o,
             const size_t a,
             const size_t t) const;

  /// Mutable access to a fixed incident track value.
  double&
  operator()(const size_t g,
             const size_t o,
             const size_t a,
             const size_t t);

  /// Clear all prescribed incident values.
  void clear();

private:

  using Base::d_boundary;
  using Base::d_side;
  using Base::d_input;
  using Base::d_mesh;
  using Base::d_quadrature;

  size_t d_number_groups;
  mutable vec3_dbl d_psi;

  /// Lazily size storage after a track product has been attached.
  void ensure_storage() const;

  /// Return true if the track is incident on this fixed side.
  bool owns_track(const size_t o, const size_t a, const size_t t) const;

};

//---------------------------------------------------------------------------//
template <class D>
void FixedBoundaryMOC<D>::set(const size_t g)
{
  Require(g < d_number_groups);
  ensure_storage();

  const vec2_int &side_index = d_boundary.side_indices(d_side);
  for (int i = 0; i < side_index.size(); ++i)
  {
    const size_t o = side_index[i][0];
    const size_t a = side_index[i][1];
    const size_t t = side_index[i][2];
    const size_t angle = d_quadrature->index(o, a);
    d_boundary(g, o, a, Boundary_T::IN, t) = d_psi[g][angle][t];
  }
}

//---------------------------------------------------------------------------//
template <class D>
const double&
FixedBoundaryMOC<D>::operator()(const size_t g,
                                const size_t o,
                                const size_t a,
                                const size_t t) const
{
  Require(g < d_number_groups);
  Require(d_quadrature->valid_index(o, a));
  Require(owns_track(o, a, t));
  ensure_storage();
  const size_t angle = d_quadrature->index(o, a);
  Require(t < d_psi[g][angle].size());
  return d_psi[g][angle][t];
}

//---------------------------------------------------------------------------//
template <class D>
double&
FixedBoundaryMOC<D>::operator()(const size_t g,
                                const size_t o,
                                const size_t a,
                                const size_t t)
{
  return const_cast<double&>
  (
    static_cast<const FixedBoundaryMOC<D>&>(*this)(g, o, a, t)
  );
}

//---------------------------------------------------------------------------//
template <class D>
void FixedBoundaryMOC<D>::clear()
{
  ensure_storage();
  for (size_t g = 0; g < d_psi.size(); ++g)
    for (size_t angle = 0; angle < d_psi[g].size(); ++angle)
      std::fill(d_psi[g][angle].begin(), d_psi[g][angle].end(), 0.0);
}

//---------------------------------------------------------------------------//
template <class D>
void FixedBoundaryMOC<D>::ensure_storage() const
{
  auto tracks = d_boundary.tracks();
  if (!tracks)
  {
    if (d_psi.size() != d_number_groups)
    {
      d_psi.assign(d_number_groups,
                   typename vec3_dbl::value_type(d_quadrature->number_angles()));
    }
    return;
  }

  bool ready = d_psi.size() == d_number_groups;
  if (ready)
  {
    for (const auto &angle_tracks: tracks->tracks())
    {
      const size_t o = angle_tracks.first.first;
      const size_t a = angle_tracks.first.second;
      const size_t angle = d_quadrature->index(o, a);
      const size_t n = angle_tracks.second.size();
      for (size_t g = 0; g < d_number_groups; ++g)
      {
        if (angle >= d_psi[g].size() || d_psi[g][angle].size() != n)
        {
          ready = false;
          break;
        }
      }
      if (!ready)
        break;
    }
  }
  if (ready)
    return;

  d_psi.assign(d_number_groups,
               typename vec3_dbl::value_type(d_quadrature->number_angles()));
  for (const auto &angle_tracks: tracks->tracks())
  {
    const size_t o = angle_tracks.first.first;
    const size_t a = angle_tracks.first.second;
    Insist(d_quadrature->valid_index(o, a),
           "Track direction key is not valid for the MOC quadrature.");
    const size_t angle = d_quadrature->index(o, a);
    const size_t n = angle_tracks.second.size();
    for (size_t g = 0; g < d_number_groups; ++g)
      d_psi[g][angle].assign(n, 0.0);
  }
}

//---------------------------------------------------------------------------//
template <class D>
bool FixedBoundaryMOC<D>::owns_track(const size_t o,
                                     const size_t a,
                                     const size_t t) const
{
  const vec2_int &side_index = d_boundary.side_indices(d_side);
  for (int i = 0; i < side_index.size(); ++i)
  {
    if (side_index[i][0] == o &&
        side_index[i][1] == a &&
        side_index[i][2] == t)
      return true;
  }
  return false;
}

} // namespace detran

#endif // detran_FIXEDBOUNDARYMOC_HH_

//---------------------------------------------------------------------------//
//              end of file FixedBoundaryMOC.hh
//---------------------------------------------------------------------------//
