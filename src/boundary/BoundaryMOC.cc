//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   BoundaryMOC.cc
 *  @brief  BoundaryMOC member definitions.
 *  @author Jeremy Roberts
 *  @date   Jun 26, 2012
 */
//---------------------------------------------------------------------------//

#include "BoundaryMOC.hh"
#include "VacuumMOC.hh"
#include "ReflectiveMOC.hh"
#include "PeriodicMOC.hh"
#include "FixedBoundaryMOC.hh"
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace detran
{

namespace
{

typedef detran_geometry::Point Point;
typedef detran_geometry::Mesh Mesh;

const double BOUNDARY_TOL = 1.0e-10;

struct Direction
{
  Direction() : mu(0.0), eta(0.0), xi(0.0) {}
  Direction(const double mu_, const double eta_, const double xi_)
    : mu(mu_), eta(eta_), xi(xi_) {}
  double mu;
  double eta;
  double xi;
};

struct BoundaryPoint
{
  BoundaryPoint() : side(-1), point(), u(0.0), v(0.0) {}
  BoundaryPoint(const int side_, const Point &point_)
    : side(side_), point(point_), u(0.0), v(0.0)
  {
    if (side == Mesh::WEST || side == Mesh::EAST)
    {
      u = point.y();
      v = point.z();
    }
    else if (side == Mesh::SOUTH || side == Mesh::NORTH)
    {
      u = point.x();
      v = point.z();
    }
    else
    {
      u = point.x();
      v = point.y();
    }
  }
  int side;
  Point point;
  double u;
  double v;
};

struct BoundaryTarget
{
  BoundaryTarget()
    : active(false), side(-1), point(), direction()
  {
    /* ... */
  }
  bool active;
  int side;
  Point point;
  Direction direction;
};

struct Candidate
{
  Candidate() : track(0), u(0.0), v(0.0) {}
  Candidate(const size_t track_, const BoundaryPoint &point_)
    : track(track_), u(point_.u), v(point_.v) {}
  size_t track;
  double u;
  double v;
};

struct InterpolationTerm
{
  InterpolationTerm() : track(0), weight(0.0), exact(false) {}
  InterpolationTerm(const size_t track_, const double weight_,
                    const bool exact_)
    : track(track_), weight(weight_), exact(exact_) {}
  size_t track;
  double weight;
  bool exact;
};

bool is_reflective_type(const std::string &type)
{
  return type == "reflect" || type == "reflective";
}

bool is_periodic_type(const std::string &type)
{
  return type == "periodic";
}

bool is_fixed_type(const std::string &type)
{
  return type == "fixed";
}

bool is_rotational_type(const std::string &type)
{
  return type == "rotational" || type == "rotation" ||
         type == "rotational_periodic";
}

bool is_cyclic_type(const std::string &type)
{
  return is_reflective_type(type) || is_periodic_type(type) ||
         is_rotational_type(type);
}

int side_axis(const int side)
{
  if (side == Mesh::WEST || side == Mesh::EAST) return 0;
  if (side == Mesh::SOUTH || side == Mesh::NORTH) return 1;
  if (side == Mesh::BOTTOM || side == Mesh::TOP) return 2;
  return -1;
}

bool high_side(const int side)
{
  return side == Mesh::EAST || side == Mesh::NORTH || side == Mesh::TOP;
}

double coordinate(const Point &p, const int axis)
{
  if (axis == 0) return p.x();
  if (axis == 1) return p.y();
  return p.z();
}

double extent(const detran_geometry::Mesh &mesh, const int axis)
{
  if (axis == 0) return mesh.total_width_x();
  if (axis == 1) return mesh.total_width_y();
  return mesh.total_width_z();
}

Point set_coordinate(const Point &p, const int axis, const double value)
{
  double x = p.x();
  double y = p.y();
  double z = p.z();
  if (axis == 0) x = value;
  else if (axis == 1) y = value;
  else z = value;
  return Point(x, y, z);
}

double normal_dot(const int side, const Direction &direction)
{
  if (side == Mesh::WEST)   return -direction.mu;
  if (side == Mesh::EAST)   return  direction.mu;
  if (side == Mesh::SOUTH)  return -direction.eta;
  if (side == Mesh::NORTH)  return  direction.eta;
  if (side == Mesh::BOTTOM) return -direction.xi;
  if (side == Mesh::TOP)    return  direction.xi;
  return 0.0;
}

bool point_on_side(const Point &p, const int side,
                   const detran_geometry::Mesh &mesh)
{
  const int axis = side_axis(side);
  if (axis < 0)
    return false;
  const double value = high_side(side) ? extent(mesh, axis) : 0.0;
  return std::fabs(coordinate(p, axis) - value) <= BOUNDARY_TOL;
}

int endpoint_side(const Point &p, const Direction &direction,
                  const bool entering, const detran_geometry::Mesh &mesh,
                  const int dimension)
{
  for (int side = 0; side < 2 * dimension; ++side)
  {
    if (!point_on_side(p, side, mesh))
      continue;
    const double ndot = normal_dot(side, direction);
    if ((entering && ndot < BOUNDARY_TOL) ||
        (!entering && ndot > -BOUNDARY_TOL))
      return side;
  }
  for (int side = 0; side < 2 * dimension; ++side)
  {
    if (point_on_side(p, side, mesh))
      return side;
  }
  return -1;
}

int opposite_side(const int side)
{
  if (side == Mesh::WEST)   return Mesh::EAST;
  if (side == Mesh::EAST)   return Mesh::WEST;
  if (side == Mesh::SOUTH)  return Mesh::NORTH;
  if (side == Mesh::NORTH)  return Mesh::SOUTH;
  if (side == Mesh::BOTTOM) return Mesh::TOP;
  if (side == Mesh::TOP)    return Mesh::BOTTOM;
  return -1;
}

Point rotate_about_z(const Point &point, const double angle,
                     const double center_x, const double center_y)
{
  const double c = std::cos(angle);
  const double s = std::sin(angle);
  const double x = point.x() - center_x;
  const double y = point.y() - center_y;
  return Point(center_x + c * x - s * y,
               center_y + s * x + c * y,
               point.z());
}

Direction rotate_about_z(const Direction &direction, const double angle)
{
  const double c = std::cos(angle);
  const double s = std::sin(angle);
  return Direction(c * direction.mu - s * direction.eta,
                   s * direction.mu + c * direction.eta,
                   direction.xi);
}

BoundaryTarget map_boundary_target(const Point &incident_point,
                                   const Direction &incident_direction,
                                   const int incident_side,
                                   const std::string &type,
                                   const detran_geometry::Mesh &mesh,
                                   const int dimension,
                                   const double rotation_angle,
                                   const double rotation_center_x,
                                   const double rotation_center_y)
{
  BoundaryTarget target;
  target.active = true;
  target.side = incident_side;
  target.point = incident_point;
  target.direction = incident_direction;

  if (is_reflective_type(type))
  {
    if (incident_side == Mesh::WEST || incident_side == Mesh::EAST)
      target.direction.mu = -target.direction.mu;
    else if (incident_side == Mesh::SOUTH || incident_side == Mesh::NORTH)
      target.direction.eta = -target.direction.eta;
    else
      target.direction.xi = -target.direction.xi;
  }
  else if (is_periodic_type(type))
  {
    target.side = opposite_side(incident_side);
    const int axis = side_axis(incident_side);
    target.point =
      set_coordinate(target.point, axis, high_side(target.side) ?
                     extent(mesh, axis) : 0.0);
  }
  else if (is_rotational_type(type))
  {
    const double inverse_angle = -rotation_angle;
    target.point = rotate_about_z(incident_point,
                                  inverse_angle,
                                  rotation_center_x,
                                  rotation_center_y);
    target.direction = rotate_about_z(incident_direction, inverse_angle);
    target.side = endpoint_side(target.point,
                                target.direction,
                                false,
                                mesh,
                                dimension);
    if (target.side < 0)
      target.active = false;
  }
  else
  {
    target.active = false;
  }

  return target;
}

std::pair<int, int>
source_direction_key(const detran_angle::ProductQuadrature &quadrature,
                     const Direction &target)
{
  for (int oo = 0; oo < quadrature.number_octants(); ++oo)
  {
    for (int aa = 0; aa < quadrature.number_angles_octant(); ++aa)
    {
      if (std::fabs(quadrature.mu(oo, aa) - target.mu) <= BOUNDARY_TOL &&
          std::fabs(quadrature.eta(oo, aa) - target.eta) <= BOUNDARY_TOL &&
          std::fabs(quadrature.xi(oo, aa) - target.xi) <= BOUNDARY_TOL)
        return std::make_pair(oo, aa);
    }
  }
  THROW("Unable to find transformed MOC direction key.");
}

bool candidate_compare(const Candidate &lhs, const Candidate &rhs)
{
  if (std::fabs(lhs.u - rhs.u) > BOUNDARY_TOL)
    return lhs.u < rhs.u;
  if (std::fabs(lhs.v - rhs.v) > BOUNDARY_TOL)
    return lhs.v < rhs.v;
  return lhs.track < rhs.track;
}

bool exact_match(const Candidate &candidate, const BoundaryPoint &target)
{
  return std::fabs(candidate.u - target.u) <= BOUNDARY_TOL &&
         std::fabs(candidate.v - target.v) <= BOUNDARY_TOL;
}

InterpolationTerm nearest_candidate(const BoundaryPoint &target,
                                    const std::vector<Candidate> &candidates)
{
  size_t nearest = 0;
  double nearest_distance = std::numeric_limits<double>::max();
  for (size_t i = 0; i < candidates.size(); ++i)
  {
    const double du = target.u - candidates[i].u;
    const double dv = target.v - candidates[i].v;
    const double distance2 = du * du + dv * dv;
    if (distance2 < nearest_distance)
    {
      nearest_distance = distance2;
      nearest = i;
    }
  }
  return InterpolationTerm(candidates[nearest].track, 1.0, false);
}

std::vector<InterpolationTerm>
linear_interpolation(const BoundaryPoint &target,
                     std::vector<Candidate> candidates)
{
  std::sort(candidates.begin(), candidates.end(), candidate_compare);
  std::vector<InterpolationTerm> terms;

  if (target.u <= candidates.front().u)
  {
    terms.push_back(InterpolationTerm(candidates.front().track, 1.0, false));
    return terms;
  }
  if (target.u >= candidates.back().u)
  {
    terms.push_back(InterpolationTerm(candidates.back().track, 1.0, false));
    return terms;
  }

  for (size_t i = 1; i < candidates.size(); ++i)
  {
    if (target.u < candidates[i].u)
    {
      const double u0 = candidates[i - 1].u;
      const double u1 = candidates[i].u;
      const double denom = u1 - u0;
      if (denom <= BOUNDARY_TOL)
        continue;
      const double w1 = (target.u - u0) / denom;
      const double w0 = 1.0 - w1;
      terms.push_back(InterpolationTerm(candidates[i - 1].track, w0, false));
      terms.push_back(InterpolationTerm(candidates[i].track, w1, false));
      return terms;
    }
  }

  terms.push_back(nearest_candidate(target, candidates));
  return terms;
}

bool add_line_interpolation(const BoundaryPoint &target,
                            const Candidate &a,
                            const Candidate &b,
                            std::vector<InterpolationTerm> &terms)
{
  const double du = b.u - a.u;
  const double dv = b.v - a.v;
  const double length2 = du * du + dv * dv;
  if (length2 <= BOUNDARY_TOL * BOUNDARY_TOL)
    return false;

  const double lambda =
    ((target.u - a.u) * du + (target.v - a.v) * dv) / length2;
  if (lambda < -BOUNDARY_TOL || lambda > 1.0 + BOUNDARY_TOL)
    return false;

  const double closest_u = a.u + lambda * du;
  const double closest_v = a.v + lambda * dv;
  const double miss_u = target.u - closest_u;
  const double miss_v = target.v - closest_v;
  if (miss_u * miss_u + miss_v * miss_v > BOUNDARY_TOL * BOUNDARY_TOL)
    return false;

  const double w1 = std::max(0.0, std::min(1.0, lambda));
  const double w0 = 1.0 - w1;
  terms.push_back(InterpolationTerm(a.track, w0, false));
  terms.push_back(InterpolationTerm(b.track, w1, false));
  return true;
}

bool add_barycentric_interpolation(const BoundaryPoint &target,
                                   const Candidate &a,
                                   const Candidate &b,
                                   const Candidate &c,
                                   std::vector<InterpolationTerm> &terms)
{
  const double denom = (b.v - c.v) * (a.u - c.u) +
                       (c.u - b.u) * (a.v - c.v);
  if (std::fabs(denom) <= BOUNDARY_TOL)
    return false;

  double w0 = ((b.v - c.v) * (target.u - c.u) +
               (c.u - b.u) * (target.v - c.v)) / denom;
  double w1 = ((c.v - a.v) * (target.u - c.u) +
               (a.u - c.u) * (target.v - c.v)) / denom;
  double w2 = 1.0 - w0 - w1;

  if (w0 < -BOUNDARY_TOL || w1 < -BOUNDARY_TOL || w2 < -BOUNDARY_TOL)
    return false;
  if (w0 > 1.0 + BOUNDARY_TOL ||
      w1 > 1.0 + BOUNDARY_TOL ||
      w2 > 1.0 + BOUNDARY_TOL)
    return false;

  w0 = std::max(0.0, w0);
  w1 = std::max(0.0, w1);
  w2 = std::max(0.0, w2);
  const double sum = w0 + w1 + w2;
  if (sum <= 0.0)
    return false;

  if (w0 > BOUNDARY_TOL)
    terms.push_back(InterpolationTerm(a.track, w0 / sum, false));
  if (w1 > BOUNDARY_TOL)
    terms.push_back(InterpolationTerm(b.track, w1 / sum, false));
  if (w2 > BOUNDARY_TOL)
    terms.push_back(InterpolationTerm(c.track, w2 / sum, false));
  return !terms.empty();
}

class BoundaryInterpolator
{
public:
  static std::vector<InterpolationTerm>
  interpolate(const BoundaryPoint &target,
              std::vector<Candidate> candidates,
              const int face_dimension)
  {
    std::vector<InterpolationTerm> terms;
    if (candidates.empty())
      return terms;

    std::sort(candidates.begin(), candidates.end(), candidate_compare);
    for (const auto &candidate: candidates)
    {
      if (exact_match(candidate, target))
      {
        terms.push_back(InterpolationTerm(candidate.track, 1.0, true));
        return terms;
      }
    }

    if (face_dimension == 1)
      return linear_interpolation(target, candidates);

    for (size_t i = 0; i < candidates.size(); ++i)
    {
      for (size_t j = i + 1; j < candidates.size(); ++j)
      {
        if (add_line_interpolation(target, candidates[i], candidates[j], terms))
          return terms;
      }
    }

    for (size_t i = 0; i < candidates.size(); ++i)
    {
      for (size_t j = i + 1; j < candidates.size(); ++j)
      {
        for (size_t k = j + 1; k < candidates.size(); ++k)
        {
          if (add_barycentric_interpolation(target,
                                            candidates[i],
                                            candidates[j],
                                            candidates[k],
                                            terms))
            return terms;
        }
      }
    }

    terms.push_back(nearest_candidate(target, candidates));
    return terms;
  }
};

} // namespace

//---------------------------------------------------------------------------//
template <class D>
BoundaryMOC<D>::BoundaryMOC(SP_input        input,
                            SP_mesh         mesh,
                            SP_quadrature   quadrature)
  : Base(input, mesh)
  , d_quadrature(quadrature)
  , d_tracks()
  , d_boundary_flux(d_number_groups,
                    vec3_dbl(quadrature->number_angles(),
                             vec2_dbl(2)))
  , d_bc(2*D::dimension)
  , d_feed_terms()
  , d_bc_type(2*D::dimension, "vacuum")
{
  Require(d_quadrature);
  Insist(D::dimension >= 2, "MOC boundary products require at least 2-D.");

  // Create boundary conditions.
  std::vector<std::string> names(6);
  names[Mesh::WEST]   = "bc_west";
  names[Mesh::EAST]   = "bc_east";
  names[Mesh::SOUTH]  = "bc_south";
  names[Mesh::NORTH]  = "bc_north";
  names[Mesh::BOTTOM] = "bc_bottom";
  names[Mesh::TOP]    = "bc_top";

  d_has_vacuum = false;
  d_has_reflective = false;

  // Assign boundary condition types.
  for(int side = 0; side < 2*D::dimension; side++)
  {
    std::string type = "vacuum";
    if (d_input->check(names[side]))
    {
      type = d_input->template get<std::string>(names[side]);
    }
    d_bc_type[side] = type;
    if (is_cyclic_type(type))
    {
      d_is_reflective[side] = true;
      d_has_reflective = true;
    }
    else
    {
      d_has_vacuum = true;
    }
  }

  // Allocate the flux container.
  initialize();

  // Setup indexing.
  setup_indices();
  setup_side_indices();

  // Create boundary condition objects.
  for(int side = 0; side < 2*D::dimension; side++)
  {
    std::string type = d_bc_type[side];
    if (type == "vacuum")
    {
      d_bc[side]  = std::make_shared<VacuumMOC<D> >((*this), side, d_input, d_mesh, d_quadrature);
    }
    else if (is_fixed_type(type))
    {
      d_bc[side]  = std::make_shared<FixedBoundaryMOC<D> >((*this), side, d_input, d_mesh, d_quadrature);
    }
    else if (is_reflective_type(type))
    {
      d_bc[side]  = std::make_shared<ReflectiveMOC<D> >((*this), side, d_input, d_mesh, d_quadrature);
    }
    else if (is_periodic_type(type) || is_rotational_type(type))
    {
      d_bc[side]  = std::make_shared<PeriodicMOC<D> >((*this), side, d_input, d_mesh, d_quadrature);
    }
    else
    {
      type.append(" is not a supported bc type.");
      THROW(type);
      break;
    }
  }

}

//---------------------------------------------------------------------------//
template <class D>
BoundaryMOC<D>::BoundaryMOC(SP_input          input,
                            SP_mesh           mesh,
                            SP_quadrature     quadrature,
                            SP_trackcollection tracks)
  : BoundaryMOC(input, mesh, quadrature)
{
  set_tracks(tracks);
}

//---------------------------------------------------------------------------//
// IMPLEMENTATION
//---------------------------------------------------------------------------//

//---------------------------------------------------------------------------//
template<class D>
void BoundaryMOC<D>::initialize()
{
  d_boundary_flux.assign(d_number_groups,
                         vec3_dbl(d_quadrature->number_angles(),
                                  vec2_dbl(2)));
  if (!d_tracks)
    return;

  for (const auto &angle_tracks: d_tracks->tracks())
  {
    const size_t o = angle_tracks.first.first;
    const size_t a = angle_tracks.first.second;
    Insist(d_quadrature->valid_index(o, a),
           "Track direction key is not valid for the MOC quadrature.");
    const size_t angle = d_quadrature->index(o, a);
    const size_t n = angle_tracks.second.size();
    for (size_t g = 0; g < d_number_groups; ++g)
    {
      d_boundary_flux[g][angle][IN].assign(n, 0.0);
      d_boundary_flux[g][angle][OUT].assign(n, 0.0);
    }
  }

}

//---------------------------------------------------------------------------//
template<class D>
void BoundaryMOC<D>::setup_indices()
{
  const size_t no = d_quadrature->number_octants();
  const size_t na = d_quadrature->number_angles_octant();
  d_feed_terms.assign(no, vec_feed_angle(na));
  d_feed_from.assign(no, vec3_int(na));
  d_feed_into.assign(no, vec3_int(na));

  if (!d_tracks)
    return;

  for (const auto &angle_tracks: d_tracks->tracks())
  {
    const size_t o = angle_tracks.first.first;
    const size_t a = angle_tracks.first.second;
    const size_t n = angle_tracks.second.size();
    d_feed_terms[o][a].resize(n);
    d_feed_from[o][a].assign(n, vec_int(3, 0));
    d_feed_into[o][a].assign(n, vec_int(3, 0));
  }

  double rotation_degrees = 90.0;
  if (d_input->check("moc_rotational_degrees"))
    rotation_degrees = d_input->template get<double>("moc_rotational_degrees");
  else if (d_input->check("moc_rotation_degrees"))
    rotation_degrees = d_input->template get<double>("moc_rotation_degrees");

  double rotation_center_x = 0.0;
  double rotation_center_y = 0.0;
  if (d_input->check("moc_rotational_center_x"))
    rotation_center_x = d_input->template get<double>("moc_rotational_center_x");
  if (d_input->check("moc_rotational_center_y"))
    rotation_center_y = d_input->template get<double>("moc_rotational_center_y");

  const double rotation_angle =
    rotation_degrees * std::acos(-1.0) / 180.0;
  const int face_dimension = D::dimension - 1;

  for (const auto &angle_tracks: d_tracks->tracks())
  {
    const size_t o = angle_tracks.first.first;
    const size_t a = angle_tracks.first.second;
    const auto &tracks = angle_tracks.second;
    const Direction incident_direction(d_quadrature->mu(o, a),
                                       d_quadrature->eta(o, a),
                                       d_quadrature->xi(o, a));

    for (size_t t = 0; t < tracks.size(); ++t)
    {
      const auto &track = tracks[t];
      const int side = endpoint_side(track->enter(),
                                     incident_direction,
                                     true,
                                     *d_mesh,
                                     D::dimension);
      Insist(side >= 0, "MOC track entrance is not on the boundary.");
      const std::string type = d_bc_type[side];
      if (!is_cyclic_type(type))
        continue;

      const BoundaryTarget target =
        map_boundary_target(track->enter(),
                            incident_direction,
                            side,
                            type,
                            *d_mesh,
                            D::dimension,
                            rotation_angle,
                            rotation_center_x,
                            rotation_center_y);
      if (!target.active)
        continue;

      const TrackCollection::key_type source_key =
        source_direction_key(*d_quadrature, target.direction);
      const Direction source_direction(d_quadrature->mu(source_key.first,
                                                       source_key.second),
                                       d_quadrature->eta(source_key.first,
                                                        source_key.second),
                                       d_quadrature->xi(source_key.first,
                                                       source_key.second));

      std::vector<Candidate> candidates;
      const auto source_tracks = d_tracks->tracks(source_key.first,
                                                  source_key.second);
      for (size_t source_t = 0; source_t < source_tracks.size(); ++source_t)
      {
        const int exit_side =
          endpoint_side(source_tracks[source_t]->exit(),
                        source_direction,
                        false,
                        *d_mesh,
                        D::dimension);
        if (exit_side == target.side)
        {
          candidates.push_back(Candidate(
              source_t,
              BoundaryPoint(exit_side, source_tracks[source_t]->exit())));
        }
      }
      if (candidates.empty())
        continue;

      const std::vector<InterpolationTerm> interpolation =
        BoundaryInterpolator::interpolate(BoundaryPoint(target.side,
                                                       target.point),
                                          candidates,
                                          face_dimension);
      vec_feed terms;
      for (const auto &term: interpolation)
        terms.push_back(FeedTerm(source_key.first,
                                 source_key.second,
                                 term.track,
                                 term.weight,
                                 term.exact));

      d_feed_terms[o][a][t] = terms;
      if (!terms.empty())
      {
        const auto &term = *std::max_element(
            terms.begin(),
            terms.end(),
            [](const FeedTerm &lhs, const FeedTerm &rhs)
            {
              return lhs.weight < rhs.weight;
            });
        d_feed_from[o][a][t][0] = term.octant;
        d_feed_from[o][a][t][1] = term.angle;
        d_feed_from[o][a][t][2] = term.track;
        if (term.octant < d_feed_into.size() &&
            term.angle < d_feed_into[term.octant].size() &&
            term.track < d_feed_into[term.octant][term.angle].size())
        {
          d_feed_into[term.octant][term.angle][term.track][0] = o;
          d_feed_into[term.octant][term.angle][term.track][1] = a;
          d_feed_into[term.octant][term.angle][term.track][2] = t;
        }
      }
    }
  }

}

//---------------------------------------------------------------------------//
template<class D>
void BoundaryMOC<D>::setup_side_indices()
{
  d_side_index.assign(2*D::dimension, vec2_int());
  std::fill(d_boundary_flux_size.begin(), d_boundary_flux_size.end(), 0);
  if (!d_tracks)
    return;

  for (const auto &angle_tracks: d_tracks->tracks())
  {
    const size_t o = angle_tracks.first.first;
    const size_t a = angle_tracks.first.second;
    const auto &tracks = angle_tracks.second;
    const Direction direction(d_quadrature->mu(o, a),
                              d_quadrature->eta(o, a),
                              d_quadrature->xi(o, a));
    for (size_t t = 0; t < tracks.size(); ++t)
    {
      const int side = endpoint_side(tracks[t]->enter(),
                                     direction,
                                     true,
                                     *d_mesh,
                                     D::dimension);
      Insist(side >= 0, "MOC track entrance is not on the boundary.");
      vec_int triplet(3, 0);
      triplet[0] = o;
      triplet[1] = a;
      triplet[2] = t;
      d_side_index[side].push_back(triplet);
    }
  }

  for (size_t side = 0; side < d_side_index.size(); ++side)
    d_boundary_flux_size[side] =
      static_cast<int>(2 * d_side_index[side].size());

}

//---------------------------------------------------------------------------//
template<class D>
void BoundaryMOC<D>::set_tracks(SP_trackcollection tracks)
{
  Require(tracks);
  d_tracks = tracks;
  initialize();
  setup_indices();
  setup_side_indices();
}

//---------------------------------------------------------------------------//
template<class D>
void BoundaryMOC<D>::psi(const size_t  g,
                         double       *v,
                         const int     inout,
                         const int     gs,
                         bool          onlyref)
{
  Require(g < d_number_groups);
  Require(v);
  Require(inout == Base::IN || inout == Base::OUT);
  Require(gs == Base::GET || gs == Base::SET);

  for (size_t side = 0; side < 2*D::dimension; ++side)
  {
    if (onlyref && !d_is_reflective[side])
      continue;

    const vec2_int &side_index = d_side_index[side];
    for (size_t i = 0; i < side_index.size(); ++i)
    {
      const size_t o = side_index[i][0];
      const size_t a = side_index[i][1];
      const size_t t = side_index[i][2];
      double &boundary_value = (*this)(g, o, a, inout, t);
      if (gs == Base::SET)
        boundary_value = *v;
      else
        *v = boundary_value;
      ++v;
    }
  }
}

//---------------------------------------------------------------------------//
// EXPLICIT INSTANTIATIONS
//---------------------------------------------------------------------------//

BOUNDARY_INSTANTIATE_EXPORT(BoundaryMOC<_1D>)
BOUNDARY_INSTANTIATE_EXPORT(BoundaryMOC<_2D>)
BOUNDARY_INSTANTIATE_EXPORT(BoundaryMOC<_3D>)

} // end namespace detran

//---------------------------------------------------------------------------//
//              end of file BoundaryMOC.cc
//---------------------------------------------------------------------------//
