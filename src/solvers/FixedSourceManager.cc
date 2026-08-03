//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  FixedSourceManager.cc
 *  @brief FixedSourceManager class definition
 *  @note  Copyright(C) 2012-2013 Jeremy Roberts
 */
//----------------------------------------------------------------------------//

#include "FixedSourceManager.hh"
#include "angle/QuadratureFactory.hh"
#include "boundary/BoundaryDiffusion.hh"
#include "boundary/BoundaryMOC.hh"
#include "boundary/BoundarySN.hh"
#include "boundary/BoundaryFactory.t.hh"
#include "geometry/Geometry.hh"
#include "geometry/Tracker.hh"
#include "geometry/Tracking.hh"
#include "angle/ProductQuadrature.hh"
// Multigroup solvers
#include "MGSolverGS.hh"
#include "MGDiffusionSolver.hh"
#include "MGSolverGMRES.hh"
#include "MGSolverCMFD.hh"
#include <string>


namespace detran
{

namespace
{

//----------------------------------------------------------------------------//
std::vector<double> mesh_volumes(detran_geometry::Mesh::SP_mesh mesh)
{
  Require(mesh);
  std::vector<double> volume(mesh->number_cells(), 0.0);
  for (int cell = 0; cell < mesh->number_cells(); ++cell)
    volume[cell] = mesh->volume(cell);
  return volume;
}

//----------------------------------------------------------------------------//
detran_geometry::TrackingOptions
tracking_options(detran_utilities::InputDB::SP_input input)
{
  Require(input);
  detran_geometry::TrackingOptions options;
  if (input->check("tracker_maximum_spacing"))
    options.spacing = input->get<double>("tracker_maximum_spacing");
  if (input->check("tracker_minimum_number"))
    options.minimum_tracks = input->get<int>("tracker_minimum_number");
  if (input->check("tracker_symmetric_tracks"))
    options.symmetric_tracks = 0 != input->get<int>("tracker_symmetric_tracks");
  return options;
}

//----------------------------------------------------------------------------//
template <class D>
detran_geometry::TrackCollection::SP_trackcollection
build_moc_tracks(detran_utilities::InputDB::SP_input input,
                 detran_geometry::Mesh::SP_mesh mesh,
                 detran_angle::ProductQuadrature::SP_quadrature quadrature)
{
  THROW("MOC transport manager setup requires 2-D or 3-D tracking.");
  return detran_geometry::TrackCollection::SP_trackcollection();
}

//----------------------------------------------------------------------------//
template <>
detran_geometry::TrackCollection::SP_trackcollection
build_moc_tracks<_2D>(detran_utilities::InputDB::SP_input input,
                      detran_geometry::Mesh::SP_mesh mesh,
                      detran_angle::ProductQuadrature::SP_quadrature quadrature)
{
  detran_geometry::Tracker tracker(input, quadrature);
  detran_geometry::TrackCollection::SP_trackcollection tracks =
      tracker.trackit(mesh);
  tracks->normalize(mesh_volumes(mesh));
  return tracks;
}

//----------------------------------------------------------------------------//
template <>
detran_geometry::TrackCollection::SP_trackcollection
build_moc_tracks<_3D>(detran_utilities::InputDB::SP_input input,
                      detran_geometry::Mesh::SP_mesh mesh,
                      detran_angle::ProductQuadrature::SP_quadrature quadrature)
{
  auto geometry = std::make_shared<detran_geometry::Geometry3D>(mesh);
  detran_geometry::DirectionSet3D directions =
      detran_geometry::DirectionSet3D::from_product_quadrature(quadrature);
  detran_geometry::Tracker3D tracker;
  detran_geometry::TrackCollection::SP_trackcollection tracks =
      tracker.track(geometry, directions, tracking_options(input));
  tracks->normalize(mesh_volumes(mesh));
  return tracks;
}

} // namespace

//----------------------------------------------------------------------------//
template <class D>
FixedSourceManager<D>::FixedSourceManager(int          argc,
                                          char        *argv[],
                                          SP_input     input,
                                          SP_material  material,
                                          SP_mesh      mesh,
                                          bool         multiply,
                                          bool         fission)
  : TransportManager(argc, argv)
  , d_input(input)
  , d_material(material)
  , d_mesh(mesh)
  , d_adjoint(false)
  , d_discretization(0)
  , d_multiply(multiply)
  , d_fission(multiply || fission)
  , d_is_setup(false)
  , d_is_ready(false)
  , d_generation(0)
{
  Require(d_input);
  Require(d_material);
  Require(d_mesh);
}

//----------------------------------------------------------------------------//
template <class D>
FixedSourceManager<D>::FixedSourceManager(SP_input    input,
                                          SP_material material,
                                          SP_mesh     mesh,
                                          bool        multiply,
                                          bool        fission)
  : d_input(input)
  , d_material(material)
  , d_mesh(mesh)
  , d_adjoint(false)
  , d_discretization(0)
  , d_multiply(multiply)
  , d_fission(multiply || fission)
  , d_is_setup(false)
  , d_is_ready(false)
  , d_generation(0)
{
  Require(d_input);
  Require(d_material);
  Require(d_mesh);
  Insist(d_mesh->dimension() == D::dimension,
         "Solver dimension != and mesh dimension.");
}


//----------------------------------------------------------------------------//
template <class D>
void FixedSourceManager<D>::setup()
{
  //--------------------------------------------------------------------------//
  // DISCRETIZATION
  //--------------------------------------------------------------------------//

  std::string eq = "dd";
  d_discretization = SN;
  if (d_input->check("equation"))
    eq = d_input->get<std::string>("equation");
  if (eq == "scmoc" || eq == "ddmoc")
    d_discretization = MOC;
  else if (eq == "diffusion")
    d_discretization = DIFF;

  //--------------------------------------------------------------------------//
  // QUADRATURE
  //--------------------------------------------------------------------------//

  // Setup the quadrature if needed
  if (d_discretization != DIFF)
  {
    d_quadrature =
      detran_angle::QuadratureFactory::build(d_input, D::dimension);
    Assert(d_quadrature);
  }

  //--------------------------------------------------------------------------//
  // BOUNDARY AND STATE
  //--------------------------------------------------------------------------//

  // Setup the boundary conditions
  if (d_discretization == MOC)
  {
    auto product_quadrature =
        std::dynamic_pointer_cast<detran_angle::ProductQuadrature>(
            d_quadrature);
    Insist(product_quadrature,
           "MOC transport manager requires a ProductQuadrature.");

    auto tracks = build_moc_tracks<D>(d_input, d_mesh, product_quadrature);
    d_boundary = std::make_shared<BoundaryMOC<D> >(
        d_input, d_mesh, product_quadrature, tracks);
  }
  else if (d_discretization == SN)
  {
    d_boundary = BoundaryFactory<D, BoundarySN>::
      build(d_input, d_mesh, d_quadrature);
  }
  else
  {
    d_boundary = BoundaryFactory<D, BoundaryDiffusion>::
      build(d_input, d_mesh, d_quadrature);
  }
  Insist(d_boundary, "bad boundary");
  // Setup the state vector.
  d_state  = std::make_shared<State>(d_input, d_mesh, d_quadrature);

  //--------------------------------------------------------------------------//
  // FISSION SOURCE
  //--------------------------------------------------------------------------//

  if (d_fission)
    d_fissionsource  = std::make_shared<FissionSource>(d_state, d_mesh, d_material);

  // Signify the manager is ready to solve
  d_is_setup = true;

  // Ensure a solver is rebuilt
  d_is_ready = false;

  Ensure(d_boundary);
  Ensure(d_state);
}

//----------------------------------------------------------------------------//
template <class D>
void FixedSourceManager<D>::set_source(SP_source q)
{
  if (!q)
  {
    std::cout << "The source q is null.  Ignoring it." << std::endl;
    return;
  }
  // Otherwise, add it to the source list.
  d_sources.push_back(q);
}

//----------------------------------------------------------------------------//
template <class D>
bool FixedSourceManager<D>::set_solver()
{
  if (!d_is_setup)
  {
    std::cout << "You must setup the manager before solving.  Skipping solve."
              << std::endl;
    return false;
  }

  if (d_discretization == DIFF)
  {
    // Only option is explicit matrix construction
    d_solver = std::make_shared<MGDiffusionSolver<D> >(d_state, d_material, d_boundary,
                                        d_sources, d_fissionsource,
                                        d_multiply);
    d_is_ready = true;
  }
  else
  {
    // Default solver is Gauss-Seidel
    std::string outer_solver = "GS";
    if (d_input->check("outer_solver"))
      outer_solver = d_input->get<std::string>("outer_solver");

    if (outer_solver == "GS")
    {
      d_solver = std::make_shared<MGSolverGS<D> >(d_state, d_material, d_boundary,
                                   d_sources, d_fissionsource, d_multiply);
    }
    else if (outer_solver == "CMFD")
    {
      d_solver = std::make_shared<MGSolverCMFD<D> >(d_state, d_material, d_boundary,
                                     d_sources, d_fissionsource, d_multiply);
    }
    else if (outer_solver == "GMRES")
    {
      d_solver = std::make_shared<MGSolverGMRES<D> >(d_state, d_material, d_boundary,
                                      d_sources, d_fissionsource, d_multiply);
    }
    else
    {
      std::cout << "Unsupported outer_solver type selected:"
                << outer_solver << std::endl;
      return false;
    }
    d_is_ready = true;
  }
  return d_is_ready;
}

//----------------------------------------------------------------------------//
template <class D>
bool FixedSourceManager<D>::solve(const double keff)
{

  if (!d_is_ready)
  {
    std::cout << "You must set the solver before solving.  Skipping solve."
              << std::endl;
    return false;
  }

  // Solve the problem
  d_solver->solve(keff);

  return true;
}

//----------------------------------------------------------------------------//
template <class D>
double FixedSourceManager<D>::iterate(const int generation)
{
  // Preconditions
  Require(!d_multiply);
  Require(d_fissionsource);
  Require(d_is_ready);

  using detran_utilities::norm_residual;

  //  setup problem
  //  build fixed source
  //  solve generation 0
  //  save state & boundary for response
  //  for generation = 1, N
  //    compute first fission source
  //    wipe fixed source & boundary
  //    solve generation
  //    save state & boundary

  // Save current group flux.
  State::group_moments_type phi_old = d_state->all_phi();

  if (generation == 0)
  {
    // Solve the direct problem.
    d_solver->solve();
    // Kill the fixed source vector and rebuild the solver with no
    // external sources.
    d_sources.clear();
    set_solver();
  }
  else
  {
    // Build fission source from current state.
    d_fissionsource->update();
    // Wipe state and boundary
    d_state->clear();
    d_boundary->clear();
    // Solve the problem
    d_solver->solve();
  }

  // Compute L2 norm of difference between iterates
  double norm_delta_phi   = 0;
  double norm_delta_phi_g = 0;
  for (int g = 0; g < d_material->number_groups(); ++g)
  {
    norm_delta_phi_g = norm_residual(d_state->phi(g), phi_old[g], "L2");
    norm_delta_phi += norm_delta_phi_g * norm_delta_phi_g;
  }
  norm_delta_phi = std::sqrt(norm_delta_phi);

  return norm_delta_phi;
}

//----------------------------------------------------------------------------//
// EXPLICIT INSTANTIATIONS
//----------------------------------------------------------------------------//

SOLVERS_INSTANTIATE_EXPORT(FixedSourceManager<_1D>)
SOLVERS_INSTANTIATE_EXPORT(FixedSourceManager<_2D>)
SOLVERS_INSTANTIATE_EXPORT(FixedSourceManager<_3D>)
SOLVERS_TEMPLATE_EXPORT(detran_utilities::SP<FixedSourceManager<_1D> >)
SOLVERS_TEMPLATE_EXPORT(detran_utilities::SP<FixedSourceManager<_2D> >)
SOLVERS_TEMPLATE_EXPORT(detran_utilities::SP<FixedSourceManager<_3D> >)

} // end namespace detran
