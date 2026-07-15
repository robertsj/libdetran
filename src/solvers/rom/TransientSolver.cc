//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  TransientSolver.cc
 *  @brief TransientSolver class definition.
 *  @note  Copyright(C) 2020 Jeremy Roberts
 */
//----------------------------------------------------------------------------//


#include "TransientSolver.hh"

template <class D>
TransientSolver<D>::TransientSolver(SP_input inp, SP_mesh mesh, SP_material material,
		                         SP_matrix flux_basis, SP_matrix precursors_basis)
:d_mesh(mesh),
 d_material(material),
 d_inp(inp),
 d_precursors_basis(precursors_basis),
 d_flux_basis(flux_basis),
 d_maximum_iterations(1)
 {
  d_num_cells = d_mesh->number_cells();
  d_number_groups = d_material->number_groups();
  d_precursors_group = d_material->number_precursor_groups();

  d_rf = d_flux_basis->number_columns();
  d_rc = d_precursors_basis->number_columns();

  d_n = d_rf + d_rc;

  if (d_inp->check("ts_final_time"))
    d_final_time = d_inp->template get<double>("ts_final_time");
  Assert(d_final_time > 0.0);

  if (d_inp->check("ts_step_size"))
    d_dt = d_inp->template get<double>("ts_step_size");
  Assert(d_dt > 0.0);

  // Compute the number of steps.  May result in longer time than requested!
  d_number_steps = std::ceil(d_final_time / d_dt);

  // setting macro steps in case quasi-static approach is used
  if (d_inp->check("ts_step_macro"))
  {
	d_dt_macro = d_inp->template get<double>("ts_step_macro");
    macro_update = std::ceil(d_dt_macro/d_dt);
  }
  else macro_update = 1;

  d_P = std::make_shared<callow::Vector>(d_num_cells* d_precursors_group, 0.0);
  d_phi = std::make_shared<callow::Vector>(d_num_cells* d_number_groups, 0.0);

  d_phi0_r = std::make_shared<callow::Vector>(d_rf, 0.0);
  d_P0_r = std::make_shared<callow::Vector>(d_rc, 0.0);

  d_A = std::make_shared<callow::MatrixDense>(d_n, d_n);

  // long vector of flux and precursors
  d_sols = std::make_shared<callow::MatrixDense>(d_n, d_number_steps+1);

  // long vector of reduced flux and precursors
  d_sol_r = std::make_shared<callow::Vector>(d_n, 0.0);

  d_sol0_r = std::make_shared<callow::Vector>(d_n, 0.0);

  // the RHS vector of the reduced system
  d_RHS = std::make_shared<callow::Vector>(d_n, 0.0);

  d_x0 = std::make_shared<callow::Vector>(d_rf, 0.0);

  if (d_inp->check("rom_solver_db"))
	  db = d_inp->template get<SP_input>("rom_solver_db");
  else db = inp;

  d_solver = LinearSolverCreator::Create(db);

  if (d_inp->check("ts_max_iters"))
      d_maximum_iterations = d_inp->template get<int>("ts_max_iters");

  if (d_inp->check("ts_tolerance"))
      d_tolerance = d_inp->template get<double>("ts_tolerance");

  d_equation = "diffusion";
  if (d_inp->check("equation"))
      d_equation = d_inp->template get<std::string>("equation");

  if (d_equation == "dd")
  {
	// to get the transport and sweep operator
    d_inp->put<std::string>("outer_solver", "GMRES");
	d_inp->put<int>("outer_krylov_group_cutoff", 0);
    d_inp->put<std::string>("eigen_solver", "GD");
  }

  // matrix of precursors concentraion at all time steps
  d_precursors = std::make_shared<callow::MatrixDense>(d_num_cells*d_precursors_group, d_number_steps+1);
  // matrix of the flux at all time steps
  d_flux = std::make_shared<callow::MatrixDense>(d_number_groups*d_num_cells, d_number_steps+1);
  // vector of the power at all time steps
  d_power = std::make_shared<callow::Vector>(d_number_steps+1);
  // matrix of the spatail power
  d_spatial_power = std::make_shared<callow::MatrixDense>(d_num_cells, d_number_steps+1);

  // temporary to store the cross section in case there is feedback
  XS = std::make_shared<callow::MatrixDense>(d_num_cells, d_number_steps+1);
  XS_1 = std::make_shared<callow::MatrixDense>(d_num_cells, d_number_steps+1);

}

//------------------------------------------------------------------------------------//

template <class D>
void TransientSolver<D>::initialize_precursors()
{
  d_material->update(0.0, 0, 1, false);

  d_fissionsource = std::make_shared<FissionSource>(d_state, d_mesh, d_material);
  d_fissionsource->update();

  const State::moments_type &fd = d_fissionsource->density();

  const vec_int &mt = d_mesh->mesh_map("MATERIAL");

  for (int i = 0; i < d_precursors_group; ++i)
  {
    double inv_lambda = 1.0 / d_material->lambda(i);
    for (int cell = 0; cell < d_num_cells; ++cell)
    {
      (*d_P)[cell + i*d_num_cells] = inv_lambda * d_material->beta(mt[cell], i) * fd[cell];
      // store the initial concentration in the solution matrix
      (*d_precursors)(cell + i*d_num_cells, 0) =  (*d_P)[cell + i*d_num_cells];
    }
  }
}

//------------------------------------------------------------------------------------//

/// Project the initial flux and precursors concentration
template <class D>
void TransientSolver<D>::ProjectInitial()
{
  for (int g=0; g<d_number_groups; g++)
  {
    for (int cell=0; cell<d_num_cells; cell++)
    {
      (*d_phi)[cell + g*d_num_cells] = d_state->phi(g)[cell];
      //store the initial flux
      (*d_flux)(cell + g*d_num_cells, 0) = d_state->phi(g)[cell];
    }
  }

  // project initial flux
  d_flux_basis->multiply_transpose(*d_phi, *d_phi0_r);

  // project initial precursors
  d_precursors_basis->multiply_transpose(*d_P, *d_P0_r);

  // compute the RHS of the step 1

  for (int i=0; i<d_rc; i++)
    (*d_sol0_r)(i+d_rf) = (*d_P0_r)[i];

  int rg = d_rf/d_number_groups;
  for (int g=0; g<d_number_groups; g++)
  {
    for (int i=0; i<rg; i++)
    {
      (*d_sol0_r)(i+g*rg) = (*d_phi0_r)[i+g*rg];
    }
  }

 // compute and store the initial power
 const vec_int &mat_map = d_mesh->mesh_map("MATERIAL");
 int m;
 for (int cell=0; cell<d_num_cells; cell++)
 {
   m = mat_map[cell];
   (*d_power)[0] += d_state->phi(0)[cell]*d_material->sigma_f(m, 0) +
      	             d_state->phi(1)[cell]*d_material->sigma_f(m, 1) ;
 }
}

//------------------------------------------------------------------------------------//

template <class D>
void TransientSolver<D>::Construct_Operator()
{
  // get the matrices
  KineticMatrices<D> K(d_inp, d_mesh, d_material, d_flux_basis, d_precursors_basis);
  d_precursors_decay = std::make_shared<callow::MatrixDense>(d_rc, d_rc);
  d_precursors_decay = K.precursors_decay();

  d_delayed_production = std::make_shared<callow::MatrixDense>(d_rf, d_rc);

  d_precursors_production = std::make_shared<callow::MatrixDense>(d_rc, d_rf);
  d_precursors_production = K.precursors_production();

  OperatorProjection Projector(1);

  // if diffusion
  if (d_equation == "diffusion")
  {
    SP_lossoperator L(new DiffusionLossOperator(d_inp, d_material, d_mesh, true, 0.0, false, 1.0, false));
    d_L = L;

    d_delayed_production = K.delayed_production();
  }

  // if transport
  else if (d_equation == "dd")
  {
    SP_mg_solver mg_solver;
    mg_solver = std::make_shared<FixedSourceManager<D> >(d_inp, d_material, d_mesh, true, true);
    mg_solver->setup();
    mg_solver->set_solver();

    typename RHS_Operator_T::SP_operator L;
    MGSolverGMRES<D>* mgs =
    dynamic_cast<MGSolverGMRES<D>*>(&(*mg_solver->solver()));
    Insist(mgs, "EigenGD requires GMRES for the MG problem to get the operator.");

    // Transport operator
    L = mgs->get_operator();
    L->sweeper()->set_update_boundary(false);
    d_L = L;

    // MGSweep operator
    d_S = std::make_shared<Operator_S>(mg_solver->state(),
				                       mg_solver->boundary(),
		                               mgs->sweeper(),
		                               mgs->sweepsource(),
		                               0, false);

    d_US = std::make_shared<callow::MatrixDense>(d_rf, d_rf);
    Projector.SetOperators(d_S, d_flux_basis);
    Projector.Project(d_US);

    d_delayed_production = K.delayed_production(d_S);
  }

  // project transport/diffusion operator
  Projector.SetOperators(d_L, d_flux_basis);
  d_Lr = std::make_shared<callow::MatrixDense>(d_rf, d_rf);
  Projector.Project(d_Lr);

  for (int i=0; i<d_rf; i++)
  { // fill the upper left of A
    for (int j=0; j<d_rf; j++)
    {
      (*d_A)(i, j) = (*d_Lr)(i, j);
    }
  }

  // fill the lower half of A
  for (int i=0; i<d_rc ; i++)
  {
    // lower left
    for (int j=0; j<d_rf; j++)
    {
      (*d_A)(d_rf+i, j) = (*d_precursors_production)(i, j);
    }
    // lower right
    for (int k=0; k<d_rc; k++)
    {
      (*d_A)(d_rf+i, k+d_rf) = (*d_precursors_decay)(i, k);
    }
  }

  if (d_projection_interpolate_online)
  {
    d_US_L = std::make_shared<callow::MatrixDense>(d_rf, d_rf);
    d_US_R = std::make_shared<callow::MatrixDense>(d_rf, d_rf);

    d_delayed_production_L = std::make_shared<callow::MatrixDense>(d_rf, d_rc);
    d_delayed_production_R = std::make_shared<callow::MatrixDense>(d_rf, d_rc);

    d_L_L = std::make_shared<callow::MatrixDense>(d_rf, d_rf);
    d_L_R = std::make_shared<callow::MatrixDense>(d_rf, d_rf);

    t0 = 0.0;
    d_L_L = d_Lr;
    if (d_equation == "dd")
    {
      d_US_L = d_US;
      d_delayed_production_L = d_delayed_production;
    }
  }
}

//---------------------------------------------------------------------//

template <class D>
void TransientSolver<D>::Refresh_Operator()
{
  OperatorProjection Projector(1);

  // if diffusion
  if (d_equation == "diffusion")
  {
    if (deim_flag)
    {
      SP_lossoperatorDEIM L_DEIM(new DiffusionLossOperatorDEIM(d_inp, d_material, d_mesh, true, 0.0, false, 1.0, false));

      d_b_deim = L_DEIM->VectorizedLossOpertator();

      DEIM_online();
    }

    else
    {
      SP_lossoperator L(new DiffusionLossOperator(d_inp, d_material, d_mesh, true, 0.0, false, 1.0, false));
      d_L = L;
    }
  }

  else if (d_equation == "dd")
  {
    SP_mg_solver mg_solver;
    mg_solver = std::make_shared<FixedSourceManager<D> >(d_inp, d_material, d_mesh, true, true);
    mg_solver->setup();
    mg_solver->set_solver();

    typename RHS_Operator_T::SP_operator L;
    MGSolverGMRES<D>* mgs =
    dynamic_cast<MGSolverGMRES<D>*>(&(*mg_solver->solver()));
    Insist(mgs, "EigenGD requires GMRES for the MG problem to get the operator.");

    // Transport operator
    L = mgs->get_operator();
    L->sweeper()->set_update_boundary(false);
    d_L = L;

    // MGSweep operator
    d_S = std::make_shared<Operator_S>(mg_solver->state(),
			                           mg_solver->boundary(),
	                                   mgs->sweeper(),
	                                   mgs->sweepsource(),
	                                   0, false);

    d_US = std::make_shared<callow::MatrixDense>(d_rf, d_rf);
	  Projector.SetOperators(d_S, d_flux_basis);
    Projector.Project(d_US);

    KineticMatrices<D> K(d_inp, d_mesh, d_material, d_flux_basis, d_precursors_basis);

    d_delayed_production = std::make_shared<callow::MatrixDense>(d_rf, d_rc);
    d_delayed_production = K.delayed_production(d_S);
  }

  // project if not using deim or not using interpolation
  if (!deim_flag )
  {
	  d_Lr = std::make_shared<callow::MatrixDense>(d_rf, d_rf);
	  Projector.SetOperators(d_L, d_flux_basis);
	  Projector.Project(d_Lr);
  }

  // modify the sub-matrix of A that changes
  for (int i=0; i<d_rf; i++)
  {
	  for (int j=0; j<d_rf; j++)
    {
	    (*d_A)(i , j) = (*d_Lr)(i , j);
    }
  }
}

//------------------------------------------------------------------------------------//

template <class D>
void TransientSolver<D>::update_RHS()
{
  Vector b(d_rf, 0.0);
  Vector x(d_rc, 0.0);

  for (int i=0; i<d_rc; i++)
  {
    x[i] = (*d_sol0_r)[i+d_rf];
	  (*d_RHS)(i+d_rf) = (*d_sol0_r)[i+d_rf];
  }

  d_delayed_production->multiply(x, b);

  int rg = d_rf/d_number_groups;

  if (d_equation == "dd")
  {
    Vector b2(d_rf, 0.0);
    Vector x2(d_rf, 0.0);
	  for (int g=0; g<d_number_groups; g++)
	  {
	    for (int i=0; i<rg; i++)
	    {
	      x2[i+g*rg] = (*d_sol0_r)[i+g*rg]/(d_material->velocity(g)*d_dt);
	    }
	  }

	  d_US->multiply(x2, b2);

	  for (int i=0; i<d_rf; i++) (*d_RHS)(i) = b2[i] + b[i];
  }

  else
  {
    for (int g=0; g<d_number_groups; g++)
	  {
	    for (int i=0; i<rg; i++)
		  (*d_RHS)(i+g*rg) =
			(*d_sol0_r)(i+g*rg)/(d_material->velocity(g)*d_dt) + b[i+g*rg];
	  }
  }
}

//------------------------------------------------------------------------------------//

template <class D>
void TransientSolver<D>::step(int step_no, double t)
{
  if (d_projection_interpolate_online)
  {
    // need to get the reduced operators at the fisrt macro step
    // and interpolate between to to get the solution at the micro steps

    int macro = (step_no +1)%macro_update;

    if (step_no == 0)
    {
      d_material->update(d_dt_macro, d_dt, 1, true);

      Refresh_Operator();

      for (int i=0; i<d_rf; i++)
      {
        for (int j=0; j<d_rf; j++)
        {
      	  (*d_L_R)(i, j) = (*d_Lr)(i, j);
        }
      }
      if (d_equation == "dd")
      {
        for (int i=0; i<d_rf; i++)
    	  {
    	    for (int j=0; j<d_rf; j++)
    	    {
    	      (*d_US_R)(i, j) = (*d_US)(i, j);
    	    }
     	  }

        for (int k=0; k<d_rc; k++)
        {
          for (int i=0; i<d_rf; i++)
          {
            (*d_delayed_production_R)(i, k) = (*d_delayed_production)(i, k);
          }
        }
      }
    }
    else
    {
      if (macro==0)
      {
        update_left_operators(t);
        update_right_operators(t);
      }
    }

    d_material->update(t, d_dt, 1, true);
    InterpolateProjection(t);

    }
    else if (d_projection_interpolate)
    {
	    InterpolateProjection(t);
    }

    else
    {
      d_material->update(t, d_dt, 1, true);
      Refresh_Operator();
  }

  if (d_equation == "dd")  update_RHS();

  d_solver->set_operators(d_A, db);

  // store previous iteration
  for (int i=0; i<d_rf; i++)
  {
    (*d_x0)[i] = (*d_sol_r)[i];
  }

  d_solver->solve(*d_RHS, *d_sol_r);

  if (d_multiphysics)
  {
    update_multiphysics(t, d_dt, 1, Temp_State_basis);
  }
}

//------------------------------------------------------------------------------------//

template <class D>
void TransientSolver<D>::Solve(SP_state initial_state)
{
  d_state = initial_state;

  initialize_precursors();

  d_material->update(0.0, d_dt, 1, true);

  Construct_Operator();

  ProjectInitial();

  if (d_multiphysics) *d_vec_multiphysics[0] = *d_multiphysics;

  double t = 0.0;

  if (deim_flag)
  {
    DEIM_offline();
  }

  for (int step_no=0; step_no< d_number_steps; step_no++)
  {
    t += d_dt;

    if (d_equation != "dd") update_RHS();

    size_t iteration = 1;
    for (; iteration <= d_maximum_iterations; ++iteration)
    {
      step(step_no, t);

      //if (d_equation == "dd") update_RHS();

      bool converged = check_convergence();
      if (iteration == d_maximum_iterations) converged = true;
      if (converged) break;
   }    // end iterations


   for (int i=0; i<d_n; i++)  (*d_sol0_r)[i] = (*d_sol_r)[i];

   // reconstruct the full solution
   reconstruct(step_no);

   // store the temperature
   if (d_multiphysics)
   {
     *d_vec_multiphysics[0] = *d_multiphysics;
      double *y_ = &d_multiphysics->variable(0)[0];
      d_T->insert_col(step_no+1, y_, 0);
   }
 }

  if (d_multiphysics) d_T->print_matlab("1D_Slab_T.txt");
  XS->print_matlab("cross_section_macro_micro=10_iteration.txt");
  XS_1->print_matlab("thermal_cross_rom_iteration.txt");

}

//------------------------------------------------------------------------------------//

template <class D>
void TransientSolver<D>::reconstruct(int step)
{
  callow::Vector v1(d_rf, 0.0);
  callow::Vector v2(d_rc, 0.0);

  for (int f=0; f< d_rf; f++)
  {
    v1[f] = (*d_sol_r)(f);
  }

  d_flux_basis->multiply(v1, *d_phi);

  for (int p=0; p<d_rc; p++)
  {
    v2[p] = (*d_sol_r)(p + d_rf);
  }

  d_precursors_basis->multiply(v2, *d_P);

  double *phi = &(*d_phi)[0];
  double *C_ = &(*d_P)[0];

  d_flux->insert_col(step+1, phi, 0);
  d_precursors->insert_col(step+1, C_, 0);

  const vec_int &mat_map = d_mesh->mesh_map("MATERIAL");
  int m;

  for (int cell=0; cell<d_mesh->number_cells(); cell++)
  {
    m = mat_map[cell];

    (*d_spatial_power)(cell, step+1) = phi[cell]*d_material->sigma_f(m, 0) +
               phi[cell + d_num_cells]*d_material->sigma_f(m, 1) ;
    (*d_power)[step+1] +=  (*d_spatial_power)(cell, step+1);
    (*XS)(cell, step+1) = d_material->sigma_a(m, 0);
    (*XS_1)(cell, step+1) = d_material->sigma_a(m, 1);

  }
}

//------------------------------------------------------------------------------//

template <class D>
void TransientSolver<D>::ComputeResidual(int step)
{
  int m = d_num_cells* d_number_groups;
  callow::Vector Residual(m, 0.0);
  callow::Vector RL(m, 0.0);
  callow::Vector RF(m, 0.0);

  const vec_int &mat_map = d_mesh->mesh_map("MATERIAL");

  d_L->multiply(*d_phi, RL);

  d_G->multiply(*d_phi, RF);

  for(int g=0; g< d_number_groups; g++)
  {
    for (int i=0; i < d_num_cells; i++)
    {
      int m = mat_map[i];

      for (int I=0; I<d_precursors_group; I++)
      {
	    Residual[i + g*d_num_cells] += (*d_precursors)(i+I*d_num_cells, step+1)*d_material->lambda(I)*d_material->velocity(g)*d_material->chi(m, g)*d_dt ;
      }

      Residual[i + g*d_num_cells] += (*d_flux)(i+g*d_num_cells, step) - RL(i+g*d_num_cells)*d_material->velocity(g)*d_dt
	                                 + RF(i+g*d_num_cells)*(1 - d_material->beta_total(m))*d_material->velocity(g)*d_dt
									 - (*d_flux)(i+g*d_num_cells, step+1);
    }
  }

  (*d_Residual)[step] = Residual.norm(2);
}
//------------------------------------------------------------------------------//

template <class D>
void TransientSolver<D>::DEIM_offline()
{
  offline_stage O(d_L, d_flux_basis, d_deim_basis, r_deim);

  l = O.Interpolation_indices();

  O.map_indices();

  Ur_deim = O.ReducedBasis();

  M_L = O.Decompositon();

  d_solver_deim = LinearSolverCreator::Create(db);

  d_solver_deim->set_operators(Ur_deim, d_inp->template get<SP_input>("rom_solver_db"));

  // deim coefficient vector
  d_x_deim = std::make_shared<callow::Vector>(r_deim, 0.0);

  // pass target rows and columns to the input
  d_inp->put("deim_rows", O.target_rows());
  d_inp->put("deim_cols", O.target_cols());
}

//----------------------------------------------------------------------------//

template <class D>
void TransientSolver<D>::InterpolateProjection(double t)
{
  if (d_projection_interpolate_online)
  {
    for (int i=0; i<d_rf; i++)
    {
      for (int j=0; j<d_rf; j++)
      {
        (*d_Lr)(j, i) = interpolate(t0, t0+d_dt_macro, (*d_L_L)(j, i), (*d_L_R)(j, i), t, false);
        if (d_equation == "dd") (*d_US)(j, i) = interpolate(t0, t0+d_dt_macro, (*d_US_L)(j, i), (*d_US_R)(j, i), t, false);
      }
    }

    if (d_equation == "dd")
    {
      for (int k=0; k<d_rc; k++)
      {
        for (int i=0; i<d_rf; i++)
        {
          (*d_delayed_production)(i, k) = interpolate(t0, t0+d_dt_macro, (*d_delayed_production_L)(i, k), (*d_delayed_production_R)(i, k), t, false);
        }
      }
    }
  }

  else if (d_projection_interpolate)
  {
    std::cout << "t= " << t << "\n";
    int lower = 0;
    int upper = 0;

    for (int i=0; i<d_I; i++)
    {
      if (t_interp[i] <= t && t <= t_interp[i+1]+1E-6 )
      {
        lower = i;
        upper = i+1;
        break;
      }
    }
    //
    if (t - t_interp[d_I-1] < 0)
    {
      double t1 = t_interp[lower];
      double t2 = t_interp[upper];

      for (int i=0; i<d_rf; i++)
      {
        for (int j=0; j<d_rf; j++)
        {
          int c = i*d_rf + j;
          (*d_Lr)(j, i) = interpolate(t1, t2, mgsr[c][lower], mgsr[c][upper], t, true);
          if (d_equation =="dd") (*d_US)(j, i) = interpolate(t1, t2, Sr[c][lower], Sr[c][upper], t, true);
        }
      }

      if (d_equation =="dd")
      {
        for (int k=0; k<d_rc; k++)
        {
          for (int i=0; i<d_rf; i++)
          {
            int c = k*d_rf + i;
            (*d_delayed_production)(i, k) = interpolate(t1, t2, Src[c][lower], Src[c][upper], t, true);
          }
        }
      }
    }

    else
    {
      for (int i=0; i<d_rf; i++)
	    {
	      for (int j=0; j<d_rf; j++)
	      {
	        int c = i*d_rf + j;
	        (*d_Lr)(j, i) = mgsr[c][d_I-1];
	        if (d_equation =="dd") (*d_US)(j, i) = Sr[c][d_I-1];
	      }
	    }

     if (d_equation =="dd")
     {
       for (int k=0; k<d_rc; k++)
       {
         for (int i=0; i<d_rf; i++)
         {
           int c = k*d_rf + i;
           (*d_delayed_production)(i, k) = Src[c][d_I-1];
         }
       }
     }
   }
 }

 // update the main operator
 for (int i=0; i<d_rf; i++)
 {
   for (int j=0; j<d_rf; j++)
   {
     (*d_A)(i , j) = (*d_Lr)(i , j);
   }
 }
}
//---------------------------------------------------------------------------------//

template <class D>
void TransientSolver<D>::DEIM_online()
{
  d_solver_deim->solve(*d_b_deim, *d_x_deim);

  double v;
  for (int i=0; i<d_rf; i++)
  {
    for (int j=0; j<d_rf; j++)
    {
      v = 0.0;
      for (int d=0; d<r_deim; d++)
      {
        v += (*d_x_deim)[d]*(*M_L[d])(i, j);
      }
      (*d_A)(i, j) = v;
    }
  }
}

//----------------------------------------------------------------------------//

template <class D>
void TransientSolver<D>::
set_multiphysics(SP_multiphysics ic,
                 multiphysics_pointer update_multiphysics_rhs,
				 SP_matrix U_multiphysics,
                 void* multiphysics_data)
{
  int d_order= 1;
  // Preconditions
  Require(ic);
  Require(update_multiphysics_rhs);

  d_multiphysics            = ic;
  d_update_multiphysics_rhs = update_multiphysics_rhs;
  d_multiphysics_data       = multiphysics_data;

  // Create previous physics states
  d_vec_multiphysics.resize(d_order);
  d_multiphysics_0 = std::make_shared<MultiPhysics>(*ic);

  d_T = std::make_shared<callow::MatrixDense>(U_multiphysics->number_columns(), d_number_steps+1);

  for (int i = 0; i < d_order; ++i)
  {
    d_vec_multiphysics[i] = std::make_shared<MultiPhysics>(*ic);
  }

  /// UT Sigma_f U1
  for ( int g=0; g<d_number_groups; g++)
  {
    SP_matrix TF;
    int r1 =  d_rf/d_number_groups;
    int r2 = U_multiphysics->number_columns();
	TF = std::make_shared<callow::MatrixDense>(r2, r1);

	for (int i=0; i<r1; i++)
	{
	  for (int j=0; j<r2; j++)
	  {
		  double v = 0.0;
      for (int cell=0; cell<d_num_cells; cell++)
      {
        v += (*U_multiphysics)(cell, j)*(*d_flux_basis)(cell+g*d_num_cells, i+g*r1)*d_material->sigma_f(cell, g);
      }

      TF->insert(j, i, v);
	  }
	}

	Temp_State_basis.push_back(TF);
  }

  multiphysics_basis = U_multiphysics;
 }

//----------------------------------------------------------------------------//

template <class D>
void TransientSolver<D>::
update_multiphysics(const double t, const double dt, const int order,  vec_matrix Temp_State_basis)
{
  // Update the right hand side.  The result is placed into
  // the working vector d_multiphysics
  // for now, I will pass the fluxes but later it has to be only the coefficients.
  d_update_multiphysics_rhs(d_multiphysics_data, d_sol_r, t, dt, Temp_State_basis);
  // Loop through and compute
  //  y(n+1) = (1/a0) * ( dt*rhs + sum of bdf terms )
  for (size_t i = 0; i < d_multiphysics->number_variables(); ++i)
  {
    // Reference to P(n+1)
    MultiPhysics::vec_dbl &P = d_multiphysics->variable(i);

    for (int j = 0; j < P.size(); ++j)
    {
      double v = dt * P[j];
      for (size_t k = 1; k <= order; ++k)
        v += bdf_coefs[order-1][k] * d_vec_multiphysics[k-1]->variable(i)[j];
      P[j] = v / bdf_coefs[order-1][0];
    } // end element loop

  } // end variable loop

}

//---------------------------------------------------------------------------//
template <class D>
void TransientSolver<D>::set_DEIM(SP_matrix U_deim)
{
  deim_flag = true;
  d_deim_basis = U_deim;
  r_deim = U_deim->number_columns();
}

//---------------------------------------------------------------------------//

template <class D>
void TransientSolver<D>::set_ProjectonInterpolate(const char* Lr_fname, const char* Sr_fname, const char* Src_fname, int I, double I_[])
{

  d_projection_interpolate = true;

  d_I = I;

  t_interp = new double[I];

  mgsr = get_data(Lr_fname, d_rf*d_rf, I);

  Sr = get_data(Sr_fname, d_rf*d_rf, I);

  Src = get_data(Src_fname, d_rf*d_rc, I);

  // need to get the interpolating points
  for (int i=0; i<I; i++)
  {
    t_interp[i] = I_[i];
  }
}

//---------------------------------------------------------------------------//

template <class D>
bool TransientSolver<D>::check_convergence()
{
  double d_residual_norm = 0.0;

  double num = 0.0;
  double dum = 0.0;
  for (size_t i = 0; i < d_rf; ++i)
  {
    num += std::pow((*d_x0)[i] - (*d_sol_r)[i], 2);
    dum += std::pow((*d_sol_r)[i], 2);
  }

  d_residual_norm = std::sqrt(num)/std::sqrt(dum);
  std::cout << " res= " << d_residual_norm << "\n";

  if (d_residual_norm < d_tolerance)
    return true;
  return false;

}



template <class D>
void TransientSolver<D>::update_right_operators(double t)
{
  update_multiphysics(t+d_dt_macro, d_dt_macro, 1, Temp_State_basis);

  d_material->update(t+d_dt_macro, d_dt, 1, true);

  Refresh_Operator();

  for (int i=0; i<d_rf; i++)
  {
    for (int j=0; j<d_rf; j++)
    {
      (*d_L_R)(i, j) = (*d_Lr)(i, j);
    }
  }

  if (d_equation == "dd")
  {
    for (int i=0; i<d_rf; i++)
    {
      for (int j=0; j<d_rf; j++)
      {
        (*d_US_R)(i, j) = (*d_US)(i, j);
      }
   }

   for (int k=0; k<d_rc; k++)
   {
    for (int i=0; i<d_rf; i++)
    {
      (*d_delayed_production_R)(i, k) = (*d_delayed_production)(i, k);
    }
  }
 }
}

template <class D>
void TransientSolver<D>::update_left_operators(double t)
{
  t0 = t;
  std::cout << "macro at " << t << "\n";
  d_material->update(t, d_dt, 1, true);
  Refresh_Operator();

  for (int i=0; i<d_rf; i++)
  {
    for (int j=0; j<d_rf; j++)
    {
      (*d_L_L)(i, j) = (*d_Lr)(i, j);
    }
  }
  if (d_equation == "dd")
  {
    for (int i=0; i<d_rf; i++)
    {
      for (int j=0; j<d_rf; j++)
      {
        (*d_US_L)(i, j) = (*d_US)(i, j);
      }
    }

   for (int k=0; k<d_rc; k++)
   {
     for (int i=0; i<d_rf; i++)
     {
        (*d_delayed_production_L)(i, k) = (*d_delayed_production)(i, k);
      }
    }
  }
}
//---------------------------------------------------------------------------------//
//----------------------------------------------------------------------------//
// EXPLICIT INSTANTIATIONS
//----------------------------------------------------------------------------//

SOLVERS_INSTANTIATE_EXPORT(TransientSolver<_1D>)
SOLVERS_INSTANTIATE_EXPORT(TransientSolver<_2D>)
SOLVERS_INSTANTIATE_EXPORT(TransientSolver<_3D>)
