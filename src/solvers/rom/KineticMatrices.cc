//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  Kinetic_Mat.cc
 *  @brief Kinetic_Mat class definition.
 *  @note  Copyright(C) 2020 Jeremy Roberts
 */
//----------------------------------------------------------------------------//

#include "callow/utils/Initialization.hh"
#include "callow/vector/Vector.hh"
#include "solvers/EigenvalueManager.hh"
#include "solvers/mg/DiffusionLossOperator.hh"
#include "solvers/mg/DiffusionGainOperator.hh"
#include "kinetics/KineticsMaterial.hh"
#include "callow/matrix/MatrixShell.hh"
#include "callow/vector/Vector.hh"
#include "callow/matrix/Matrix.hh"
#include "KineticMatrices.hh"

using namespace detran;
using namespace detran_material;
using namespace detran_geometry;
using namespace detran_utilities;

typedef callow::MatrixDense::SP_matrix       SP_matrix;

template <class D>

KineticMatrices<D>::KineticMatrices(SP_input inp, SP_mesh mesh, SP_material mat, SP_matrix basis_f, SP_matrix basis_p)
:d_input(inp),
 d_mesh(mesh),
 d_mat(mat),
 d_number_precursor_groups(mat->number_precursor_groups()),
 d_rp(basis_p->number_columns()),
 d_rf(basis_f->number_columns()),
 d_basis_f(basis_f),
 d_basis_p(basis_p)
{
  num_cells = mesh->number_cells();
  num_groups = mat->number_groups();


  if (d_input->check("ts_step_size"))
    d_dt = d_input->template get<double>("ts_step_size");
  Assert(d_dt > 0.0);

  d_equation = "diffusion";
  if (d_input->check("equation"))
       d_equation = d_input->template get<std::string>("equation");
  // need to assert the number of rows in the basis is related to the number of cells

//  if (d_equation == "dd")
//  {
//	// get the sweep operator
//	SP_mg_solver mg_solver;
//	mg_solver = new FixedSourceManager<D>(d_input, d_mat, d_mesh);
//
//	mg_solver->setup();
//	mg_solver->set_solver();
//
//	MGSolverGMRES<D>* mgs =
//		dynamic_cast<MGSolverGMRES<D>*>(&(*mg_solver->solver()));
//
//   typedef MGTransportSolver<D> MGS;
//
//   // MGSweep operator
//   d_S = new Operator_S(mg_solver->state(),
//					    mg_solver->boundary(),
//			            mgs->sweeper(),
//			            mgs->sweepsource(),
//			            0, false);
//
//
//  }
}

//----------------------------------------------------------------------------//
template <class D>
SP_matrix KineticMatrices<D>::precursors_decay()
{
  // precursors decay
  SP_matrix P;

  P = std::make_shared<callow::MatrixDense>(d_rp, d_rp);
  double PP[d_rp][d_rp];
  // loop over rows
  for (int r=0; r< d_rp; r++)
  {
    // loop over columns
    for (int c=0; c<d_rp; c++)
    {
      double value = 0.0;
      for (int i=0; i < d_number_precursor_groups; i++)
      {
        double l =  d_mat->lambda(i);
        for (int j=0; j< num_cells ; j++)
        {
          value += (1+d_dt*l)*(*d_basis_p)((i*num_cells)+j, r)*(*d_basis_p)((i*num_cells+j), c);
        }

        P->insert(r, c, value);
      }
    }
  }
 return P;
}

//----------------------------------------------------------------------------//

template <class D>
SP_matrix KineticMatrices<D>::delayed_production(SP_operator S)
{
  int m;
  const vec_int &mat_map = d_mesh->mesh_map("MATERIAL");

  SP_matrix DP;
  DP = std::make_shared<callow::MatrixDense>(d_rf, d_rp);
  int rg = d_rf/d_mat->number_groups();
  callow::MatrixDense D_tmp(d_rf, d_number_precursor_groups*num_cells);

  for (int i=0; i<d_number_precursor_groups; i++)
  {
    double l =  d_mat->lambda(i);
    for (int n=0; n<num_cells; n++)
    {
      callow::Vector v(num_cells*num_groups, 0.0);
      callow::Vector out(num_cells*num_groups, 0.0);
      for (int g=0; g<num_groups; g++)
      {
        m = mat_map[n];
        v[n + g*num_cells] = l*d_mat->chi_d(m, i, g)/(1+d_dt*l);
      }

      S->multiply(v, out);
      callow::Vector out_(d_rf, 0.0);
      d_basis_f->multiply_transpose(out, out_);

      D_tmp.insert_col(n+num_cells*i, &out_[0], 0);
    }
  }
  //matrix-matrix multiplication
  for (int i=0; i<d_rf; i++)
  {
    for (int k=0; k<d_rp; k++)
	{
      double v = 0.0;
      for (int j=0; j<num_cells*d_number_precursor_groups; j++)
      {
        v += D_tmp(i, j)*(*d_basis_p)(j, k);
      }
      DP->insert(i, k, v);
    }
  }

  return DP;

 }

//----------------------------------------------------------------------------//

 template <class D>
  SP_matrix KineticMatrices<D>::delayed_production()
  {
    int m;
	const vec_int &mat_map = d_mesh->mesh_map("MATERIAL");
	int rg = d_rf/d_mat->number_groups();
	SP_matrix DP;
		DP = std::make_shared<callow::MatrixDense>(d_rf, d_rp);
    for (int r=0; r<d_rf; r++)
    {
	  int g = r/rg;
      for (int c=0; c<d_rp; c++)
      {
        double value = 0;
        for (int n=0; n<num_cells; n++)
        {
    	  m = mat_map[n];
          for (int i=0; i<d_number_precursor_groups; i++)
          {
            double l =  d_mat->lambda(i);
            value += (*d_basis_f)(n, r)*l/(1+d_dt*l)*d_mat->chi_d(m, i, g)*(*d_basis_p)((i*num_cells+n), c);
            DP->insert(r, c, value);
         }
       }
     }
   }

 return DP;
}

//----------------------------------------------------------------------------//
template <class D>
SP_matrix KineticMatrices<D>::precursors_production()
{
  int m;
  const vec_int &mat_map = d_mesh->mesh_map("MATERIAL");
  SP_matrix F;
  F = std::make_shared<callow::MatrixDense>(d_rp, d_rf);
  for (int r=0; r<d_rp; r++)
  {
    for (int c=0; c<d_rf; c++)
    {
      double value = 0.0;
      for (int g=0; g<num_groups; g++)
      {
        for (int p=0; p<d_number_precursor_groups; p++)
        {
          for (int n=0; n<num_cells; n++)
          {
            m = mat_map[n];
            value = -(*d_basis_p)(p*num_cells + n, r)*d_mat->beta(m, p)*
            		 d_mat->nu_sigma_f(m, g)*d_dt*(*d_basis_f)((n + g*num_cells), c);
            F->insert(r, c, value, 1);
          }
        }
      }
    }
  }
  return F;
}

//----------------------------------------------------------------------------//

SOLVERS_INSTANTIATE_EXPORT(KineticMatrices<_1D>)
SOLVERS_INSTANTIATE_EXPORT(KineticMatrices<_2D>)
SOLVERS_INSTANTIATE_EXPORT(KineticMatrices<_3D>)
