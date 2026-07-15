/*
 * DEIM.cc
 *
 *  Created on: Jan 1, 2021
 *      Author: rabab
 */

#include "DEIM.hh"

namespace detran
{

DEIM::DEIM(SP_matrixDense U, int r)
:d_r(r),
 d_U(U),
 d_n(U->number_rows())
{
  db = get_db();

  d_solver = LinearSolverCreator::Create(db);

}


void DEIM::Search()
{
  SP_matrixDense Urm;

  /// make array to store the indices
  d_l = new int[d_r];

  double v[d_n];
  for (int i=0; i<d_n; i++)
  {
    v[i] = (*d_U)(i, 0);
  }

  int l = argMax(v);

  d_l[0] = l;

  double c = (*d_U)(l, 1)/(*d_U)(l, 0);

  for (int i=0; i<d_n; i++)
  {
    v[i] = (*d_U)(i, 1) - c*(*d_U)(i, 0);
  }

  d_l[1]  = argMax(v);

 // now, need linear solver
  for (int i=2; i<d_r; i++)
  {
	d_solver = LinearSolverCreator::Create(db);
	int M = i;

    ///
    Ur = std::make_shared<MatrixDense>(M, M);
    Urm = std::make_shared<MatrixDense>(d_n, M);

    b = std::make_shared<callow::Vector>(M, 0.0);
    x = std::make_shared<callow::Vector>(M, 0.0);

    for (int k=0; k<M; k++)
    {
	  (*b)[k] = (*d_U)(d_l[k], i);
      for (int m=0; m<M; m++)
      {
        (*Ur)(k, m) = (*d_U)(d_l[k], m);
       }
    }

   for (int n=0; n<d_n; n++)
   {
     for (int m=0; m<M; m++)
     {
       (*Urm)(n, m) = (*d_U)(n, m);
     }
   }

   d_solver->set_operators(Ur, db);
   d_solver->solve(*b, *x);

   Vector y(d_n, 0.0);
   Urm->multiply(*x, y);

   for (int ii=0; ii<d_n; ii++)
   {
     v[ii] = (*d_U)(ii, i) - y[ii];
   }

   l = argMax(v);
   d_l[i] = l;
 }

  /// construct the final reduced basis
  Ur = std::make_shared<MatrixDense>(d_r, d_r);
  for (int k=0; k<d_r; k++)
  {
  	for (int m=0; m<d_r; m++)
  	{
  	  (*Ur)(k, m) = (*d_U)(d_l[k], m);
  	}
  }

}

int DEIM::argMax(double v[])
{
  int l = 0;

  double r0 = v[0];

  for (int i=1; i<d_n; i++)
  {
    double r = v[i];
	if (std::abs(r) > std::abs(r0))
	{
	  l = i;
	  r0 = r;
	}
  }
 return l;
}
}
