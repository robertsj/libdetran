/*
 * offline_stage.cc
 *
 *  Created on: Jan 1, 2021
 *      Author: rabab
 */

#include "offline_stage.hh"


typedef MatrixDense::SP_matrix                    SP_matrixDense;
typedef std::vector<SP_matrixDense>               vec_matrix;

offline_stage::offline_stage(SP_matrix A, SP_matrixDense Uf, SP_matrixDense UD, unsigned int r)
:
 d_r(r),
 d_operator(std::dynamic_pointer_cast<Matrix>(A)),
 d_n(A->number_columns()),
 d_m(A->number_rows()),
 d_U(UD),
 d_Uf(Uf)

{
  Insist(d_operator, "offline_stage requires an explicit sparse Matrix operator.");
  d_cols = d_operator->columns();
  d_rows = d_operator->rows();
  d_nnz = d_operator->number_nonzeros();
  Ensure(d_nnz == UD->number_rows());
  int d_n = A->number_columns();
  int d_m = A->number_rows();

  DEIM D(d_U, d_r);

  l = D.interpolation_indices();

  //SP_matrix Ur_deim;
  Ur_deim = D.ReducedBasis();
}

vec_matrix offline_stage::Decompositon()
{
  int rank = d_Uf->number_columns();

  Vector y(d_n, 0.0);
  Vector y2(rank, 0.0);

  // convert each vector to matrix and project
  for (int r=0; r< d_r; r++)
  {
    SP_matrixDense Ar;
	Ar = std::make_shared<callow::MatrixDense>(rank, rank);
	// loop over each column of Uf
    for (int rb=0; rb<rank ; rb++)
    {
      int nz = 0;
      for (int i = 0; i < d_m; ++i)
      {
        double temp = 0.0;
        // for all columns
        for (int p = d_rows[i]; p < d_rows[i + 1]; ++p)
        {
          int j = d_operator->columns()[p];

          temp += (*d_Uf)(j, rb )*(*d_U)(nz, r);
          nz += 1;
        }
        y[i] = temp;
      }

     d_Uf->multiply_transpose(y, y2);
     double *y_ = &y2[0];
     Ar->insert_col(rb, y_, 0);
   }
    Aq.push_back(Ar);

  } // columns of U-DEIM

return Aq;
}


void offline_stage::map_indices()
{
  for (int i=0; i < d_r; i++)
  {
    d_target_cols.push_back(d_cols[l[i]]);
    for (int j=0; j < d_m; j++)
    {
      if (d_rows[j] <= l[i] && l[i] < d_rows[j+1])
      {
        d_target_rows.push_back(j);
      }
    }
  }
}
