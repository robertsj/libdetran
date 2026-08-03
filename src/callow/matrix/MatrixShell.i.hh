//----------------------------------*-C++-*----------------------------------//
/**
 *  @file  MatrixShell.i.hh
 *  @brief MatrixShell inline member definitions
 *  @note  Copyright (C) 2013 Jeremy Roberts
 */
//---------------------------------------------------------------------------//

#ifndef callow_MATRIXSHELL_I_HH_
#define callow_MATRIXSHELL_I_HH_

namespace callow
{

//---------------------------------------------------------------------------//
inline void MatrixShell::set_operation()
{
#ifdef CALLOW_ENABLE_PETSC
  MatShellSetOperation(d_petsc_matrix, MATOP_MULT,
                       (void(*)(void))shell_multiply_wrapper);
#endif
  d_is_ready = true;
}

//---------------------------------------------------------------------------//
#ifdef CALLOW_ENABLE_PETSC
inline PetscErrorCode shell_multiply_wrapper(Mat A, Vec x, Vec y)
{
  // get the context and cast
  PetscErrorCode ierr;
  void *context;
  ierr = MatShellGetContext(A, &context);
  Assert(!ierr);
  MatrixShell* foo = (MatrixShell*) context;

  PetscInt n_x;
  PetscInt n_y;
  const PetscScalar *x_values;
  PetscScalar *y_values;
  ierr = VecGetSize(x, &n_x);
  if (ierr) return ierr;
  ierr = VecGetSize(y, &n_y);
  if (ierr) return ierr;
  ierr = VecGetArrayRead(x, &x_values);
  if (ierr) return ierr;
  ierr = VecGetArray(y, &y_values);
  if (ierr) return ierr;
  {
    Vector X(static_cast<int>(n_x), const_cast<double*>(x_values));
    Vector Y(static_cast<int>(n_y), y_values);
    foo->multiply(X, Y);
  }
  ierr = VecRestoreArray(y, &y_values);
  if (ierr) return ierr;
  ierr = VecRestoreArrayRead(x, &x_values);
  return ierr;
}
#endif

} // end namespace callow

#endif /* callow_MATRIXSHELL_I_HH_ */

//----------------------------------------------------------------------------//
//              end of MatrixShell.i.hh
//----------------------------------------------------------------------------//
