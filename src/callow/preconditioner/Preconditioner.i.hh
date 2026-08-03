//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  Preconditioner.i.hh
 *  @brief Preconditioner inline member definitions
 *  @note  Copyright (C) 2012-2013 Jeremy Roberts
 */
//----------------------------------------------------------------------------//

#ifndef callow_PRECONDITIONER_I_HH_
#define callow_PRECONDITIONER_I_HH_

namespace callow
{

#ifdef DETRAN_ENABLE_PETSC

//----------------------------------------------------------------------------//
inline void Preconditioner::set_petsc_pc(PC pc)
{
  // save the pc object
  d_petsc_pc = pc;

  PetscErrorCode ierr;
  // set the shell preconditioner
  ierr = PCSetType(pc, PCSHELL);
  // set the PC context
  ierr = PCShellSetContext(d_petsc_pc, this);
  Insist(!ierr, "Error setting shell preconditioner context.");
  // set the PC operator
  ierr = PCShellSetApply(d_petsc_pc, pc_apply_wrapper);
  Insist(!ierr, "Error setting shell preconditioner operator.");
  // set the PC name for good measure
  ierr = PCShellSetName(d_petsc_pc, d_name.c_str());
  Insist(!ierr, "Error within-group preconditioner name.");

  Ensure(!ierr);
}

//----------------------------------------------------------------------------//
inline PetscErrorCode pc_apply_wrapper(PC pc, Vec b, Vec x)
{
  // get the context and cast
  PetscErrorCode ierr;
  void *context;
  ierr = PCShellGetContext(pc, &context);
  if (ierr) return ierr;
  Preconditioner *foo = (Preconditioner *) context;

  // PETSc locks the input vector read-only while invoking shell callbacks.
  PetscInt n_b;
  PetscInt n_x;
  const PetscScalar *b_values;
  PetscScalar *x_values;
  ierr = VecGetSize(b, &n_b);
  if (ierr) return ierr;
  ierr = VecGetSize(x, &n_x);
  if (ierr) return ierr;
  ierr = VecGetArrayRead(b, &b_values);
  if (ierr) return ierr;
  ierr = VecGetArray(x, &x_values);
  if (ierr) return ierr;
  {
    Vector B(static_cast<int>(n_b), const_cast<double*>(b_values));
    Vector X(static_cast<int>(n_x), x_values);
    foo->apply(B, X);
  }
  ierr = VecRestoreArray(x, &x_values);
  if (ierr) return ierr;
  ierr = VecRestoreArrayRead(b, &b_values);
  return ierr;
}

#else

inline void Preconditioner::set_petsc_pc(PC pc){}
inline PetscErrorCode pc_apply_wrapper(PC pc, Vec b, Vec x){return 0;}

#endif

#ifdef DETRAN_ENABLE_SLEPC

//----------------------------------------------------------------------------//
inline void Preconditioner::set_slepc_st(ST st)
{
  std::cout << "SETTING ST WRAPPER!!!" << std::endl;

  // save the pc object
  d_slepc_st = st;

  PetscErrorCode ierr;
  // set the shell preconditioner
  //ierr = STSetType(st, STSHELL);
  // set the PC context
  ierr = STShellSetContext(d_slepc_st, this);
  Insist(!ierr, "Error setting shell spectral transform context.");
  // set the PC operator
  ierr = STShellSetApply(d_slepc_st, st_apply_wrapper);
  Insist(!ierr, "Error setting shell spectral transform operator.");

  Ensure(!ierr);
}

//----------------------------------------------------------------------------//
inline PetscErrorCode st_apply_wrapper(ST st, Vec b, Vec x)
{
  std::cout << "APPLYING ST WRAPPER!!!" << std::endl;
  // get the context and cast
  PetscErrorCode ierr;
  void *context;
  ierr = STShellGetContext(st, &context);
  if (ierr) return ierr;
  Preconditioner *foo = (Preconditioner *) context;

  PetscInt n_b;
  PetscInt n_x;
  const PetscScalar *b_values;
  PetscScalar *x_values;
  ierr = VecGetSize(b, &n_b);
  if (ierr) return ierr;
  ierr = VecGetSize(x, &n_x);
  if (ierr) return ierr;
  ierr = VecGetArrayRead(b, &b_values);
  if (ierr) return ierr;
  ierr = VecGetArray(x, &x_values);
  if (ierr) return ierr;
  {
    Vector B(static_cast<int>(n_b), const_cast<double*>(b_values));
    Vector X(static_cast<int>(n_x), x_values);
    foo->apply(B, X);
  }
  ierr = VecRestoreArray(x, &x_values);
  if (ierr) return ierr;
  ierr = VecRestoreArrayRead(b, &b_values);
  return ierr;
}

#else

inline void Preconditioner::set_slepc_st(ST st){}
inline PetscErrorCode st_apply_wrapper(ST st, Vec b, Vec x){return 0;}

#endif


} // end namespace detran

#endif // callow_PRECONDITIONER_I_HH_

//----------------------------------------------------------------------------//
//              end of file Preconditioner.i.hh
//----------------------------------------------------------------------------//
