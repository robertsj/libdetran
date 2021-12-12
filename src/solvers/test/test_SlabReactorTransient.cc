/*
 * test_SlabReactorTransientTransient.cc
 *
 *  Created on: Oct 17, 2021
 *  Author: rabab
 */

#define TEST_LIST  \
    FUNC(test_SlabReactor)\
	FUNC(test_SlabReactor_ROM)\
	FUNC(get_1D_core_projections)


#include "TestDriver.hh"
#include "callow/utils/Initialization.hh"
#include "callow/vector/Vector.hh"
#include "solvers/EigenvalueManager.hh"
#include "solvers/mg/DiffusionLossOperator.hh"
#include "solvers/mg/DiffusionGainOperator.hh"
#include "kinetics/TimeDependentMaterial.hh"
#include "SlabReactor_fixture.hh"
#include "callow/matrix/MatrixDense.hh"
#include "TransientSolver.hh"
#include "ROMBasis.hh"
#include "solvers/rom/ROMSolver.hh"

using namespace detran_test;
using namespace detran;
using namespace detran_material;
using namespace detran_external_source;
using namespace detran_geometry;
using namespace detran_utilities;
using namespace std;
using std::cout;
using std::endl;


typedef callow::MatrixDense::SP_matrix        SP_matrix;
typedef callow::MatrixBase::SP_matrix        SP_matrix_Base;
typedef callow::Vector::SP_vector             SP_vector;
typedef typename Eigensolver<_1D>::Fixed_T          Fixed_T;
typedef typename Fixed_T::SP_manager              SP_mg_solver;
typedef MGSweepOperator<_1D>                        Operator_S;
typedef typename Operator_S::SP_operator          SP_operator;
typedef EnergyDependentEigenLHS<_1D>                LHS_Operator_T;
typedef MGTransportOperator<_1D>                    RHS_Operator_T;
typedef MGTransportSolver<_1D> MGS;

InputDB::SP_input get_input()
{
  InputDB::SP_input inp(new InputDB("1D slab"));
  inp->put<int>("dimension",                      1);
  inp->put<int>("number_groups",                  2);
  inp->put<std::string>("equation",               "dd");
  inp->put<std::string>("bc_west",                "vacuum");
  inp->put<std::string>("bc_east",                "vacuum");
  inp->put<int>("bc_zero_flux",                   0);
  inp->put<double>("ts_final_time",              6);
  inp->put<double>("ts_step_size",                0.001);
  inp->put<int>("ts_max_steps",                   10000);
  inp->put<int>("ts_output",                      0);
  inp->put<int>("ts_monitor_level",               1);
  inp->put<int>("ts_no_extrapolation",            0);
  inp->put<int>("ts_max_iters",             1000);
  inp->put<double>("ts_tolerance",          1.0e-12);
  inp->put<string>("eigen_solver",                "arnoldi");
  inp->put<string>("outer_solver",                 "GMRES");
  inp->put<int>("outer_krylov_group_cutoff",      0);
  inp->put<double>("eigen_solver_tol", 1e-16);
  inp->put<int>("eigen_solver_maxit",  1000);
  inp->put<string>("inner_solver",          "SI");
  inp->put<double>("outer_tolerance",       1e-14);
  inp->put<double>("inner_tolerance",       1e-14);
  inp->put<int>("inner_max_iters",          1e5);

  inp->put<int>("inner_print_level",        0);
  inp->put<int>("outer_print_level",        1);
  //inp->put<string>("pc_type",                            "petsc-pc");
  //inp->put<string>("petsc_pc_type",                      "lu");
  // inner gmres parameters

  InputDB::SP_input db(new InputDB("inner_solver_db"));
  //db->put<double>("linear_solver_atol",                 1e-16);
  //db->put<double>("linear_solver_rtol",                 1e-15);
  db->put<string>("linear_solver_type",                 "petsc");
  db->put<string>("pc_type",                            "ilu0");
  //db->put<string>("petsc_pc_type",                      "ilu");
  db->put<int>("linear_solver_maxit",                   2000);
  db->put<int>("linear_solver_gmres_restart",           30);
  db->put<int>("linear_solver_monitor_level",           0);
  db->put<string>("eigen_solver_type",                  "slepc");
  db->put<double>("eigen_solver_tol",                   1e-15);

   InputDB::SP_input ROM_db(new InputDB("ROM_db"));
  //db->put<double>("linear_solver_atol",                 1e-16);
  //db->put<double>("linear_solver_rtol",                 1e-15);
  db->put<string>("linear_solver_type",                 "petsc");
  db->put<string>("pc_type",                            "petsc-pc");
  db->put<string>("petsc_pc_type",                      "lu");
  db->put<int>("linear_solver_maxit",                   2000);
  db->put<int>("linear_solver_gmres_restart",           30);
  db->put<int>("linear_solver_monitor_level",           0);
  db->put<string>("eigen_solver_type",                  "slepc");
  db->put<double>("eigen_solver_tol",                   1e-15);

  inp->put<InputDB::SP_input>("inner_solver_db",        db);
  inp->put<InputDB::SP_input>("outer_solver_db",        db);
  inp->put<InputDB::SP_input>("eigen_solver_db",        db);
  inp->put<InputDB::SP_input>("rom_solver_db",          ROM_db);
  inp->put<int>("compute_boundary_flux",                1);
  inp->put<int>("linear_solver_maxit",   1000);
  inp->put<int>("linear_solver_monitor_level", 0);
  inp->put<int>("linear_solver_monitor_diverge", 0);
  if (inp->get<std::string>("equation") != "diffusion")
  {
    inp->put<int>("ts_discrete",              0);
    inp->put<int>("store_angular_flux",       0);
  }

return inp;
}


int main(int argc, char *argv[])
{
  callow_initialize(argc, argv);
  RUN(argc, argv);
  callow_finalize();
}

//---------------------------------------------------------------------------//

void test_monitor(void* data, TimeStepper<_1D>* ts, int step, double t,
                  double dt, int it, bool conv)
{
  static double maxp = 0;
  double F = 0;
  TimeStepper<_1D>::vec_int matmap = ts->mesh()->mesh_map("MATERIAL");
  TimeStepper<_1D>::vec_int cmm = ts->mesh()->mesh_map("COARSEMESH");

  vec_dbl &T = ts->multiphysics()->variable(0);

  double T_avg = 0;
  double T_max = 0;
  double V = 0;
  for (int i = 0; i < ts->mesh()->number_cells(); ++i)
  {
    int m = matmap[i];
    F += ts->mesh()->volume(0) *
         (ts->state()->phi(0)[i] * ts->material()->sigma_f(m, 0) +
          ts->state()->phi(1)[i] * ts->material()->sigma_f(m, 1) );
    if (cmm[i] != 4)
    {
      V += ts->mesh()->volume(0);
      T_avg += ts->mesh()->volume(0) * T[i];
      if (T[i] > T_max) T_max = T[i];
    }
  }
  F *= KAPPA / V;
  if (F > maxp && conv) maxp = F;
  T_avg /= 17550.0;

  printf("** %5i  %16.13f  %18.12e  %18.12e  %18.12e  %5i \n", step, t, F, T_avg, T_max, it);
}

//---------------------------------------------------------------------------//


int test_SlabReactor(int argc, char *argv[])
{
  typedef TimeStepper<_1D> TS_1D;
  InputDB::SP_input inp = get_input();
  Mesh1D::SP_mesh mesh = get_mesh(3);

  //-------------------------------------------------------------------------//
  // MATERIAL
  //-------------------------------------------------------------------------//

  bool transport = false;
  if (inp->get<std::string>("equation") != "diffusion") transport = true;
  TS_1D::SP_material mat(new SlabMaterial(mesh, transport, 2));


  //-------------------------------------------------------------------------//
  // STEADY STATE
  //-------------------------------------------------------------------------//

  EigenvalueManager<_1D> manager(inp, mat, mesh);
  manager.solve();
  State::SP_state ic = manager.state();
  mat->set_eigenvalue(ic->eigenvalue());
  mat->update(0, 0, 1, false);

  vec_int matmap = mesh->mesh_map("MATERIAL");

  // Normalize state.
  double F = 0;
  for (int i = 0; i < mesh->number_cells(); ++i)
  {
    int m = matmap[i];
    F += (ic->phi(0)[i]) * mat->sigma_f(m, 0) +
          (ic->phi(1)[i]) * mat->sigma_f(m, 1);
  }

  F *= KAPPA / 50;
  ic->scale(1.0e-6/F);

  printf(" %1.16f", ic->eigenvalue());

  // transient
  TS_1D stepper(inp, mat, mesh, true);
  stepper.set_monitor(test_monitor);

  detran_utilities::SP<SlabMaterial> mat_slab;
  mat_slab = mat;

  stepper.set_multiphysics(mat_slab->physics(),
		                    update_T_rhs,
                             (void *) mat_slab.bp());

  stepper.solve(ic);


return 0;
}

//---------------------------------------------------------------------------//


int test_SlabReactor_ROM(int argc, char *argv[])
{
  typedef TimeStepper<_1D> TS_1D;
  InputDB::SP_input inp = get_input();
  Mesh1D::SP_mesh mesh = get_mesh(3);

  //-------------------------------------------------------------------------//
  // MATERIAL
  //-------------------------------------------------------------------------//

  bool transport = false;
  if (inp->get<std::string>("equation") != "diffusion") transport = true;
  TS_1D::SP_material mat(new SlabMaterial(mesh, transport, 2));

  int r = 10;
  int n = mesh->number_cells();

  const char* temperature_basis;
  const char* flux_basis;
  const char* precursors_basis;
  const char* XS_basis;

  flux_basis = "./../../../source/src/solvers/test/rom_basis/1D_flux_basis_dd";
  precursors_basis = "./../../../source/src/solvers/test/rom_basis/1D_prec_basis_dd";
  XS_basis = "./../../../source/src/solvers/test/rom_basis/1D_core_cross_section_basis_dd";
  temperature_basis = "./../../../source/src/solvers/test/rom_basis/1D_core_temperature_basis_dd";


  SP_matrix basis_T;
  basis_T = new callow::MatrixDense(n, r);
  ROMBasis::GetBasis(temperature_basis, basis_T);

  SP_matrix basis_f;
  basis_f = new callow::MatrixDense(n*2, 2*r);
  ROMBasis::GetBasis(flux_basis, basis_f);

  SP_matrix basis_p;
  basis_p = new callow::MatrixDense(n*8, r);
  ROMBasis::GetBasis(precursors_basis, basis_p);

  SP_matrix basis_XS;
  basis_XS = new callow::MatrixDense(n, r);
  ROMBasis::GetBasis(XS_basis, basis_XS);

  //-------------------------------------------------------------------------//
  // STEADY STATE
  //-------------------------------------------------------------------------//

  EigenvalueManager<_1D> manager(inp, mat, mesh);
  manager.solve();
  State::SP_state ic = manager.state();
  printf("%1.12f", ic->eigenvalue());

  //-------------------------------------------------------------------------//
  // STEADY STATE ROM
  //-------------------------------------------------------------------------//

   ROMSolver<_1D> ROM(inp, mesh, mat);
   SP_vector  ROM_flux;
   ROM_flux = new callow::Vector(2*n, 0.0);
   ROM.Solve( basis_f, ROM_flux);
   double keff_rom = ROM.keff();

   std::cout << keff_rom << "\n";

   printf("%1.12f", keff_rom) ;

  // transient

  detran_utilities::SP<SlabMaterial> mat_slab;

  mat_slab = mat;
  mat_slab->set_ROM(basis_T);
  mat_slab->set_DEIM(basis_XS);

  // error and testing
  callow::Vector phi0_fom(n, 0.0);
  callow::Vector phi1_fom(n, 0.0);

  callow::Vector phi0_rom(n, 0.0);
  callow::Vector phi1_rom(n, 0.0);


  for (int i = 0; i < n; ++i)
  {
    phi0_fom[i] = manager.state()->phi(0)[i];
    phi1_fom[i] = manager.state()->phi(1)[i];
    phi0_rom[i] = (*ROM_flux)[i];
    phi1_rom[i] = (*ROM_flux)[i + n];
  }

  vec_dbl error1 (n, 0);
  vec_dbl error2 (n, 0);

  for (int i = 0; i < n; ++i)
  {
    error1[i] = phi0_fom[i]/phi0_fom.norm() + phi0_rom[i]/phi0_rom.norm();

    error2[i] = phi1_fom[i]/phi1_fom.norm() + phi1_rom[i]/phi1_rom.norm();
  }

  std::cout << "The error in group 1 is " << detran_utilities::norm(error1, "L2") << "\n";
  std::cout << "The error in group 2 is " << detran_utilities::norm(error2, "L2") << "\n";
  std::cout << "The absolute error in the eigenvalue  " << (keff_rom - ic->eigenvalue())*1E5 << "\n";


  ROM_flux->print_matlab("1D_rom_flux0.txt");


  ///

  mat->set_eigenvalue(ic->eigenvalue());
  mat->update(0, 0, 1, false);

  vec_int matmap = mesh->mesh_map("MATERIAL");

  // Normalize state.
  double F = 0;

//  for (int i = 0; i < mesh->number_cells(); ++i)
//  {
//    int m = matmap[i];
//    ic->phi(0)[i] = phi0_rom[i];
//    ic->phi(1)[i] = phi1_rom[i];
//
//    std::cout << i << " " << ic->phi(0)[i] << " " << phi0_rom[i] << "\n";
//
////    F += (ic->phi(0)[i]) * mat->sigma_f(m, 0) +
////		(ic->phi(1)[i]) * mat->sigma_f(m, 1);
//  }

  for (int i = 0; i < mesh->number_cells(); ++i)
  {
    int m = matmap[i];
    F += (ic->phi(0)[i]) * mat->sigma_f(m, 0) +
          (ic->phi(1)[i]) * mat->sigma_f(m, 1);


  }

  ic->scale(1.0/F);

  //-------------------------------------------------------------------------//
  // Transient
  //-------------------------------------------------------------------------//

  bool interpolate = false;

  const char* flux_fname;
  const char* power_fname;

  time_t begin, end;
  time(&begin);
  TransientSolver<_1D> R(inp, mesh, mat, basis_f, basis_p);

  R.set_multiphysics( mat_slab->physics(),
                      update_T_rhs,
  					  basis_T,
                      (void *) mat_slab.bp());


  // Reduced material interpolation

  if (interpolate)
  {
    // files containing the interpolation points
    const char* mgs_projection = "1D_Lr_r=10.txt";
    const char* sweep_projection = "1D_Sr_r=10.txt";
    const char* delayedSweep_projection = "1D_Src_r=10.txt";
    flux_fname = "1D_flux_interpolated.txt";
    power_fname = "1D_power_interpolated.txt";

    int no = 3001;
    double I[3001];
    for (int i = 0; i < 3001; ++i) I[i] = 0.001*i*2;

    R.set_ProjectonInterpolate(mgs_projection, sweep_projection, delayedSweep_projection, no, I);
  }

  else
  {
    flux_fname = "1D_flux_rom.txt";
	power_fname = "1D_power_rom.txt";
  }

  R.Solve(ic);
  time(&end);

  // get solution matrices
  SP_matrix flux;
  flux = R.flux();
  flux->print_matlab(flux_fname);

  SP_vector power;
  power = R.power();
  power->print_matlab(power_fname);

  time_t elapsed = end - begin;
  std::cout << "elapsed = " << elapsed << "\n";
  printf("%1.14f", elapsed);

return 0;
}

//---------------------------------------------------------------------------//


int get_1D_core_projections(int argc, char *argv[])
{
  typedef TimeStepper<_1D> TS_2D;

  InputDB::SP_input inp = get_input();

  int fm = 3;
  TS_2D::SP_mesh mesh = get_mesh(fm);

  bool transport = false;

  if (inp->get<std::string>("equation") != "diffusion") transport = true;
     TS_2D::SP_material mat(new SlabMaterial(mesh, transport, 2));


  detran_utilities::SP<SlabMaterial> mat_slab;
  mat_slab = mat;

  //-------------------------------------------------------------------------//
  // Load basis
  //-------------------------------------------------------------------------//
  const char*  flux_basis = "./../../../source/src/solvers/test/rom_basis/1D_flux_basis_dd";
  const char*  precursors_basis = "./../../../source/src/solvers/test/rom_basis/1D_prec_basis_dd";

  int n = mesh->number_cells();
  int rf = 10;
  int rc = 10;

  SP_matrix basis_f;
  basis_f = new callow::MatrixDense(n*2, 2*rf);
  ROMBasis::GetBasis(flux_basis, basis_f);

  SP_matrix basis_p;
  basis_p = new callow::MatrixDense(n*8, rc);
  ROMBasis::GetBasis(precursors_basis, basis_p);

  //-------------------------------------------------------------------------//
  // Interpolating matrices
  //-------------------------------------------------------------------------//

  int no = 3001;
  double dt = 0.001;

  // load XS snapshots
  double** xs_data = 0;
   xs_data =  new double* [no];

   std::ifstream input("1D_XS_snapshots.txt");
   for (int i = 0; i < no; i++)
   {
	 xs_data[i] = new double[n];
	 for (int j=0; j <n; j++)
	 {
	   input >> xs_data[i][j];
	 }
   }

  //-----------------------------------------------------------------------//

  callow::MatrixDense Lr_data(rf*2*rf*2, no);
  callow::MatrixDense Sr_data(rf*2*rf*2, no);
  callow::MatrixDense D_data(rf*2*rc, no);

  time_t begin, end;
    time(&begin);
  for (int i=0; i<no; i++)
  {
    double t = 2*i*dt;
    // modify the fast cross-section
    mat_slab->set_interpolation(xs_data[i]);

    mat->update(t, dt, 1, true);
	SP_mg_solver mg_solver;
	mg_solver = new FixedSourceManager<_1D>(inp, mat, mesh, true, true);
	mg_solver->setup();
	mg_solver->set_solver();

	typename RHS_Operator_T::SP_operator L;
	MGSolverGMRES<_1D>* mgs =
	dynamic_cast<MGSolverGMRES<_1D>*>(&(*mg_solver->solver()));
	Insist(mgs, "EigenGD requires GMRES for the MG problem to get the operator.");

	SP_matrix_Base dL; //mg transport operator
	SP_matrix_Base dS; // sweep operator

	SP_matrix Dr; //
	SP_matrix Sr;
	SP_matrix Lr;

	Sr = new callow::MatrixDense(rf*2, rf*2);
	Lr = new callow::MatrixDense(rf*2, rf*2);
	Dr = new callow::MatrixDense(rc, rf*2);

	// Transport operator
	L = mgs->get_operator();
	L->sweeper()->set_update_boundary(false);
	dL = L;

	// MGSweep operator
	dS = new Operator_S(mg_solver->state(),
						mg_solver->boundary(),
						mgs->sweeper(),
						mgs->sweepsource(),
						0, false);

	OperatorProjection Projector(1);

	Projector.SetOperators(dL, basis_f);
	Projector.Project(Lr);

	Projector.SetOperators(dS, basis_f);
	Projector.Project(Sr);

	KineticMatrices<_1D> K(inp, mesh, mat, basis_f, basis_p);
	Dr = K.delayed_production(dS);

	Lr_data.insert_col(i, Lr->values());
	Sr_data.insert_col(i, Sr->values());
	D_data.insert_col(i, Dr->values());

	if (i == 0) L->compute_explicit("L0");
	if (i == 1) L->compute_explicit("L1");
	if (i == 2) L->compute_explicit("L2");
  }

  Lr_data.print_matlab("1D_Lr_data_fm_3.txt");
  Sr_data.print_matlab("1D_Sr_data_fm_3.txt");
  D_data.print_matlab("1D_Dr_data_fm_3.txt");

  time(&end);

  time_t elapsed = end - begin;
  std::cout << "elapsed = " << elapsed << "\n";
  printf("%1.14f", elapsed);

 }
