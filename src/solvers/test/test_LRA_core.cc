//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   test_LRA.cc
 *  @author robertsj
 *  @date   Apr 4, 2012
 *  @brief  Implements the LRA kinetics benchmark
 */
//---------------------------------------------------------------------------//

// LIST OF TEST FUNCTIONS
#define TEST_LIST               \
        FUNC(test_LRA_core)        \
		FUNC(test_LRA_core_ROM) \
		FUNC(get_LRA_core_projections)


#include "TestDriver.hh"
#include "TimeStepper.hh"
#include "Mesh2D.hh"
#include "external_source/ConstantSource.hh"
#include "callow/utils/Initialization.hh"
#include "callow/vector/Vector.hh"
#include "boundary/BoundaryTraits.hh"
#include "boundary/BoundarySN.hh"
#include "kinetics/LinearExternalSource.hh"
#include "kinetics/LinearMaterial.hh"
#include "solvers/EigenvalueManager.hh"
#include "solvers/time/LRA.hh"
#include "TransientSolver.hh"
#include "ROMBasis.hh"
#include "solvers/rom/ROMSolver.hh"
//
//#include "angle/test/quadrature_fixture.hh"
#include "geometry/test/mesh_fixture.hh"
#include "material/test/material_fixture.hh"

//#include "external_source/test/external_source_fixture.hh"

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
typedef typename Eigensolver<_2D>::Fixed_T          Fixed_T;
typedef typename Fixed_T::SP_manager              SP_mg_solver;
typedef MGSweepOperator<_2D>                        Operator_S;
typedef typename Operator_S::SP_operator          SP_operator;
typedef EnergyDependentEigenLHS<_2D>                LHS_Operator_T;
typedef MGTransportOperator<_2D>                    RHS_Operator_T;
typedef MGTransportSolver<_2D> MGS;


int main(int argc, char *argv[])
{
  callow_initialize(argc, argv);
  RUN(argc, argv);
  callow_finalize();
}

//---------------------------------------------------------------------------//
// TEST DEFINITIONS
//---------------------------------------------------------------------------//

//---------------------------------------------------------------------------//
void test_monitor(void* data, TimeStepper<_2D>* ts, int step, double t,
                  double dt, int it, bool conv)
{
  static double maxp = 0;
  double F = 0;
  TimeStepper<_2D>::vec_int matmap = ts->mesh()->mesh_map("MATERIAL");
  TimeStepper<_2D>::vec_int cmm = ts->mesh()->mesh_map("COARSEMESH");

  ts->mesh()->display();
  vec_dbl &T = ts->multiphysics()->variable(0);
  //TimeStepper<_2D>::size_t N = 0;
  double T_avg = 0;
  double T_max = 0;
  double V = 0;
  for (int i = 0; i < ts->mesh()->number_cells(); ++i)
  {
    //printf(" %5i %18.12e \n", i, T[i]);
    int m = matmap[i];
    F += ts->mesh()->volume(0) *
         (ts->state()->phi(0)[i] * ts->material()->sigma_f(m, 0) +
          ts->state()->phi(1)[i] * ts->material()->sigma_f(m, 1) );
    if (cmm[i] != 4)
    {
      std::cout << i << ts->mesh()->volume(0) << "\n";

      V += ts->mesh()->volume(0);
      T_avg += ts->mesh()->volume(0) * T[i];
      if (T[i] > T_max) T_max = T[i];
    }
  }
  F *= detran_user::KAPPA / V;
  if (F > maxp && conv) maxp = F;
  T_avg /= 17550.0;
//  std::cout << " phi0=" << ts->state()->phi(0)[0] << " "
//            << " phi1=" << ts->state()->phi(1)[0] << std::endl;
  printf("** %5i  %16.13f  %18.12e  %18.12e  %18.12e  %5i \n", step, t, F, T_avg, T_max, it);
}

//---------------------------------------------------------------------------//
Mesh2D::SP_mesh get_mesh(Mesh2D::size_t fmm = 1)
{
  Mesh2D::vec_dbl cm(23, 0.0);
  for (int i = 1; i < 23; ++i) cm[i] = cm[i-1] + 15.0;
  Mesh2D::vec_int fm(22, fmm);

  int icmm[]={
   		      4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4,   4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4,
   		      4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4,   4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4,
   			  4 , 4 , 4 , 4 , 2 , 2 , 2 , 2 , 2 , 2 , 2,   2 , 2 , 2 , 2 , 2 , 2 , 2 , 4 , 4 , 4 , 4,
   			  4 , 4 , 4 , 3 , 2 , 2 , 2 , 2 , 2 , 2 , 2,   2 , 2 , 2 , 2 , 2 , 2 , 2 , 3 , 4 , 4 , 4,
   			  4 , 4 , 5 , 5 , 1 , 1 , 0 , 0 , 0 , 0 , 1,   1 , 0 , 0 , 0 , 0 , 1 , 1 , 5 , 5 , 4 , 4,
   			  4 , 4 , 5 , 5 , 1 , 1 , 0 , 0 , 0 , 0 , 1,   1 , 0 , 0 , 0 , 0 , 1 , 1 , 5 , 5 , 4 , 4,
   			  4 , 4 , 2 , 2 , 0 , 0 , 0 , 0 , 0 , 0 , 0,   0 , 0 , 0 , 0 , 0 , 0 , 0 , 2 , 2 , 4 , 4,
   			  4 , 4 , 2 , 2 , 0 , 0 , 0 , 0 , 0 , 0 , 0,   0 , 0 , 0 , 0 , 0 , 0 , 0 , 2 , 2 , 4 , 4,
   			  4 , 4 , 2 , 2 , 0 , 0 , 0 , 0 , 0 , 0 , 0,   0 , 0 , 0 , 0 , 0 , 0 , 0 , 2 , 2 , 4 , 4,
   			  4 , 4 , 2 , 2 , 0 , 0 , 0 , 0 , 0 , 0 , 0,   0 , 0 , 0 , 0 , 0 , 0 , 0 , 2 , 2 , 4 , 4,
   			  4 , 4 , 2 , 2 , 1 , 1 , 0 , 0 , 0 , 0 , 1,   1 , 0 , 0 , 0 , 0 , 1 , 1 , 2 , 2 , 4 , 4,

   		      4 , 4 , 2 , 2 , 1 , 1 , 0 , 0 , 0 , 0 , 1,   1 , 0 , 0 , 0 , 0 , 1 , 1 , 2 , 2 , 4 , 4,
   		      4 , 4 , 2 , 2 , 0 , 0 , 0 , 0 , 0 , 0 , 0,   0 , 0 , 0 , 0 , 0 , 0 , 0 , 2 , 2 , 4 , 4,
   			  4 , 4 , 2 , 2 , 0 , 0 , 0 , 0 , 0 , 0 , 0,   0 , 0 , 0 , 0 , 0 , 0 , 0 , 2 , 2 , 4 , 4,
   			  4 , 4 , 2 , 2 , 0 , 0 , 0 , 0 , 0 , 0 , 0,   0 , 0 , 0 , 0 , 0 , 0 , 0 , 2 , 2 , 4 , 4,
   			  4 , 4 , 2 , 2 , 0 , 0 , 0 , 0 , 0 , 0 , 0,   0 , 0 , 0 , 0 , 0 , 0 , 0 , 2 , 2 , 4 , 4,
   			  4 , 4 , 5 , 5 , 1 , 1 , 0 , 0 , 0 , 0 , 1,   1 , 0 , 0 , 0 , 0 , 1 , 1 , 5 , 5 , 4 , 4,
   			  4 , 4 , 5 , 5 , 1 , 1 , 0 , 0 , 0 , 0 , 1,   1 , 0 , 0 , 0 , 0 , 1 , 1 , 5 , 5 , 4 , 4,
   			  4 , 4 , 4 , 3 , 2 , 2 , 2 , 2 , 2 , 2 , 2,   2 , 2 , 2 , 2 , 2 , 2 , 2 , 3 , 4 , 4 , 4,
   			  4 , 4 , 4 , 4 , 2 , 2 , 2 , 2 , 2 , 2 , 2,   2 , 2 , 2 , 2 , 2 , 2 , 2 , 4 , 4 , 4 , 4,
   			  4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4,   4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4,
   			  4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4,   4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4 , 4,};

  Mesh2D::vec_int cmm(22*22);
  for (int i = 0; i < 22*22; ++i) cmm[i] = icmm[i];

  int ibmm[]={
		      320 , 320 , 320 , 320, 320, 320 , 320, 320, 320, 320, 320, 320, 320, 320, 320, 320, 320, 320, 320 , 320 ,320 ,320 ,
			  320 , 320 , 320 , 320, 320, 320 , 320, 320, 320, 320, 320, 320, 320, 320, 320, 320, 320, 320, 320 , 320 ,320 ,320 ,
			  320 , 320 , 320 , 320, 0  , 1   , 2  , 3  , 4  , 5  , 6  , 7  , 8  , 9  , 10 , 11 , 12 , 13 , 320 , 320 ,320 ,320 ,
			  320 , 320 , 320 , 14 , 15 , 16  , 17,  18,   19,  20,  21,  22,  23,  24,  25,  26,  27,  28,  29, 320, 320, 320,
			  320 , 320 , 30  , 31 , 32 , 33  , 34,  35,   36,  37,  38,  39,  40,  41,  42,  43,  44,  45,  46, 47,  320, 320,
			  320 , 320 , 48  , 49 , 50 , 51  , 52,  53,  54, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 65, 320, 320,
			  320 , 320 , 66  , 67 , 68 , 69  , 70,  71,  72, 73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 320, 320,
			  320 , 320 , 84  , 85 , 86 , 87  , 88,  89,  90, 91, 92, 93, 94, 95, 96, 97, 98, 99,100, 101,320, 320,
			  320 , 320 , 102 ,103 , 104, 105 ,106, 107,  108,109,110,111,112,113,114,115,116,117,118,119, 320, 320,
			  320 , 320 , 120 ,121 , 122, 123 ,124, 125,  126,127,128,129,130,131,132,133,134,135,136,137, 320, 320,
			  320 , 320 , 138 ,139 , 140, 141 ,142, 143,  144,145,146,147,148,149,150,151,152,153,154,155, 320, 320,

			  320 , 320 , 156 ,157 , 158, 159 ,160, 161,  162,163,164,165,166,167,168,169,170,171,172,173, 320, 320,
			  320 , 320 , 174 ,175 , 176, 177 ,178, 179,  180,181,182,183,184,185,186,187,188,189,190,191, 320, 320,
		      320 , 320 , 192 ,193 , 194, 195 ,196, 197,  198,199,200,201,202,203,204,205,206,207,208,209, 320, 320,
			  320 , 320 , 210 ,211 , 212, 213 ,214, 215,  216,217,218,219,220,221,222,223,224,225,226,227, 320, 320,
			  320 , 320 , 228 ,229 , 230, 231 ,232, 233,  234,235,236,237,238,239,240,241,242,243,244,245, 320, 320,
			  320 , 320 , 246 ,247 , 248, 249 ,250, 251,  252,253,254,255,256,257,258,259,260,261,262,263, 320, 320,
			  320 , 320 , 264 ,265 , 266, 267 ,268, 269,  270,271,272,273,274,275,276,277,278,279,280,281,320, 320,

			  320 , 320 , 320, 282 , 283, 284, 285, 286,  287,288,289,290,291,292,293,294,295,296,297,320,320,320,
			  320 , 320 , 320, 320 , 298, 299, 300, 301,  302,303,304,305,306,307,308,309,310,311,320,320,320,320,
			  320 , 320 , 320, 320 , 320, 320 ,320, 320,  320,320,320,320,320,320,320,320,320,320,320,320,320,320,
			  320 , 320 , 320, 320 , 320, 320 ,320, 320,  320,320,320,320,320,320,320,320,320,320,320,320,320,320
              };

  Mesh2D::vec_int bmm(22*22);
  for (int i = 0; i < 22*22; ++i) bmm[i] = ibmm[i];

  Mesh2D::SP_mesh mesh = std::make_shared<Mesh2D>(fm, fm, cm, cm, cmm);
  mesh->add_coarse_mesh_map("ASSEMBLY",    bmm);
  mesh->add_coarse_mesh_map("SUBASSEMBLY", bmm);
  mesh->add_coarse_mesh_map("COARSEMESH",  cmm);

  // fine mesh material map
  Mesh2D::vec_int  mm(mesh->number_cells(), 0);
  for (int i = 0; i < mm.size(); ++i)
    mm[i]  = i;
  mesh->add_mesh_map("MATERIAL", mm);
  return mesh;
}


//---------------------------------------------------------------------------//
InputDB::SP_input get_input()

{

  typedef TimeStepper<_2D> TS_2D;
  typedef std::string str;
  //-------------------------------------------------------------------------//
  // INPUT
  //-------------------------------------------------------------------------//


  InputDB::SP_input inp(new InputDB("LRA benchmark"));
	inp->put<int>("dimension",                2);
	inp->put<int>("number_groups",            2);
	inp->put<std::string>("equation",         "dd");
	inp->put<std::string>("bc_west",          "vacuum");
	inp->put<std::string>("bc_east",          "vacuum");
	inp->put<std::string>("bc_south",         "vacuum");
	inp->put<std::string>("bc_north",         "vacuum");
	inp->put<int>("bc_zero_flux",             1);
	inp->put<double>("ts_final_time",         3.00);
	inp->put<double>("ts_step_size",          0.001);
	inp->put<int>("ts_max_steps",             10000000);
	//inp->put<int>("ts_scheme",                TS_2D::BDF3);
	inp->put<int>("ts_output",                0);
	inp->put<int>("ts_monitor_level",         1);
	inp->put<int>("ts_no_extrapolation",      0);
	inp->put<int>("ts_max_iters",             100);
	inp->put<double>("ts_tolerance",          1.0e-8);
	inp->put<string>("eigen_solver",          "arnoldi");
	inp->put<int>("quad_number_polar_octant",      3);
	inp->put<int>("quad_number_azimuth_octant",    3);

	inp->put<string>("outer_solver",          "GMRES");
	inp->put<int>("outer_krylov_group_cutoff",      0);

	inp->put<string>("inner_solver",          "GMRES");
	inp->put<double>("outer_tolerance",       1e-12);
	inp->put<double>("inner_tolerance",       1e-12);
	inp->put<int>("inner_max_iters",          1e5);

	inp->put<int>("inner_print_level",        0);
	inp->put<int>("outer_print_level",        0);
	// inner gmres parameters
	InputDB::SP_input db(new InputDB("inner_solver_db"));
	db->put<double>("linear_solver_atol",                 1e-9);
	db->put<double>("linear_solver_rtol",                 1e-9);
	db->put<string>("linear_solver_type",                 "gmres");
	db->put<string>("pc_type",                            "petsc_pc");
	db->put<string>("petsc_pc_type",                      "lu");
	db->put<int>("linear_solver_maxit",                   2000);
	db->put<int>("linear_solver_gmres_restart",           30);
	db->put<int>("linear_solver_monitor_level",           0);
	db->put<string>("eigen_solver_type",                  "slepc");
	db->put<double>("eigen_solver_tol",                   1e-9);
	inp->put<InputDB::SP_input>("inner_solver_db",        db);
	inp->put<InputDB::SP_input>("outer_solver_db",        db);
	inp->put<InputDB::SP_input>("eigen_solver_db",        db);
	inp->put<int>("compute_boundary_flux",                1);
	if (inp->get<std::string>("equation") != "diffusion")
	{
	  inp->put<int>("ts_discrete",              0);
	  inp->put<int>("store_angular_flux",       0);
	}

  return inp;

}

//---------------------------------------------------------------------------//
int test_LRA_core(int argc, char *argv[])
{

  typedef TimeStepper<_2D> TS_2D;
  typedef callow::MatrixDense::SP_matrix            SP_matrix;
  typedef callow::Vector::SP_vector                 SP_vector;
   InputDB::SP_input inp = get_input();
  //-------------------------------------------------------------------------//
  // MESH
  //-------------------------------------------------------------------------//

  TS_2D::SP_mesh mesh = get_mesh(2);

  mesh->display();

  //-------------------------------------------------------------------------//
  // MATERIAL
  //-------------------------------------------------------------------------//

  bool transport = false;
//  const char* temperature_basis = "./../../../source/src/solvers/test/rom_basis/lra_temperature_basis";
//  SP_matrix basis_T;
//  basis_T = new callow::MatrixDense(484, 10);
//  ROMBasis::GetBasis(temperature_basis, basis_T);
  if (inp->get<std::string>("equation") != "diffusion") transport = true;
  TS_2D::SP_material mat(new detran_user::LRA(mesh, transport, false));


  //-------------------------------------------------------------------------//
  // STEADY STATE
  //-------------------------------------------------------------------------//

  EigenvalueManager<_2D> manager(inp, mat, mesh);
  manager.solve();

  State::SP_state ic = manager.state();
  mat->set_eigenvalue(ic->eigenvalue());

  mat->update(0, 0, 1, false);

  // Normalize state.
  double F = 0;
  TS_2D::vec_int matmap = mesh->mesh_map("MATERIAL");
  for (int i = 0; i < mesh->number_cells(); ++i)
  {
    int m = matmap[i];
    F += mesh->volume(0) *
         (ic->phi(0)[i] * mat->sigma_f(m, 0) +
          ic->phi(1)[i] * mat->sigma_f(m, 1));
  }
  F *= detran_user::KAPPA / 17550.0;
  ic->scale(1.0e-6/F);


//
  //-------------------------------------------------------------------------//
  // TIME STEPPER
  //-------------------------------------------------------------------------//

  time_t begin, end;
  time(&begin);
  TS_2D stepper(inp, mat, mesh, true);
  stepper.set_monitor(test_monitor);
  std::shared_ptr<detran_user::LRA> mat_lra;
  mat_lra = std::dynamic_pointer_cast<detran_user::LRA>(mat);

  stepper.set_multiphysics(mat_lra->physics(),
                           detran_user::update_T_rhs<_2D>,
                           (void *) mat_lra.get());

  stepper.solve(ic);

  printf(" %20.16f %20.16f ", ic->phi(0)[0], ic->phi(0)[1]);
  std::cout << std::endl;

  State::SP_state final = stepper.state();

  printf(" %20.16f %20.16f ", final->phi(0)[0], final->phi(0)[1]);
  std::cout << std::endl;

  return 0;

}

//---------------------------------------------------------------------------//

int test_LRA_core_ROM(int argc, char *argv[])
{
  typedef TimeStepper<_2D> TS_2D;
  typedef callow::MatrixDense::SP_matrix            SP_matrix;
  typedef callow::Vector::SP_vector                 SP_vector;



   InputDB::SP_input inp = get_input();
   //inp->put("greedy", true);
  //-------------------------------------------------------------------------//
  // MESH
  //-------------------------------------------------------------------------//

  int fm = 2;
  TS_2D::SP_mesh mesh = get_mesh(fm);

  //-------------------------------------------------------------------------//
  // ROM Basis
  //-------------------------------------------------------------------------//


  const char* temperature_basis;
  const char* flux_basis;
  const char* precursors_basis;
  const char* XS_basis;

  if (fm == 2)
  {
    if (inp->get<std::string>("equation") != "diffusion")
	{
      flux_basis = "./../../../source/src/solvers/test/rom_basis/lra_core_flux_basis_fm_2_r=50_001";
      precursors_basis = "./../../../source/src/solvers/test/rom_basis/lra_core_prec_basis_fm_2_r=30_001";
      XS_basis = "./../../../source/src/solvers/test/rom_basis/lra_core_cross_section_basis_fm_2_r=15_001";
	  temperature_basis = "./../../../source/src/solvers/test/rom_basis/lra_core_temperature_basis_fm_2_r=15_001";
	}

	else
	{
	  flux_basis = "./../../../source/src/solvers/test/rom_basis/lra_core_flux_basis_diff_fm_2_r=50_01";
	  precursors_basis = "./../../../source/src/solvers/test/rom_basis/lra_core_prec_basis_diff_fm_2_r=30_01";
	  XS_basis = "./../../../source/src/solvers/test/rom_basis/lra_core_cross_section_basis_diff_fm_2_r=20_01";
	  temperature_basis = "./../../../source/src/solvers/test/rom_basis/lra_core_temperature_basis_diff_fm_2_r=20_01";
	}
  }

  else if (fm == 4)
  {
  // fm=4
     temperature_basis = "./../../../source/src/solvers/test/rom_basis/lra_temperature_basis_fm=4";
     flux_basis = "./../../../source/src/solvers/test/rom_basis/lra_flux_fom_basis_30_fm=4";
     precursors_basis = "./../../../source/src/solvers/test/rom_basis/lra_precursors_basis_coarse_30_fm=4";
     XS_basis = "./../../../source/src/solvers/test/rom_basis/LRA_cross_section_basis_fm=4";
  }

  else if (fm ==5)
  {
  //fm= 5
      temperature_basis = "./../../../source/src/solvers/test/rom_basis/lra_temperature_basis_fm=5";
      flux_basis = "./../../../source/src/solvers/test/rom_basis/lra_flux_fom_basis_30_fm=5";
      precursors_basis = "./../../../source/src/solvers/test/rom_basis/lra_precursors_basis_30_fm=5";
      XS_basis = "./../../../source/src/solvers/test/rom_basis/LRA_cross_section_basis_fm=5";
  }

  int n = mesh->number_cells();
  int rf = 50;
  int rc = 30;
  int r_deim = 20;
  int r_T = 20;

  SP_matrix basis_T;
  basis_T = std::make_shared<callow::MatrixDense>(n, r_T);
  ROMBasis::GetBasis(temperature_basis, basis_T);

  SP_matrix basis_f;
  basis_f = std::make_shared<callow::MatrixDense>(n*2, 2*rf);
  ROMBasis::GetBasis(flux_basis, basis_f);

  SP_matrix basis_p;
  basis_p = std::make_shared<callow::MatrixDense>(n*2, rc);
  ROMBasis::GetBasis(precursors_basis, basis_p);

  SP_matrix basis_XS;
  basis_XS = std::make_shared<callow::MatrixDense>(n, r_deim);
  ROMBasis::GetBasis(XS_basis, basis_XS);

  //-------------------------------------------------------------------------//
  // MATERIAL
  //-------------------------------------------------------------------------//

  bool transport = false;

  if (inp->get<std::string>("equation") != "diffusion") transport = true;
  TS_2D::SP_material mat(new detran_user::LRA(mesh, transport, false));

  std::shared_ptr<detran_user::LRA> mat_lra;

  mat_lra = std::dynamic_pointer_cast<detran_user::LRA>(mat);
  mat_lra->set_ROM(basis_T);
  mat_lra->set_DEIM(basis_XS);

  //-------------------------------------------------------------------------//
  // STEADY STATE
  //-------------------------------------------------------------------------//

  EigenvalueManager<_2D> manager(inp, mat, mesh);
  manager.solve();
  State::SP_state ic = manager.state();
  mat->set_eigenvalue(ic->eigenvalue());
  mat->update(0, 0, 1, false);

  // Normalize state.
  double F = 0;
  TS_2D::vec_int matmap = mesh->mesh_map("MATERIAL");
  for (int i = 0; i < mesh->number_cells(); ++i)
  {
    int m = matmap[i];
    F += mesh->volume(0) *
         (ic->phi(0)[i] * mat->sigma_f(m, 0) +
          ic->phi(1)[i] * mat->sigma_f(m, 1));
  }
  F *= detran_user::KAPPA / 17550.0;
  ic->scale(1.0e-6/F);

  // STEADY STATE ROM
//  ROMSolver<_2D> ROM(inp, mesh, mat);
//  SP_vector  ROM_flux;
//  ROM_flux = new callow::Vector(2*n, 0.0);
//  ROM.Solve(basis_f, ROM_flux);
//  double keff_rom = ROM.keff();
//
//  printf("%f", keff_rom - ic->eigenvalue());



  //-------------------------------------------------------------------------//
  // TIME STEPPER
  //-------------------------------------------------------------------------//
//
  time_t begin, end;
  time(&begin);

  TransientSolver<_2D> R(inp, mesh, mat, basis_f, basis_p);

  R.set_multiphysics(mat_lra->physics(),
                     detran_user::update_T_rhs<_2D>,
					 basis_T,
                     (void *) mat_lra.get());

  R.Solve(ic);
  time(&end);
  time_t elapsed = end - begin;
  std::cout << "elapsed = " << elapsed << "\n";

  SP_matrix flux;
  flux = R.flux();
  flux->print_matlab("lra_core_flux_rom_dd_001_fm=2_r=50_fine_basis.txt");

  SP_vector power;
  power = R.power();
  power->print_matlab("lra_core_power_rom_dd_001_fm=2_r=50_fine_basis.txt");

  SP_matrix spatial_power;
  spatial_power = R.spatial_power();
  spatial_power->print_matlab("lra_core_spatial_power_rom_dd_001_fm=2_r=50_fine_basis.txt");

  SP_matrix T;
  T = R.Temperature();
  T->print_matlab("lra_core_Temperature_rom_dd_001_fm=2_r=50_fine_basis.txt");

  R.Residual()->print_matlab("LRA_residual.txt");
  return 0;

}

//---------------------------------------------------------------------------//
int get_LRA_core_projections(int argc, char *argv[])
{
  typedef TimeStepper<_2D> TS_2D;
  //  typedef callow::MatrixDense::SP_matrix            SP_matrix;
  //  typedef callow::Vector::SP_vector                 SP_vector;

  InputDB::SP_input inp = get_input();

  int fm = 2;
  TS_2D::SP_mesh mesh = get_mesh(fm);

  bool transport = false;

  if (inp->get<std::string>("equation") != "diffusion") transport = true;
     TS_2D::SP_material mat(new detran_user::LRA(mesh, transport, false));
  //
   std::shared_ptr<detran_user::LRA> mat_lra;
   mat_lra = std::dynamic_pointer_cast<detran_user::LRA>(mat);

   //-------------------------------------------------------------------------//
   // Load basis
   //-------------------------------------------------------------------------//
   const char* flux_basis = "./../../../source/src/solvers/test/rom_basis/lra_core_flux_basis_fm_2_r=50_01";
   const char* precursors_basis = "./../../../source/src/solvers/test/rom_basis/lra_core_prec_basis_fm_2_r=30_01";

   int n = mesh->number_cells();
   int rf = 30;
   int rc = 15;

   SP_matrix basis_f;
   basis_f = std::make_shared<callow::MatrixDense>(n*2, 2*rf);
   ROMBasis::GetBasis(flux_basis, basis_f);

   SP_matrix basis_p;
   basis_p = std::make_shared<callow::MatrixDense>(n*2, rc);
   ROMBasis::GetBasis(precursors_basis, basis_p);


   //-------------------------------------------------------------------------//
   // Interpolating matrices
   //-------------------------------------------------------------------------//

   int no = 1501;
   double dt = 0.001;

   // load XS snapshots
   double** xs_data = 0;
   xs_data =  new double* [no];

   std::ifstream input("XS_snapshots.txt");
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

  for (int i=0; i<no; i++)
  {
    double t = i*2*dt;
    // modify the fast cross-section
    mat_lra->set_interpolation(xs_data[i]);

    mat->update(t, dt, 1, true);
	SP_mg_solver mg_solver;
	mg_solver = std::make_shared<FixedSourceManager<_2D> >(inp, mat, mesh, true, true);
	mg_solver->setup();
	mg_solver->set_solver();

	typename RHS_Operator_T::SP_operator L;
	MGSolverGMRES<_2D>* mgs =
	dynamic_cast<MGSolverGMRES<_2D>*>(&(*mg_solver->solver()));
	Insist(mgs, "EigenGD requires GMRES for the MG problem to get the operator.");

	SP_matrix_Base dL; //mg transport operator
	SP_operator dS; // sweep operator

	SP_matrix Dr; //
	SP_matrix Sr;
	SP_matrix Lr;

	Sr = std::make_shared<callow::MatrixDense>(rf*2, rf*2);
	Lr = std::make_shared<callow::MatrixDense>(rf*2, rf*2);
	Dr = std::make_shared<callow::MatrixDense>(rc, rf*2);

	// Transport operator
	L = mgs->get_operator();
	L->sweeper()->set_update_boundary(false);
	dL = L;

	// MGSweep operator
	dS = std::make_shared<Operator_S>(mg_solver->state(),
						mg_solver->boundary(),
						mgs->sweeper(),
						mgs->sweepsource(),
						0, false);

	OperatorProjection Projector(1);

	Projector.SetOperators(dL, basis_f);
	Projector.Project(Lr);

	Projector.SetOperators(dS, basis_f);
	Projector.Project(Sr);

	KineticMatrices<_2D> K(inp, mesh, mat, basis_f, basis_p);
	Dr = K.delayed_production(dS);

	Lr_data.insert_col(i, Lr->values());
	Sr_data.insert_col(i, Sr->values());
	D_data.insert_col(i, Dr->values());

	if (i == 0) L->compute_explicit("L0");
	if (i == 1) L->compute_explicit("L1");
	if (i == 2) L->compute_explicit("L2");
  }

  Lr_data.print_matlab("LRA_core_Lr_data_fm_2.txt");
  Sr_data.print_matlab("LRA_core_Sr_data_fm_2.txt");
  D_data.print_matlab("LRA_core_Dr_data_fm_2.txt");

 }

//---------------------------------------------------------------------------//
//int test_LRA_DEIM(int argc, char *argv[])
//{
//
//  typedef TimeStepper<_2D> TS_2D;
//  typedef callow::MatrixDense::SP_matrix            SP_matrix;
//  typedef callow::Vector::SP_vector                 SP_vector;
//
//
//
//   InputDB::SP_input inp = get_input();
//  //-------------------------------------------------------------------------//
//  // MESH
//  //-------------------------------------------------------------------------//
//
//
//  int fm = 2;
//  int nnz_diffusion;
//  const char* temperature_basis;
//  const char* flux_basis;
//  const char* precursors_basis;
//  const char* XS_basis;
//  const char* deim_basis;
//
//  TS_2D::SP_mesh mesh = get_mesh(fm);
//
//  //-------------------------------------------------------------------------//
//  // ROM_DEIM basis
//  //-------------------------------------------------------------------------//
//
//   if (fm == 5)
//   {
//     //fm= 5
//    temperature_basis = "./../../../source/src/solvers/test/rom_basis/lra_temperature_basis_fm=5";
//    flux_basis = "./../../../source/src/solvers/test/rom_basis/lra_flux_fom_basis_30_fm=5";
//    precursors_basis = "./../../../source/src/solvers/test/rom_basis/lra_precursors_basis_30_fm=5";
//    XS_basis = "./../../../source/src/solvers/test/rom_basis/LRA_cross_section_basis_fm=5";
//    deim_basis = "./../../../source/src/solvers/test/rom_basis/LRA_deim_basis_001_fm=5_r=15";
//
//   nnz_diffusion = 32835;
//
//   }
//   else if (fm == 4)
//   {
//      // fm=4
//      temperature_basis = "./../../../source/src/solvers/test/rom_basis/lra_temperature_basis_fm=4";
//      flux_basis = "./../../../source/src/solvers/test/rom_basis/lra_flux_fom_basis_30_fm=4";
//      precursors_basis = "./../../../source/src/solvers/test/rom_basis/lra_precursors_basis_coarse_30_fm=4";
//       XS_basis = "./../../../source/src/solvers/test/rom_basis/LRA_cross_section_basis_fm=4";
//       deim_basis = "./../../../source/src/solvers/test/rom_basis/LRA_deim_basis_001_fm=4_r=15";
//
//      nnz_diffusion = 20944;
//   }
//
//   else if (fm == 2)
//   {
//      //fm= 2
//      temperature_basis = "./../../../source/src/solvers/test/rom_basis/lra_temperature_basis";
//      flux_basis = "./../../../source/src/solvers/test/rom_basis/lra_flux_fom_basis_30_fm=2";
//      precursors_basis = "./../../../source/src/solvers/test/rom_basis/lra_precursors_basis_30";
//      XS_basis = "./../../../source/src/solvers/test/rom_basis/LRA_cross_section_basis";
//      deim_basis = "./../../../source/src/solvers/test/rom_basis/LRA_deim_basis_001_fm=2_r=15";
//
//      nnz_diffusion = 5148;
//   }
////
//  int n = (fm*11)*(fm*11);
//  int rc = 30;
//  int rf = 30;
//
//  //int n = 484;  //fm=2;
//  //int n = 1936;  //fm=4;
//  //int n =  3025;
//  int r_deim = 15;
//
//  // int nnz_diffusion = 5148;  //fm= 2
//  //int nnz_diffusion = 20944;  //fm = 4;
//  //int nnz_diffusion = 32835; //fm = 5;
//
//  SP_matrix basis_T;
//  basis_T = new callow::MatrixDense(n, 10);
//  ROMBasis::GetBasis(temperature_basis, basis_T);
//
//  SP_matrix basis_f;
//  basis_f = new callow::MatrixDense(n*2, 2*rf);
//  ROMBasis::GetBasis(flux_basis, basis_f);
//
//  SP_matrix basis_p;
//  basis_p = new callow::MatrixDense(n*2, rc);
//  ROMBasis::GetBasis(precursors_basis, basis_p);
//
//  SP_matrix basis_XS;
//  basis_XS = new callow::MatrixDense(n, 10);
//  ROMBasis::GetBasis(XS_basis, basis_XS);
//
//
//  SP_matrix basis_deim;
//  basis_deim = new callow::MatrixDense(nnz_diffusion, r_deim);
//  ROMBasis::GetBasis(deim_basis, basis_deim);
//
//
//  //-------------------------------------------------------------------------//
//  // MATERIAL
//  //-------------------------------------------------------------------------//
//
//  bool transport = false;
//
//  if (inp->get<std::string>("equation") != "diffusion") transport = true;
//  TS_2D::SP_material mat(new detran_user::LRA(mesh, transport, false));
//
//  detran_utilities::SP<detran_user::LRA> mat_lra;
//
//  mat_lra = mat;
//  mat_lra->set_ROM(basis_T);
//  mat_lra->set_DEIM(basis_XS);
//
//  //-------------------------------------------------------------------------//
//  // STEADY STATE
//  //-------------------------------------------------------------------------//
//
//  EigenvalueManager<_2D> manager(inp, mat, mesh);
//  manager.solve();
//  State::SP_state ic = manager.state();
//  mat->set_eigenvalue(ic->eigenvalue());
//  mat->update(0, 0, 1, false);
//
//  // Normalize state.
//  double F = 0;
//  TS_2D::vec_int matmap = mesh->mesh_map("MATERIAL");
//  for (int i = 0; i < mesh->number_cells(); ++i)
//  {
//    int m = matmap[i];
//    F += mesh->volume(0) *
//         (ic->phi(0)[i] * mat->sigma_f(m, 0) +
//          ic->phi(1)[i] * mat->sigma_f(m, 1));
//  }
//  F *= detran_user::KAPPA / 17550.0;
//  ic->scale(1.0e-6/F);
//
//  //-------------------------------------------------------------------------//
//  // TIME STEPPER
//  //-------------------------------------------------------------------------//
//
//  time_t begin, end;
//  time(&begin);
//  TransientSolver<_1D> R(inp, mesh, mat, basis_f, basis_p);
//  R.set_DEIM(basis_deim);
//
//  R.set_multiphysics(mat_lra->physics(),
//                     detran_user::update_T_rhs<_2D>,
//					 basis_T,
//                     (void *) mat_lra.bp());
//
//  R.Solve(ic);
//
//  time(&end);
//  time_t elapsed = end - begin;
//  std::cout << "elapsed = " << elapsed << "\n";
//
//  SP_matrix flux;
//  flux = R.flux();
//  //flux->print_matlab("/home/rabab/research/Detran_ROM/LRA/snapshots/fm_2/lra_flux_deim_001_fm=4_rl=15_r_30.txt");
//
//  SP_vector power;
//  power = R.power();
//  power->print_matlab("lra_power_deim_001_fm=4_rl=15_r=30.txt");
//
//  SP_matrix spatial_power;
//  spatial_power = R.spatial_power();
//  //spatial_power->print_matlab("/home/rabab/research/Detran_ROM/LRA/snapshots/fm_2/lra_spatial_power_deim_001_fm=4_rl=15_r=30.txt");
//
//  SP_matrix T;
//  T = R.Temperature();
//  //T->print_matlab("/home/rabab/research/Detran_ROM/LRA/snapshots/fm_2/lra_Temperature_deim_001_fm=4_rl=15_r=30.txt");
//
//
//
//  return 0;
//}
//

