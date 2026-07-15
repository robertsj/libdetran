//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   test_TWIGL.cc
 *  @author robertsj
 *  @date   Apr 4, 2012
 *  @brief  Implements the TWIGL kinetics benchmark
 */
//---------------------------------------------------------------------------//

// LIST OF TEST FUNCTIONS
#define TEST_LIST      \
        FUNC(test_TWIGL_core)\
		FUNC(test_TWIGL_core_ROM)\
		FUNC(get_TWIGL_core_projections)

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
#include "callow/matrix/MatrixDense.hh"
#include "ROMBasis.hh"
#include "TransientSolver.hh"
#include "solvers/rom/ROMSolver.hh"
#include <time.h>
#include <string>
using namespace std;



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
typedef DiffusionLossOperator::SP_lossoperator    SP_lossoperator;





typedef TimeStepper<_2D> TS_2D;

int fm = 4;
int main(int argc, char *argv[])
{
  callow_initialize(argc, argv);
  RUN(argc, argv);
  callow_finalize();
}

//---------------------------------------------------------------------------//
// TEST DEFINITIONS
//---------------------------------------------------------------------------//
void test_monitor(void* data, TimeStepper<_2D>* ts, int step, double t,
                  double dt, int it, bool conv)
{
  double F = 0;
  TimeStepper<_2D>::vec_int matmap = ts->mesh()->mesh_map("MATERIAL");
  for (int i = 0; i < ts->mesh()->number_cells(); ++i)
  {
    int m = matmap[i];
    F += ts->state()->phi(0)[i] * ts->material()->sigma_f(m, 0) +
         ts->state()->phi(1)[i] * ts->material()->sigma_f(m, 1);
  }

}

//---------------------------------------------------------------------------//
class TWIGLMaterial: public TimeDependentMaterial
{
public:
  typedef TimeDependentMaterial Base;
  TWIGLMaterial(int perturbation = 0, bool transport = false)
    : Base(3, 2, 1, "TWIGLMaterial")
    , d_perturbation(perturbation)
    , d_transport(transport)
  {
    update_material = true;
    update_impl();
  }
  // Update the materials.
  void update_impl()
  {
    double t = time();

    if (d_transport)
    {
      double s_a[3][2] = {{0.01, 0.15}, {0.01, 0.15}, {0.008, 0.05}};
      double s_t[3][2] = {{0.2481, 0.9833}, {0.2481, 0.9833}, {0.2644, 0.7167}};
      double s_f[3][2] = {{0.007, 0.2}, {0.007, 0.2}, {0.003, 0.06}};
      double s_s[3][2][2] =  {  {{0.2281, 0.0000},
    	    	                 {0.0100, 0.8333}},
    			        {{0.2281, 0.0000},
    				 {0.0100, 0.8333}},
    				{{0.2464, 0.0000},
    				 {0.0100, 0.6667}} };
      for (int m = 0; m < 3; ++m)
      {
    	set_chi(m, 0, 1.0);
    	set_chi(m, 1, 0.0);
    	set_chi_d(m, 0, 0, 1.0);
    	set_chi_d(m, 0, 1, 0.0);
    	for (int g = 0; g < 2; ++g)
    	{
    	  set_sigma_t(m, g, s_t[m][g]);
    	  set_sigma_f(m, g, s_f[m][g]);
    	  set_nu(m, g, 1.0);
    	  for (int gp = 0; gp < 2; ++gp)
    	  {
    	    set_sigma_s(m, g, gp, s_s[m][g][gp]);
    	  }
    	}
      }
      set_lambda(0,        0.08);
      set_beta(0,          0.0075);
      set_velocity(0,      1.0e7);
      set_velocity(1,      2.0e5);
      if (d_perturbation == 1)
      {
        double st;
        if (t < 0.1)
          st = s_t[0][1];
        else if (t >= 0.1 && t < 0.3)
        {
          update_material = true;
          st = s_t[0][1]*(0.3-t)/0.2 + (s_t[0][1]-0.0035)*(t-0.1)/0.2;
        }
        else
        {
          update_material = false;
          st = s_t[0][1]-0.0035;
        }
        set_sigma_t(0, 1, st);
      }
      else
      {
        if (t >= 0.1)
        set_sigma_t(0, 1, s_t[0][1]-0.0035);
      }
      compute_sigma_a();
      compute_diff_coef();
      finalize();
    }
    else
    {
        int m = 0;
        set_diff_coef(m, 0,  1.400);
        set_diff_coef(m, 1,  0.400);
        double sa = 0.150;
        if (d_perturbation == 1) // RAMP
        {
          if (t >= 0.1 && t < 0.3+d_dt)
          {
            update_material = true;
            sa = 0.150 * (1.0 - 0.11667 * (t - 0.1));
          }

          else if (t > 0.3+d_dt)
          {
           update_material = false;
           sa = 0.150 * 0.976666;
          }

        }
        else if (d_perturbation == 2) // STEP
        {
          if (t >= 0.1)
            sa = 0.150 - 0.0035;
        }
        if (d_transport)
        {
          set_sigma_t(m, 0,    1/(3*1.4));
          set_sigma_t(m, 1,    1/(3*0.4));
          set_sigma_s(m, 0, 0, 1/(3*1.4) - 0.01 - 0.01);
          set_sigma_s(m, 1, 1, 1/(3*0.4) - sa);
        }
        else
        {
          set_sigma_t(m, 0,    0.010 + 0.010);
          set_sigma_t(m, 1,    sa);
        }
        set_sigma_s(m, 1, 0, 0.010);
        set_sigma_f(m, 0,    0.007);
        set_sigma_f(m, 1,    0.200);
        set_nu(m, 0,         1.0);
        set_nu(m, 1,         1.0);
        set_chi(m, 0,        1.000);
        //
        m = 1;
        set_diff_coef(m, 0,  1.400);
        set_diff_coef(m, 1,  0.400);
        if (d_transport)
        {
          set_sigma_t(m, 0,    1/(3*1.4));
          set_sigma_t(m, 1,    1/(3*0.4));
          set_sigma_s(m, 0, 0, 1/(3*1.4) - 0.01 - 0.01);
          set_sigma_s(m, 1, 1, 1/(3*0.4) - 0.150);
        }
        else
        {
          set_sigma_t(m, 0,    0.010 + 0.010);
          set_sigma_t(m, 1,    0.150);
        }
        set_sigma_s(m, 1, 0, 0.010);
        set_sigma_f(m, 0,    0.007);
        set_sigma_f(m, 1,    0.200);
        set_nu(m, 0,         1.0);
        set_nu(m, 1,         1.0);
        set_chi(m, 0,        1.000);
        //
        m = 2;
        set_diff_coef(m, 0,  1.300);
        set_diff_coef(m, 1,  0.500);
        if (d_transport)
        {
          set_sigma_t(m, 0,    1/(3*1.3));
          set_sigma_t(m, 1,    1/(3*0.5));
          set_sigma_s(m, 0, 0, 1/(3*1.3) - 0.008 - 0.01);
          set_sigma_s(m, 1, 1, 1/(3*0.5) - 0.050);
        }
        else
        {
          set_sigma_t(m, 0,    0.008 + 0.01);
          set_sigma_t(m, 1,    0.050);
        }
        set_sigma_s(m, 1, 0, 0.010);
        set_sigma_f(m, 0,    0.003);
        set_sigma_f(m, 1,    0.060);
        set_nu(m, 0,         1.0);
        set_nu(m, 1,         1.0);
        set_chi(m, 0,        1.000);
        // kinetics
        set_lambda(0,        0.08);
        set_beta(0,          0.0075);
        set_velocity(0,      1.0e7);
        set_velocity(1,      2.0e5);
        // delayed chi(m, i, g, v)
        set_chi_d(0, 0, 0,    1.00000);
        set_chi_d(1, 0, 0,    1.00000);
        set_chi_d(2, 0, 0,    1.00000);
        //
        finalize();
    }

  }

private:
  /// 0-steady, 1-ramp, 2-step
  int d_perturbation;
  /// Flag for transport
  bool d_transport;
};

//---------------------------------------------------------------------------//
Mesh2D::SP_mesh get_mesh(Mesh2D::size_t fmm = 1)
{
  if (1)
  {
    Mesh2D::vec_dbl cm(7);
    cm[0] =  0.0;
    cm[1] = 24.0;
    cm[2] = 56.0;
    cm[3] = 80.0;
    cm[4] = 80+24;
    cm[5] = 80+56;
    cm[6] = 80+80;
    Mesh2D::vec_int fm(6);
    fm[0] = fmm * 3;
    fm[1] = fmm * 4;
    fm[2] = fmm * 3;
    fm[3] = fmm * 3;
    fm[4] = fmm * 4;
    fm[5] = fmm * 3;
    Mesh2D::vec_int mt(36);

    mt[0] = 2; mt[1] = 2; mt[2] = 2; mt[3] = 2; mt[4] = 2; mt[5] = 2;
    mt[6] = 2; mt[7] = 0; mt[8] = 1; mt[9] = 1; mt[10] = 0; mt[11] = 2;
    mt[12] = 2; mt[13] = 1; mt[14] = 2; mt[15] = 2; mt[16] = 1; mt[17] = 2;

    mt[18] = 2; mt[19] = 1; mt[20] = 2; mt[21] = 2; mt[22] = 1; mt[23] = 2;
    mt[24] = 2; mt[25] = 0; mt[26] = 1; mt[27] = 1; mt[28] = 0; mt[29] = 2;
    mt[30] = 2; mt[31] = 2; mt[32] = 2; mt[33] = 2; mt[34] = 2; mt[35] = 2;

    Mesh2D::SP_mesh mesh = std::make_shared<Mesh2D>(fm, fm, cm, cm, mt);
    return mesh;
  }
  else
  { // debugging homogeneous problem
    Mesh2D::vec_dbl cm(2);
    cm[1] = 5.0;
    Mesh2D::vec_int fm(1);
    fm[0] = 3;
    Mesh2D::vec_int mt(1);
    mt[0] = 0;
    Mesh2D::SP_mesh mesh = std::make_shared<Mesh2D>(fm, fm, cm, cm, mt);
    return mesh;
  }
}

//---------------------------------------------------------------------------//
InputDB::SP_input get_input()
{
  InputDB::SP_input inp(new InputDB("TWIGL benchmark"));
  inp->put<int>("dimension",                      2);
  inp->put<int>("number_groups",                  2);
  inp->put<std::string>("equation",               "dd");
  inp->put<std::string>("bc_west",                "vacuum");
  inp->put<std::string>("bc_east",                "vacuum");
  inp->put<std::string>("bc_south",               "vacuum");
  inp->put<std::string>("bc_north",               "vacuum");
  inp->put<int>("bc_zero_flux",                   0);
  inp->put<double>("ts_final_time",               0.6);
  inp->put<double>("ts_step_size",                0.001);
  inp->put<double>("ts_step_macro",               0.001);
  inp->put<int>("ts_max_iters",                    1);
  inp->put<int>("ts_max_steps",                   1000);
  //inp->put<int>("ts_scheme",                      TS_2D::IMP);
  inp->put<int>("ts_output",                      0);
  inp->put<int>("ts_monitor_level",               1);
  inp->put<int>("ts_no_extrapolation",            0);
  inp->put<string>("eigen_solver",                "arnoldi");
  inp->put<int>("quad_number_polar_octant",       8);
  inp->put<int>("quad_number_azimuth_octant",     8);

  inp->put<string>("outer_solver",          "GMRES");
  inp->put<int>("outer_krylov_group_cutoff",      0);
  //inp->put<int>("compute_boundary_flux",          1);

  inp->put<string>("inner_solver",          "GMRES");
  inp->put<double>("outer_tolerance",       1e-14);
  inp->put<double>("inner_tolerance",       1e-14);
  inp->put<int>("inner_max_iters",          1e5);

  inp->put<int>("inner_print_level",        0);
  inp->put<int>("outer_print_level",        0);
  inp->put<int>("quad_number_azimuth_octant",   1);
  inp->put<int>("quad_number_polar_octant",     1);

  // inner gmres parameters
  InputDB::SP_input db(new InputDB("inner_solver_db"));
  db->put<double>("linear_solver_atol",                 1e-16);
  db->put<double>("linear_solver_rtol",                 1e-16);
  db->put<string>("linear_solver_type",                 "gmres");
  db->put<string>("pc_type",                            "petsc_pc");
  db->put<string>("petsc_pc_type",                      "lu");
  db->put<int>("linear_solver_maxit",                   1000);
  db->put<int>("linear_solver_gmres_restart",           30);
  db->put<int>("linear_solver_monitor_level",           0);
  db->put<string>("eigen_solver_type",                  "slepc");
  //db->put<double>("eigen_solver_tol",                   1e-15);
  inp->put<InputDB::SP_input>("inner_solver_db",        db);
  inp->put<InputDB::SP_input>("outer_solver_db",        db);
  inp->put<InputDB::SP_input>("eigen_solver_db",        db);
  inp->put<InputDB::SP_input>("rom_solver_db",        db);
  inp->put<InputDB::SP_input>("deim_solver_db",        db);
  inp->put<int>("compute_boundary_flux",                1);

  InputDB::SP_input ROM_db(new InputDB("ROM_db"));
  db->put<double>("linear_solver_atol",                 1e-16);
  db->put<double>("linear_solver_rtol",                 1e-16);
  db->put<string>("linear_solver_type",                 "gmres");
  db->put<string>("pc_type",                            "petsc-pc");
  db->put<string>("petsc_pc_type",                      "lu");
  db->put<int>("linear_solver_maxit",                   2000);
  db->put<int>("linear_solver_gmres_restart",           30);
  db->put<int>("linear_solver_monitor_level",           0);
  db->put<string>("eigen_solver_type",                  "slepc");
  db->put<double>("eigen_solver_tol",                   1e-15);

  if (inp->get<std::string>("equation") != "diffusion")
  {
	inp->put<int>("ts_discrete",              0);
	inp->put<int>("store_angular_flux",       0);
  }

  InputDB::SP_input db_deim(new InputDB("deim_db"));
  db_deim->put<double>("linear_solver_atol",              0.0);
  db_deim->put<double>("linear_solver_rtol",              1e-16);
  db_deim->put<string>("linear_solver_type",              "gmres");
  db_deim->put<string>("petsc_pc_type",                    "lu");
  db_deim->put<int>("linear_solver_maxit",             1000);
  db_deim->put<int>("linear_solver_gmres_restart",     30);
  db_deim->put<int>("linear_solver_monitor_level",     0);
  //db_deim->put<string>("pc_type",                         "petsc_pc");
  inp->put<string>("greedy",                  "greedy");

  inp->put<InputDB::SP_input>("deim_db",   db_deim);
  inp->put<InputDB::SP_input>("rom_solver_db",  db);

  return inp;
}


//---------------------------------------------------------------------------//
int test_TWIGL_core(int argc, char *argv[])
{
  time_t begin, end;
  time(&begin);
  InputDB::SP_input inp =get_input();

  //-------------------------------------------------------------------------//
  // MATERIAL
  //-------------------------------------------------------------------------//

  // Create a TWIGL material with ramp reactivity
  bool transport = false;
  if (inp->get<std::string>("equation") != "diffusion") transport = true;
  TS_2D::SP_material mat(new TWIGLMaterial(1, transport));


  //-------------------------------------------------------------------------//
  // MESH
  //-------------------------------------------------------------------------//

  TS_2D::SP_mesh mesh = get_mesh(fm);


  //-------------------------------------------------------------------------//
  // STEADY STATE
  //-------------------------------------------------------------------------//

  EigenvalueManager<_2D> manager(inp, mat, mesh);
  manager.solve();
  State::SP_state ic = manager.state();
  mat->set_eigenvalue(ic->eigenvalue());
  mat->update(0, 0, 1, false);

  //ic->display();
  //return 0;
  //inp->put<string>("inner_solver",          "GMRES");

  // Normalize state.
  double F = 0;
  TS_2D::vec_int matmap = mesh->mesh_map("MATERIAL");
  for (int i = 0; i < mesh->number_cells(); ++i)
  {
    int m = matmap[i];
    F += ic->phi(0)[i] * mat->sigma_f(m, 0) +
         ic->phi(1)[i] * mat->sigma_f(m, 1);
  }

  ic->scale(1.0/F);

  //-------------------------------------------------------------------------//
  // TIME STEPPER
  //-------------------------------------------------------------------------//


  TS_2D stepper(inp, mat, mesh, true);

  stepper.set_monitor(test_monitor);
  stepper.solve(ic);

  State::SP_state final = stepper.state();

  std::cout << std::endl;

  time(&end);
  time_t elapsed = end - begin;
  std::cout << "elapsed = " << elapsed << "\n";
  printf("%1.14f", elapsed);

  return 0;
}


int test_TWIGL_core_ROM(int argc, char *argv[])
{
  InputDB::SP_input inp =get_input();
  bool transport = false; int perturbation = 1;
  if (inp->get<std::string>("equation") != "diffusion") transport = true;
  TS_2D::SP_material mat(new TWIGLMaterial(perturbation, transport));

  //-------------------------------------------------------------------------//
  // MESH
  //-------------------------------------------------------------------------//

  TS_2D::SP_mesh mesh = get_mesh(fm);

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

  vec_int matmap = mesh->mesh_map("MATERIAL");
  for (int i = 0; i < mesh->number_cells(); ++i)
  {
    int m = matmap[i];
    F += (ic->phi(0)[i]) * mat->sigma_f(m, 0)+
         (ic->phi(1)[i]) * mat->sigma_f(m, 1);
  }


  ic->scale(1.0/F);

  //-------------------------------------------------------------------------//
  // ROM BASIS
  //-------------------------------------------------------------------------//

  const char* flux_basis;
  const char* precursors_basis;

  if (transport)
  {
    flux_basis = "/home/rabab/opt/detran/source/src/solvers/test/rom_basis/twigl_core_flux_basis_fm_4_r=20";
    precursors_basis  = "/home/rabab/opt/detran/source/src/solvers/test/rom_basis/twigl_core_prec_basis_fm_4_r=20";
  }

  else
  {
    flux_basis = "/home/rabab/opt/detran/source/src/solvers/test/rom_basis/twigl_core_flux_diff_basis_r=20";
    precursors_basis  = "/home/rabab/opt/detran/source/src/solvers/test/rom_basis/twigl_core_prec_diff_basis_r=20";
  }

  int r = 20;
  int rc = 20;
  int n = mesh->number_cells();
  SP_matrix basis_f;
  basis_f = std::make_shared<callow::MatrixDense>(n*2, r*2);
  ROMBasis::GetBasis(flux_basis, basis_f);

  SP_matrix basis_p;
  basis_p = std::make_shared<callow::MatrixDense>(n, rc);
  ROMBasis::GetBasis(precursors_basis, basis_p);

/*
  //-------------------------- steady state ROM -----------------//
  ROMSolver<_2D> ROM(inp, mesh, mat);
  SP_vector  ROM_flux;
  ROM_flux = std::make_shared<callow::Vector>(2*n, 0.0);
  ROM.Solve(basis_f, ROM_flux);
  double keff_rom = ROM.keff();

*/

  time_t begin, end;

  time(&begin);

  TransientSolver<_2D> R(inp, mesh, mat, basis_f, basis_p);

  if (perturbation == 1)  // ramp
  {
    int no = 5;
    double I[no]= {0.0, 0.1-0.001, 0.1, 0.2, 0.3};
    if(transport)
    {
      // files containing the interpolation points
      const char* mgs_projection = "Lr_fm_4_r=20.txt";
      char* sweep_projection = "Sr_fm_4_r=20.txt";
      const char* delayedSweep_projection = "Src_fm_4_r=20.txt";
      //R.set_ProjectonInterpolate(mgs_projection, sweep_projection, delayedSweep_projection, no, I);
    }

    else
    {
      const char* mgs_projection = "Lr_fm_4_r=20_diff.txt";
      char* sweep_projection = "Sr_fm_4_r=20.txt";
      const char* delayedSweep_projection = "Src_fm_4_r=20.txt";
      //R.set_ProjectonInterpolate(mgs_projection, sweep_projection, delayedSweep_projection, no, I);
    }

  }

  if (perturbation == 2) //step
  {
    int no = 3;
    double I[no]= {0.0, 0.1-0.001, 0.1};

    if(transport)
    {
      // files containing the interpolation points
      const char* mgs_projection = "Lr_fm_4_r=20_step.txt";
      const char* sweep_projection = "Sr_fm_4_r=20_step.txt";
      const char* delayedSweep_projection = "Src_fm_4_r=20_step.txt";
      //R.set_ProjectonInterpolate(mgs_projection, sweep_projection, delayedSweep_projection, no, I);
    }

    else
    {
      const char* mgs_projection = "Lr_fm_4_r=20_step.txt";
    }
  }


  //R.set_ProjectonInterpolate();
  R.Solve(ic);

  time(&end);

  const char* flux_fname;
  const char* power_fname;
  const char* spatial_power_fname;

  if (transport )
  {
    if (perturbation ==1)
    {
      //flux_fname = "twigl_core_flux_rom_dd_interpolated_online_macro_01";
      power_fname = "twigl_core_power_rom_dd_ref";
      //spatial_power_fname = "twigl_core_spatial_power_dd_interpolated_online_macro_01";
    }
    else
    {
      flux_fname = "twigl_core_flux_rom_dd_interpolated_step";
      power_fname = "twigl_core_power_rom_dd_interpolated_step";
      spatial_power_fname = "twigl_core_spatial_power_dd_interpolated_step";
    }
  }

  else
  {
    flux_fname = "twigl_core_flux_rom_fm=4_diff_interpolate_online_macro_01.txt";
    power_fname = "twigl_core_power_rom_fm=4_diff_interpolate_online_macro_01.txt";
    //spatial_power_fname = "twigl_core_spatial_power_rom_fm=4_interpolate.txt";
  }


//  SP_matrix flux;
//  flux = R.flux();
//  flux->print_matlab(flux_fname);

  SP_vector power;
  power = R.power();
  power->print_matlab(power_fname);
//
//  SP_matrix spatial_power;
//  spatial_power = R.spatial_power();
//  spatial_power->print_matlab(spatial_power_fname);


  time_t elapsed = end - begin;
  std::cout << "elapsed = " << elapsed << "\n";
  printf("%1.14f", elapsed);

 return 0;
}



int get_TWIGL_core_projections(int argc, char *argv[])
{

 InputDB::SP_input inp =get_input();

 bool transport = false;
 if (inp->get<std::string>("equation") != "diffusion") transport = true;
 TS_2D::SP_material mat(new TWIGLMaterial(1, transport));

 //-------------------------------------------------------------------------//
 // MESH
 //-------------------------------------------------------------------------//

 TS_2D::SP_mesh mesh = get_mesh(4);

 //-------------------------------------------------------------------------//
 // Steady State
 //-------------------------------------------------------------------------//

 EigenvalueManager<_2D> manager(inp, mat, mesh);
 manager.solve();
 State::SP_state ic = manager.state();
 mat->set_eigenvalue(ic->eigenvalue());
 mat->update(0, 0, 1, false);

 //-------------------------------------------------------------------------//
 // BASIS
 //-------------------------------------------------------------------------//

 const char* flux_basis;
 const char* precursors_basis;

 if (transport)
 {
   flux_basis = "/home/rabab/opt/detran/source/src/solvers/test/rom_basis/twigl_core_flux_basis_fm_4_r=20";
   precursors_basis  = "/home/rabab/opt/detran/source/src/solvers/test/rom_basis/twigl_core_prec_basis_fm_4_r=20";
 }

 else
 {
   flux_basis = "/home/rabab/opt/detran/source/src/solvers/test/rom_basis/twigl_core_flux_basis_r=20_diff";
   precursors_basis  = "/home/rabab/opt/detran/source/src/solvers/test/rom_basis/twigl_core_prec_basis_r=20_diff";
//   flux_basis = "/home/rabab/opt/detran/source/src/solvers/test/rom_basis/twigl_ramp_flux_basis_r=15";
//   precursors_basis = "/home/rabab/opt/detran/source/src/solvers/test/rom_basis/twigl_ramp_precursors_basis_r=15";
 }

  int r = 20;
  int rc = 20;
  int n = mesh->number_cells();
  SP_matrix basis_f;
  basis_f = std::make_shared<callow::MatrixDense>(n*2, r*2);
  ROMBasis::GetBasis(flux_basis, basis_f);

  SP_matrix basis_p;
  basis_p = std::make_shared<callow::MatrixDense>(n, rc);
  ROMBasis::GetBasis(precursors_basis, basis_p);

  double dt = 0.001;
  inp->put<double>("ts_step_size", dt);

  int no = 5; // number of interpolation points
  double t_interp[no] = {0.0, 0.1-dt, 0.1, 0.2,  0.3};
  // get only two snapshots, at t=0.1 and t=0.3

  callow::MatrixDense Lr_data(r*2*r*2, no);
  callow::MatrixDense Sr_data(r*2*r*2, no);
  callow::MatrixDense D_data(r*2*rc, no);

  for (int i=0; i<no; i++)
  {
    mat->update(t_interp[i], dt, 1, true);

    if (transport)
    {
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

      SP_matrix Dr;
      SP_matrix Sr;
      SP_matrix Lr;

      Sr = std::make_shared<callow::MatrixDense>(r*2, r*2);
      Lr = std::make_shared<callow::MatrixDense>(r*2, r*2);
      Dr = std::make_shared<callow::MatrixDense>(rc, r*2);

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

    //    if (i == 0) L->print_matlab("L0");
   //    if (i == 1) L->print_matlab("L1");
   //    if (i == 2) L->print_matlab("L2");
  //    if (i == 3) L->print_matlab("L3");
  }

  else
  {
	std::cout << t_interp[i] << "\n";
    SP_lossoperator L(new DiffusionLossOperator(inp, mat, mesh, true, 0.0, false, 1.0, false));
	OperatorProjection Projector(1);

    SP_matrix_Base dL; //mg transport operator

	dL = L;

    SP_matrix Lr;
	Lr = std::make_shared<callow::MatrixDense>(r*2, r*2);

	Projector.SetOperators(dL, basis_f);
	Projector.Project(Lr);

	Lr_data.insert_col(i, Lr->values());
  }
 }

 if (transport)
 {
   Lr_data.print_matlab("Lr_data_fm_4_diff.txt");
   Sr_data.print_matlab("Sr_data_fm_4_diff.txt");
   D_data.print_matlab("Dr_data_fm_4_diff.txt");
 }

 else
 {
   Lr_data.print_matlab("Lr_data_fm_4_diff.txt");
 }

 return 0;
}
