/*
 * test_DEIM.cc
 *
 *  Created on: Jan 1, 2021
 *      Author: rabab
 */




#define TEST_LIST\
        FUNC(test_DEIM)

#include "TestDriver.hh"
#include "solvers/rom/ROMBasis.hh"
#include "solvers/rom/ROMSolver.hh"
#include "solvers/rom/DEIM.hh"
#include "utilities/MathUtilities.hh"
#include "solvers/EigenvalueManager.hh"
#include "projection_fixture.hh"
#include "solvers/mg/DiffusionLossOperator.hh"
#include "solvers/mg/DiffusionGainOperator.hh"
#include "callow/solver/EigenSolverCreator.hh"


using namespace detran_test;
using namespace detran;
using namespace detran_utilities;
using namespace std;
using std::cout;
using std::endl;

typedef callow::MatrixDense::SP_matrix        SP_matrix;
typedef callow::Matrix::SP_matrix             SP_matrix_sparse;
typedef detran::DiffusionLossOperator::SP_lossoperator    SP_lossoperator;
typedef detran::DiffusionGainOperator::SP_gainoperator    SP_gainoperator;

int main(int argc, char *argv[])
{
  callow_initialize(argc, argv);
  RUN(argc, argv);
  callow_finalize();
}


int test_DEIM(int argc, char *argv[])
{

 SP_matrix U;
 U = std::make_shared<callow::MatrixDense>(800, 100);
 const char* fname= "./../../../source/src/solvers/test/rom_basis/test_deim_basis";
 ROMBasis::GetBasis(fname, U);

 DEIM D(U, 10);

 int* l = D.interpolation_indices();
 SP_matrix Um;
 Um = std::make_shared<callow::MatrixDense>(20, 20);
 Um = D.ReducedBasis();

 TEST(l[0] == 130);
 TEST(l[1] == 576);
 TEST(l[2] == 794);
 TEST(l[3] == 61);
 TEST(l[4] == 639);
 TEST(l[5] == 744);

return 0;
}
