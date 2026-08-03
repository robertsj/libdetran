//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   test_IO_HDF5.cc
 *  @author Jeremy Roberts
 *  @date   Jun 22, 2012
 *  @brief  Test of IO_HDF5 class
 */
//---------------------------------------------------------------------------//

// LIST OF TEST FUNCTIONS
#define TEST_LIST                     \
        FUNC(test_IO_HDF5_input)      \
        FUNC(test_IO_HDF5_material)   \
        FUNC(test_IO_HDF5_mesh)       \
        FUNC(test_IO_HDF5_nested)     \
        FUNC(test_IO_HDF5_tracks)

// Detran headers
#include "utilities/TestDriver.hh"
#include "ioutils/IO_HDF5.hh"
#include "geometry/Mesh3D.hh"
#include "geometry/TrackCollection.hh"

using namespace detran_test;
using namespace detran_utilities;
using namespace detran_geometry;
using namespace detran_material;
using namespace detran_ioutils;
using namespace std;

int main(int argc, char *argv[])
{
  RUN(argc, argv);
}

namespace
{

struct HDF5Vector
{
  std::vector<hsize_t> dims;
  vec_dbl values;
};

HDF5Vector read_double_vector(const char* filename, const char* dataset)
{
  HDF5Vector result;
  hid_t file = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);
  hid_t dset = H5Dopen(file, dataset, H5P_DEFAULT);
  hid_t space = H5Dget_space(dset);

  int rank = H5Sget_simple_extent_ndims(space);
  result.dims.resize(rank);
  H5Sget_simple_extent_dims(space, &result.dims[0], NULL);

  hsize_t size = 1;
  for (int d = 0; d < rank; ++d)
    size *= result.dims[d];
  result.values.resize(size);
  H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
          H5P_DEFAULT, &result.values[0]);

  H5Sclose(space);
  H5Dclose(dset);
  H5Fclose(file);
  return result;
}

TrackCollection::SP_trackcollection build_scaffold_tracks()
{
  // This is intentionally not a CSG-generated track set.  It is the smallest
  // readable story for the HDF5 product schema: one direction with a
  // three-segment path and a second direction with a single segment.
  TrackCollection::map_track map;

  TrackCollection::vec_track forward_tracks;
  Track::SP_track t0(new Track(Point(0.0, 0.0, 0.0),
                               Point(6.0, 0.0, 0.0), 0.25));
  t0->add_segment(Segment(0, 1.0));
  t0->add_segment(Segment(1, 2.0));
  t0->add_segment(Segment(2, 3.0));
  forward_tracks.push_back(t0);
  map[TrackCollection::key_type(0, 0)] = forward_tracks;

  TrackCollection::vec_track diagonal_tracks;
  Track::SP_track t1(new Track(Point(0.0, 0.0, 0.0),
                               Point(0.0, 4.0, 0.0), 0.50));
  t1->add_segment(Segment(7, 4.0));
  diagonal_tracks.push_back(t1);
  map[TrackCollection::key_type(0, 1)] = diagonal_tracks;

  TrackCollection::SP_trackcollection tracks(new TrackCollection(map));
  tracks->set_weight(0, 0, 0.125);
  tracks->set_weight(0, 1, 0.375);
  return tracks;
}

} // end anonymous namespace

//----------------------------------------------//
// TEST DEFINITIONS
//----------------------------------------------//

int test_IO_HDF5_input(int argc, char *argv[])
{

  // Create the input.
  InputDB::SP_input input(new InputDB());

  // Put some integers
  input->put<int>("dimension", 2);
  input->put<int>("number_groups", 7);


  // Put some doubles
  input->put<double>("double0_123", 0.123);
  input->put<double>("double0_234", 0.234);

  // Put some strings
  input->put<string>("bc_left",  "vacuum");
  input->put<string>("bc_right", "vacuum");

  // Put some vectors

  vec_int v_int0(2, 1);
  v_int0[1] = 2;
  vec_int v_int1(3, 3);
  v_int1[1] = 6;
  v_int1[2] = 9;

  vec_dbl v_dbl0(2, 0.0);
  v_dbl0[1] = 1.0;
  vec_dbl v_dbl1(4, 0.0);
  v_dbl1[1] = 2.0;
  v_dbl1[2] = 4.0;
  v_dbl1[3] = 6.0;

  input->put<vec_int>("vec_int_12",   v_int0);
  input->put<vec_int>("vec_int_369",  v_int1);
  input->put<vec_dbl>("vec_dbl_01",   v_dbl0);
  input->put<vec_dbl>("vec_dbl_0246", v_dbl1);

  // Create an IO_HDF5
  IO_HDF5 io("test.h5");

  // Write to the HDF5 file.  The input has the filename
  // to write out, or a default is used.
  io.write(input);
  io.close();

  // Create a new input database and read in from the
  InputDB::SP_input input2;
  input2 = io.read_input();
  return 0;
  io.close();

  //-------------------------------------------------------------------------//
  // TEST
  //-------------------------------------------------------------------------//

  // Integers
  TEST(input2->check("dimension"));
  TEST(input2->get<int>("dimension")     == 2);
  TEST(input2->check("number_groups"));
  TEST(input2->get<int>("number_groups") == 7);

  // Doubles
  TEST(input2->check("double0_123"));
  TEST(soft_equiv(input2->get<double>("double0_123"), 0.123));
  TEST(input2->check("double0_234"));
  TEST(soft_equiv(input2->get<double>("double0_234"), 0.234));

  // Strings
  TEST(input2->check("bc_left"));
  TEST(input2->get<string>("bc_left") == "vacuum");
  TEST(input2->check("bc_right"));
  TEST(input2->get<string>("bc_right") == "vacuum");

  // Integer vectors
  TEST(input2->check("vec_int_12"));
  vec_int vitest = input2->get<vec_int>("vec_int_12");
  TEST(vitest.size() == v_int0.size());
  for (int i = 0; i < vitest.size(); i++)
    TEST(vitest[i] == v_int0[i]);
  //
  TEST(input2->check("vec_int_369"));
  vitest = input2->get<vec_int>("vec_int_369");
  TEST(vitest.size() == v_int1.size());
  for (int i = 0; i < vitest.size(); i++)
    TEST(vitest[i] == v_int1[i]);

  // Double vectors
  TEST(input2->check("vec_dbl_01"));
  vec_dbl vdtest = input2->get<vec_dbl>("vec_dbl_01");
  TEST(vdtest.size() == v_dbl0.size());
  for (int i = 0; i < vdtest.size(); i++)
    TEST(soft_equiv(vdtest[i], v_dbl0[i]));
  //
  TEST(input2->check("vec_dbl_0246"));
  vdtest = input2->get<vec_dbl>("vec_dbl_0246");
  TEST(vdtest.size() == v_dbl1.size());
  for (int i = 0; i < vdtest.size(); i++)
    TEST(soft_equiv(vdtest[i], v_dbl1[i]));

  return 0;
}

int test_IO_HDF5_material(int argc, char *argv[])
{

  // Create test material
  Material::SP_material mat(new Material(2, 2));
  // material 0
  mat->set_sigma_t(0, 0, 1.0);
  mat->set_sigma_t(0, 1, 2.0);
  mat->set_sigma_s(0, 0, 0, 1.1);
  mat->set_sigma_s(0, 1, 0, 2.1);
  mat->set_sigma_s(0, 0, 1, 3.1);
  mat->set_sigma_s(0, 1, 1, 4.1);
  // material 1
  mat->set_sigma_t(1, 0, 1.2);
  mat->set_sigma_t(1, 1, 2.2);
  mat->set_sigma_s(1, 0, 0, 1.3);
  mat->set_sigma_s(1, 1, 0, 2.3);
  mat->set_sigma_s(1, 0, 1, 3.3);
  mat->set_sigma_s(1, 1, 1, 4.3);
  mat->set_sigma_f(1, 0, 5.2);
  mat->set_sigma_f(1, 1, 6.2);
  mat->set_chi(1, 0, 1.0);
  mat->finalize();

  // Create an IO_HDF5
  IO_HDF5 io("test.h5");

  // Write to the HDF5 file.  The input has the filename
  // to write out, or a default is used.
  io.write(mat);
  io.close();

  // Create a new material object.  This must be empty.
  Material::SP_material mat2;
  mat2 = io.read_material();
  io.close();

  // Tests
  TEST(mat2->number_groups()    == 2);
  TEST(mat2->number_materials() == 2);
  //
  TEST(soft_equiv(mat2->sigma_t(0, 0),    1.0));
  TEST(soft_equiv(mat2->sigma_t(0, 1),    2.0));
  TEST(soft_equiv(mat2->sigma_s(0, 0, 0), 1.1));
  TEST(soft_equiv(mat2->sigma_s(0, 1, 0), 2.1));
  TEST(soft_equiv(mat2->sigma_s(0, 0, 1), 3.1));
  TEST(soft_equiv(mat2->sigma_s(0, 1, 1), 4.1));
  //
  TEST(soft_equiv(mat2->sigma_t(1, 0),    1.2));
  TEST(soft_equiv(mat2->sigma_t(1, 1),    2.2));
  TEST(soft_equiv(mat2->sigma_s(1, 0, 0), 1.3));
  TEST(soft_equiv(mat2->sigma_s(1, 1, 0), 2.3));
  TEST(soft_equiv(mat2->sigma_s(1, 0, 1), 3.3));
  TEST(soft_equiv(mat2->sigma_s(1, 1, 1), 4.3));
  TEST(soft_equiv(mat2->sigma_f(1, 0),    5.2));
  TEST(soft_equiv(mat2->sigma_f(1, 1),    6.2));
  TEST(soft_equiv(mat2->nu(1, 0),         1.0));
  TEST(soft_equiv(mat2->nu(1, 1),         1.0));
  TEST(soft_equiv(mat2->chi(1, 0),        1.0));
  TEST(soft_equiv(mat2->chi(1, 1),        0.0));

  return 0;
}

int test_IO_HDF5_mesh(int argc, char *argv[])
{

  vec_dbl cm(3, 0.0);
  cm[1] = 1.0;
  cm[2] = 2.0;
  vec_int fm(2, 2);
  vec_int mt(8, 0);
  mt[7] = 1; // Right-Top-North corner is different.

  Mesh::SP_mesh mesh(new Mesh3D(fm, fm, fm, cm, cm, cm, mt));

  // Create an IO_HDF5
  IO_HDF5 io("test.h5");

  // Write to the HDF5 file.  The input has the filename
  // to write out, or a default is used.
  io.write(mesh);
  io.close();

  // Create a new mesh.
  Mesh::SP_mesh mesh2;
  mesh2 = io.read_mesh();
  io.close();

  // Tests.
  TEST(mesh2->dimension()      == 3);
  TEST(mesh2->number_cells()   == 64);
  TEST(mesh2->number_cells_x() == 4);
  TEST(soft_equiv(mesh2->dx(0),   0.5));
  TEST(soft_equiv(mesh2->dy(1),   0.5));
  TEST(soft_equiv(mesh2->dz(0),   0.5));
  TEST(mesh->mesh_map_exists("MATERIAL"));
  vec_int map = mesh->mesh_map("MATERIAL");
  int ref[] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
               0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
               0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 1, 1,
               0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 1, 1};
  for (int i = 0; i < 64; i++)
  {
    TEST(map[i] == ref[i]);
  }

  return 0;
}

// Test writing and reading of a DB containing another DB
int test_IO_HDF5_nested(int argc, char *argv[])
{
	// write
	{

		//-- Create the main db
		InputDB::SP_input db = std::make_shared<InputDB>("outer_db");
		db->put<int>("ip", 1);
		db->put<double>("dp", 2.0);

		//---- Create first nested db
		InputDB::SP_input db2 = std::make_shared<InputDB>("db2");
		db2->put<int>("ip2", 2);
		db->put<InputDB::SP_input>("database2", db2);

		//---- Create second nested db
		InputDB::SP_input db3 = std::make_shared<InputDB>("db3");
		db3->put<int>("ip3", 3);
		//-------- A second level of nesting
		InputDB::SP_input db4 = std::make_shared<InputDB>("db4");
		db4->put<int>("ip4", 4);
		db3->put<InputDB::SP_input>("database4", db4);
		db->put<InputDB::SP_input>("database3", db3);

		// Create an IO_HDF5
		IO_HDF5 io("test_nested.h5");

		// Write to the HDF5 file.  The input has the filename
		// to write out, or a default is used.
		io.write(db);
		io.close();

	}

	// read
  if(1){
		// Create an IO_HDF5
		IO_HDF5 io("test_nested.h5");
		IO_HDF5::SP_input db = io.read_input(), db2, db3, db4;

		TEST(db->check("ip"));
		TEST(db->get<int>("ip") == 1);
		TEST(db->check("dp"));
		TEST(soft_equiv(db->get<double>("dp"), 2.0));
		db->display();
    std::cout << std::endl << std::endl;

		TEST(db->check("database2"));
		db2 = db->get<IO_HDF5::SP_input>("database2");
		TEST(db2->check("ip2"));
		TEST(db2->get<int>("ip2") == 2);

		TEST(db->check("database3"));
		db3 = db->get<IO_HDF5::SP_input>("database3");
		TEST(db3->check("ip3"));
		TEST(db3->get<int>("ip3") == 3);
		db3->display();

		TEST(db3->check("database4"));
		db4 = db3->get<IO_HDF5::SP_input>("database4");
		TEST(db4->check("ip4"));
		TEST(db4->get<int>("ip4") == 4);

		io.close();
  }

//  // Create an IO_HDF5 and read input
//  IO_HDF5 io2("test_nested.h5");
//  InputDB::SP_input dbread;
//  dbread = io.read_input();

  return 0;
}

// Test the reusable HDF5 representation of a deterministic track product.
int test_IO_HDF5_tracks(int argc, char *argv[])
{
  TrackCollection::SP_trackcollection tracks = build_scaffold_tracks();

  IO_HDF5 io("test_tracks.h5");
  io.write(tracks);
  io.close();

  // The segment context stores the cumulative path length entering and leaving
  // each segment.  This is the first path-accumulated quantity downstream
  // inspection tools can rely on without knowing how tracks were generated.
  HDF5Vector s_in =
    read_double_vector("test_tracks.h5",
                       "/geometry/products/tracks/segments/s_in");
  HDF5Vector s_out =
    read_double_vector("test_tracks.h5",
                       "/geometry/products/tracks/segments/s_out");

  TEST(s_in.dims.size() == 1);
  TEST(s_in.dims[0] == 4);
  TEST(s_out.dims.size() == 1);
  TEST(s_out.dims[0] == 4);
  TEST(soft_equiv(s_in.values[0], 0.0));
  TEST(soft_equiv(s_out.values[0], 1.0));
  TEST(soft_equiv(s_in.values[1], 1.0));
  TEST(soft_equiv(s_out.values[1], 3.0));
  TEST(soft_equiv(s_in.values[2], 3.0));
  TEST(soft_equiv(s_out.values[2], 6.0));
  TEST(soft_equiv(s_in.values[3], 0.0));
  TEST(soft_equiv(s_out.values[3], 4.0));

  HDF5Vector enter =
    read_double_vector("test_tracks.h5",
                       "/geometry/products/tracks/tracks/enter");
  TEST(enter.dims.size() == 2);
  TEST(enter.dims[0] == 2);
  TEST(enter.dims[1] == 3);
  TEST(soft_equiv(enter.values[0], 0.0));
  TEST(soft_equiv(enter.values[1], 0.0));
  TEST(soft_equiv(enter.values[2], 0.0));

  HDF5Vector track_length =
    read_double_vector("test_tracks.h5",
                       "/geometry/products/tracks/tracks/length");
  TEST(track_length.dims.size() == 1);
  TEST(track_length.dims[0] == 2);
  TEST(soft_equiv(track_length.values[0], 6.0));
  TEST(soft_equiv(track_length.values[1], 4.0));

  TrackCollection::SP_trackcollection copy = io.read_trackcollection();
  io.close();

  TEST(copy->tracks().size() == 2);
  TEST(copy->has_weight(0, 0));
  TEST(copy->has_weight(0, 1));
  TEST(soft_equiv(copy->weight(0, 0), 0.125));
  TEST(soft_equiv(copy->weight(0, 1), 0.375));

  TrackCollection::vec_track copied_forward = copy->tracks(0, 0);
  TEST(copied_forward.size() == 1);
  TEST(copied_forward[0]->number_segments() == 3);
  TEST(copied_forward[0]->segment(0).region() == 0);
  TEST(copied_forward[0]->segment(1).region() == 1);
  TEST(copied_forward[0]->segment(2).region() == 2);
  TEST(soft_equiv(copied_forward[0]->segment(0).length(), 1.0));
  TEST(soft_equiv(copied_forward[0]->segment(1).length(), 2.0));
  TEST(soft_equiv(copied_forward[0]->segment(2).length(), 3.0));
  TEST(soft_equiv(copied_forward[0]->spatial_weight(), 0.25));
  TEST(soft_equiv(copied_forward[0]->exit().x(), 6.0));

  TrackCollection::vec_track copied_diagonal = copy->tracks(0, 1);
  TEST(copied_diagonal.size() == 1);
  TEST(copied_diagonal[0]->number_segments() == 1);
  TEST(copied_diagonal[0]->segment(0).region() == 7);
  TEST(soft_equiv(copied_diagonal[0]->segment(0).length(), 4.0));
  TEST(soft_equiv(copied_diagonal[0]->spatial_weight(), 0.50));
  TEST(soft_equiv(copied_diagonal[0]->exit().y(), 4.0));

  return 0;
}
//---------------------------------------------------------------------------//
//              end of test_IO_HDF5.cc
//---------------------------------------------------------------------------//
