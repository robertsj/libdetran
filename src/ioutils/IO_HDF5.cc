//----------------------------------*-C++-*----------------------------------//
/**
 *  @file   IO_HDF5.cc
 *  @brief  IO_HDF5 member definitions
 *  @author Jeremy Roberts
 *  @date   Jul 29, 2012
 *  @todo   There is a lot of error checking that could be done more smoothly
 *  @todo   There is a lot of refactoring to do to reduce bulk
 */
//---------------------------------------------------------------------------//

#include "detran_config.hh"
#include "IO_HDF5.hh"
#include "geometry/Mesh1D.hh"
#include "geometry/Mesh2D.hh"
#include "geometry/Mesh3D.hh"
#include <cmath>
#include <sstream>

namespace detran_ioutils
{

#ifdef DETRAN_ENABLE_HDF5

namespace
{

//---------------------------------------------------------------------------//
hid_t create_or_open_group(hid_t root, const char* name)
{
  if (H5Lexists(root, name, H5P_DEFAULT) > 0)
    return H5Gopen(root, name, H5P_DEFAULT);
  return H5Gcreate(root, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
}

//---------------------------------------------------------------------------//
hid_t create_fresh_group(hid_t root, const char* name)
{
  if (H5Lexists(root, name, H5P_DEFAULT) > 0)
    H5Ldelete(root, name, H5P_DEFAULT);
  return H5Gcreate(root, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
}

//---------------------------------------------------------------------------//
hid_t open_required_group(hid_t root, const char* name)
{
  Insist(H5Lexists(root, name, H5P_DEFAULT) > 0,
    std::string("Required HDF5 group missing: ") + name);
  return H5Gopen(root, name, H5P_DEFAULT);
}

//---------------------------------------------------------------------------//
void write_int_dataset(hid_t group, const char* name,
                       const std::vector<int> &values)
{
  Require(values.size() > 0);
  hsize_t dims[1] = {values.size()};
  hid_t space = H5Screate_simple(1, dims, NULL);
  hid_t dset = H5Dcreate(group, name, H5T_NATIVE_INT, space,
                         H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  herr_t status = H5Dwrite(dset, H5T_NATIVE_INT, H5S_ALL, H5S_ALL,
                           H5P_DEFAULT, &values[0]);
  status = H5Dclose(dset);
  status = H5Sclose(space);
}

//---------------------------------------------------------------------------//
void write_double_dataset(hid_t group, const char* name,
                          const std::vector<double> &values,
                          const std::vector<hsize_t> &dims)
{
  Require(values.size() > 0);
  Require(dims.size() > 0);
  hsize_t size = 1;
  for (int d = 0; d < dims.size(); ++d)
    size *= dims[d];
  Require(size == values.size());

  hid_t space = H5Screate_simple(dims.size(), &dims[0], NULL);
  hid_t dset = H5Dcreate(group, name, H5T_NATIVE_DOUBLE, space,
                         H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  herr_t status = H5Dwrite(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
                           H5P_DEFAULT, &values[0]);
  status = H5Dclose(dset);
  status = H5Sclose(space);
}

//---------------------------------------------------------------------------//
void read_int_dataset(hid_t group, const char* name,
                      std::vector<int> &values)
{
  Insist(H5Lexists(group, name, H5P_DEFAULT) > 0,
    std::string("Required HDF5 dataset missing: ") + name);
  hid_t dset = H5Dopen(group, name, H5P_DEFAULT);
  hid_t space = H5Dget_space(dset);
  int rank = H5Sget_simple_extent_ndims(space);
  Insist(rank > 0, "Expected an array dataset.");
  std::vector<hsize_t> dims(rank, 0);
  H5Sget_simple_extent_dims(space, &dims[0], NULL);
  hsize_t size = 1;
  for (int d = 0; d < rank; ++d)
    size *= dims[d];
  values.assign(size, 0);
  herr_t status = H5Dread(dset, H5T_NATIVE_INT, H5S_ALL, H5S_ALL,
                          H5P_DEFAULT, &values[0]);
  status = H5Sclose(space);
  status = H5Dclose(dset);
}

//---------------------------------------------------------------------------//
void read_double_dataset(hid_t group, const char* name,
                         std::vector<double> &values,
                         std::vector<hsize_t> &dims)
{
  Insist(H5Lexists(group, name, H5P_DEFAULT) > 0,
    std::string("Required HDF5 dataset missing: ") + name);
  hid_t dset = H5Dopen(group, name, H5P_DEFAULT);
  hid_t space = H5Dget_space(dset);
  int rank = H5Sget_simple_extent_ndims(space);
  Insist(rank > 0, "Expected an array dataset.");
  dims.assign(rank, 0);
  H5Sget_simple_extent_dims(space, &dims[0], NULL);
  hsize_t size = 1;
  for (int d = 0; d < rank; ++d)
    size *= dims[d];
  values.assign(size, 0.0);
  herr_t status = H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
                          H5P_DEFAULT, &values[0]);
  status = H5Sclose(space);
  status = H5Dclose(dset);
}

//---------------------------------------------------------------------------//
void read_double_dataset(hid_t group, const char* name,
                         std::vector<double> &values)
{
  std::vector<hsize_t> dims;
  read_double_dataset(group, name, values, dims);
}

} // end anonymous namespace

//---------------------------------------------------------------------------//
IO_HDF5::IO_HDF5(std::string filename)
  : d_filename(filename)
  , d_open(false)
  , d_file_id(0)
{
  /* ... */
}

//---------------------------------------------------------------------------//
IO_HDF5::~IO_HDF5()
{
  if (d_open) close();
}

//---------------------------------------------------------------------------//
void IO_HDF5::open(const int flag)
{
  Require(flag < END_HDF5_FILE_ACCESS);
  const char* fname = d_filename.c_str();
  if (flag == HDF5_READ_ONLY)
    d_file_id = H5Fopen(fname, H5F_ACC_RDONLY, H5P_DEFAULT);
  else if (flag == HDF5_OVERWRITE)
    d_file_id = H5Fcreate(fname, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  Insist(d_file_id > 0, "Error opening HDF5 file " + d_filename);
  d_open = true;
}

//---------------------------------------------------------------------------//
void IO_HDF5::write(SP_input input)
{
  Require(input);
  if (!d_open) open(HDF5_OVERWRITE);
  write(input, "input", d_file_id);
}

//---------------------------------------------------------------------------//
void IO_HDF5::write(SP_input input, std::string name, hid_t root)
{
  Require(input);
  Require(d_open);

  // Create the input group
  hid_t group = H5Gcreate(root, name.c_str(),
                          H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

  // Write the data.
  write_map(group, "int_data",     input->get_map<int>());
  write_map(group, "dbl_data",     input->get_map<double>());
  write_map(group, "str_data",     input->get_map<std::string>());
  write_map(group, "vec_int_data", input->get_map<vec_int>());
  write_map(group, "vec_dbl_data", input->get_map<vec_dbl>());
  write_map(group, "db_data",      input->get_map<SP_input>());

  // Close the group.
  herr_t status = H5Gclose(group);
}

//---------------------------------------------------------------------------//
void IO_HDF5::write(SP_material mat)
{
  Require(mat);

  if (!d_open) open(HDF5_OVERWRITE);

  // Create the material group
  hid_t group = H5Gcreate(d_file_id, "material",
                          H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

  //-------------------------------------------------------------------------//
  // ATTRIBUTES
  //-------------------------------------------------------------------------//

  bool flag;

  int ng = mat->number_groups();
  flag = write_scalar_attribute(group, "number_groups", ng);
  Assert(flag);

  int nm = mat->number_materials();
  flag = write_scalar_attribute(group, "number_materials", nm);
  Assert(flag);

  //-------------------------------------------------------------------------//
  // DATA
  //-------------------------------------------------------------------------//

  herr_t status;
  hid_t dset;
  hid_t space;

  for (int m = 0; m < nm; m++)
  {
    // Create material name
    std::string name = "material";
    std::ostringstream convert;
    convert << m;
    name += convert.str();

    // Create the material group
    hid_t group_m = H5Gcreate(group, name.c_str(),
                              H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);


    // All data is ng long, except scatter, which is ng * ng
    hsize_t dims2[2] = {ng, ng};

    // TOTAL, FISSION, NU, CHI, DIFFUSION
    write_vec(group_m, "sigma_t",     mat->sigma_t(m));
    write_vec(group_m, "sigma_a",     mat->sigma_a(m));
    write_vec(group_m, "sigma_f",     mat->sigma_f(m));
    write_vec(group_m, "nu",          mat->nu(m));
    write_vec(group_m, "chi",         mat->chi(m));
    write_vec(group_m, "diff_coef",   mat->sigma_a(m));

    // SCATTER
    space  = H5Screate_simple(2, dims2, NULL);
    // There may be a better way to avoid so much copying.  Even so, this
    // is *not* intended to be an interface for large data.
    double *ss;
    ss = new double[ng * ng];
    for (int g = 0; g < ng; g++)
      for (int gp = 0; gp < ng; gp++)
        ss[gp + g * ng] = mat->sigma_s(m, g, gp);

    dset   = H5Dcreate(group_m, "sigma_s", H5T_NATIVE_DOUBLE, space,
                       H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    status = H5Dwrite(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
                      H5P_DEFAULT, ss);
    status = H5Dclose(dset);
    delete [] ss;
    status = H5Sclose(space);

    status = H5Gclose(group_m);
  }

  // Close the group.
  status = H5Gclose(group);
}

//---------------------------------------------------------------------------//
void IO_HDF5::write(SP_mesh mesh)
{
  // Preconditions
  Require(mesh);

  if (!d_open) open(HDF5_OVERWRITE);

  // Create the mesh group
  hid_t group = H5Gcreate(d_file_id, "mesh",
                          H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

  // Write the required attributes.
  write_scalar_attribute(group, "dimension", mesh->dimension());
  write_scalar_attribute(group, "number_cells_x", mesh->number_cells_x());
  write_scalar_attribute(group, "number_cells_y", mesh->number_cells_y());
  write_scalar_attribute(group, "number_cells_z", mesh->number_cells_z());

  // Write the dx, dy, and dz vectors.
  bool status;
  status = write_vec(group, "dx", mesh->dx());
  Assert(status);
  status = write_vec(group, "dy", mesh->dy());
  Assert(status);
  status = write_vec(group, "dz", mesh->dz());
  Assert(status);

  // Write all mesh maps.  Note, at *least* MATERIAL must be present.
  detran_geometry::Mesh::mesh_map_type map = mesh->get_mesh_map();

  status = write_map(group, "mesh_map", map);
  Assert(status);
}

//---------------------------------------------------------------------------//
void IO_HDF5::write(SP_trackcollection tracks)
{
  Require(tracks);

  if (!d_open) open(HDF5_OVERWRITE);

  hid_t geometry = create_or_open_group(d_file_id, "geometry");
  hid_t products = create_or_open_group(geometry, "products");
  hid_t root = create_fresh_group(products, "tracks");

  hid_t directions = H5Gcreate(root, "directions",
                               H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  hid_t track_group = H5Gcreate(root, "tracks",
                                H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  hid_t segments = H5Gcreate(root, "segments",
                             H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

  std::map<detran_geometry::TrackCollection::key_type, int> direction_index;
  std::vector<int> direction_key0;
  std::vector<int> direction_key1;
  std::vector<double> direction_weight;

  std::vector<int> track_direction_index;
  std::vector<int> track_local_index;
  std::vector<int> track_identifier;
  std::vector<int> track_segment_offset;
  std::vector<int> track_segment_count;
  std::vector<double> track_enter;
  std::vector<double> track_exit;
  std::vector<double> track_spatial_weight;
  std::vector<double> track_length;

  std::vector<int> segment_track_index;
  std::vector<int> segment_index;
  std::vector<int> segment_region_id;
  std::vector<double> segment_length;
  std::vector<double> segment_s_in;
  std::vector<double> segment_s_out;

  int d = 0;
  int t = 0;
  int s = 0;
  const detran_geometry::TrackCollection::map_track &all_tracks =
    tracks->tracks();
  for (auto angle_tracks : all_tracks)
  {
    const int key0 = angle_tracks.first.first;
    const int key1 = angle_tracks.first.second;
    direction_index[angle_tracks.first] = d++;
    direction_key0.push_back(key0);
    direction_key1.push_back(key1);
    direction_weight.push_back(tracks->weight(key0, key1));

    int local_track = 0;
    for (auto track : angle_tracks.second)
    {
      Require(track);
      track_direction_index.push_back(direction_index[angle_tracks.first]);
      track_local_index.push_back(local_track++);
      track_identifier.push_back(track->identifier());
      track_segment_offset.push_back(s);
      track_segment_count.push_back(track->number_segments());
      track_enter.push_back(track->enter().x());
      track_enter.push_back(track->enter().y());
      track_enter.push_back(track->enter().z());
      track_exit.push_back(track->exit().x());
      track_exit.push_back(track->exit().y());
      track_exit.push_back(track->exit().z());
      track_spatial_weight.push_back(track->spatial_weight());

      double path_length = 0.0;
      for (int si = 0; si < track->number_segments(); ++si)
      {
        const detran_geometry::Segment &segment = track->segment(si);
        segment_track_index.push_back(t);
        segment_index.push_back(si);
        segment_region_id.push_back(segment.region());
        segment_length.push_back(segment.length());
        segment_s_in.push_back(path_length);
        path_length += segment.length();
        segment_s_out.push_back(path_length);
        ++s;
      }
      track_length.push_back(path_length);
      ++t;
    }
  }

  Require(direction_key0.size() > 0);
  Require(track_direction_index.size() > 0);
  Require(segment_region_id.size() > 0);

  int schema_version = 1;
  int number_directions = direction_key0.size();
  int number_tracks = track_direction_index.size();
  int number_segments = segment_region_id.size();
  write_scalar_attribute(root, "schema_version", schema_version);
  write_scalar_attribute(root, "number_directions", number_directions);
  write_scalar_attribute(root, "number_tracks", number_tracks);
  write_scalar_attribute(root, "number_segments", number_segments);

  write_int_dataset(directions, "key0", direction_key0);
  write_int_dataset(directions, "key1", direction_key1);
  write_double_dataset(directions, "weight", direction_weight,
                       {direction_weight.size()});

  write_int_dataset(track_group, "direction_index", track_direction_index);
  write_int_dataset(track_group, "local_index", track_local_index);
  write_int_dataset(track_group, "identifier", track_identifier);
  write_int_dataset(track_group, "segment_offset", track_segment_offset);
  write_int_dataset(track_group, "segment_count", track_segment_count);
  write_double_dataset(track_group, "enter", track_enter,
                       {track_direction_index.size(), 3});
  write_double_dataset(track_group, "exit", track_exit,
                       {track_direction_index.size(), 3});
  write_double_dataset(track_group, "spatial_weight", track_spatial_weight,
                       {track_spatial_weight.size()});
  write_double_dataset(track_group, "length", track_length,
                       {track_length.size()});

  write_int_dataset(segments, "track_index", segment_track_index);
  write_int_dataset(segments, "local_index", segment_index);
  write_int_dataset(segments, "region_id", segment_region_id);
  write_double_dataset(segments, "length", segment_length,
                       {segment_length.size()});
  write_double_dataset(segments, "s_in", segment_s_in,
                       {segment_s_in.size()});
  write_double_dataset(segments, "s_out", segment_s_out,
                       {segment_s_out.size()});

  herr_t status;
  status = H5Gclose(segments);
  status = H5Gclose(track_group);
  status = H5Gclose(directions);
  status = H5Gclose(root);
  status = H5Gclose(products);
  status = H5Gclose(geometry);
}

//---------------------------------------------------------------------------//
void IO_HDF5::close()
{
  // If not open, ignore.
  if (!d_open) return;

  // Close the HDF5 file
  H5Fclose(d_file_id);
  d_open = false;
}

//---------------------------------------------------------------------------//
IO_HDF5::SP_input IO_HDF5::read_input()
{
  // Open the file if necessary.
  if (!d_open) open(HDF5_READ_ONLY);

  // Create the database
  SP_input db = read_input(d_file_id, "input");

  // Postconditions
  Ensure(db);
  return db;
}

//---------------------------------------------------------------------------//
IO_HDF5::SP_input IO_HDF5::read_input(hid_t root, const char* name)
{
  Require(d_open);

  // Create the input object.
  std::string str_name(name);
  SP_input db(new detran_utilities::InputDB(str_name));

  // Open the input group
  htri_t flag = H5Lexists(root, name, H5P_DEFAULT);
  Insist(flag > 0, "Group " + str_name + " does not exist; can't read data.");
  hid_t group = H5Gopen(root, name, H5P_DEFAULT);

  // Read data
  read_data<int>(db, group,           "int_data");
  read_data<double>(db, group,        "dbl_data");
  read_data<std::string>(db, group,   "str_data");
  read_data<vec_int>(db, group,       "vec_int_data");
  read_data<vec_dbl>(db, group,       "vec_dbl_data");
  read_data<SP_input>(db, group,      "db_data");

  // Close the group.
  herr_t status = H5Gclose(group);

  Ensure(db);
  return db;
}

//---------------------------------------------------------------------------//
detran_material::Material::SP_material IO_HDF5::read_material()
{
  // Material to be filled.
  SP_material mat;

  // Open the file if necessary.
  if (!d_open) open(HDF5_READ_ONLY);

  // HDF5 bool
  htri_t flag;
  herr_t status;

  // Check if the material group exists.
  Insist(exists(d_file_id, "material"),
    "Material group does not exist; can't read data.");
  hid_t group = H5Gopen(d_file_id, "material", H5P_DEFAULT);

  //-------------------------------------------------------------------------//
  // ATTRIBUTES
  //-------------------------------------------------------------------------//

  int ng;
  int nm;
  Insist(read_scalar_attribute(group, "number_groups", ng),
    "Number of groups missing from HDF5 file.");
  Insist(read_scalar_attribute(group, "number_materials", nm),
    "Number of materials missing from HDF5 file.");

  //-------------------------------------------------------------------------//
  // DATA
  //-------------------------------------------------------------------------//

  // Create the material object.
  mat  = std::make_shared<detran_material::Material>(nm, ng, d_filename + "_material");
  hid_t dset;
  hid_t space;

  for (int m = 0; m < nm; m++)
  {
    // Create material name
    std::string name = "material";
    std::ostringstream convert;
    convert << m;
    name += convert.str();

    // Switch to this material's group
    Insist(exists(group, name.c_str()), "Group not found");
    hid_t group_m = H5Gopen(group, name.c_str(), H5P_DEFAULT);

    // TOTAL, FISSION, NU, CHI, DIFFUSION
    vec_dbl v(ng, 0.0);
    Insist(read_vec(group_m, "sigma_t", v),
      "Error reading SigmaT from HDF5.  SigmaT is *required*");
    mat->set_sigma_t(m, v);
    if (read_vec(group_m, "sigma_a", v))    mat->set_sigma_a(m, v);
    if (read_vec(group_m, "sigma_f", v))    mat->set_sigma_f(m, v);
    if (read_vec(group_m, "nu", v))         mat->set_nu(m, v);
    if (read_vec(group_m, "chi", v))        mat->set_chi(m, v);
    if (read_vec(group_m, "diff_coef", v))  mat->set_diff_coef(m, v);

    // SCATTER
    double *ss;
    ss = new double[ng * ng];
    dset   = H5Dopen(group_m, "sigma_s", H5P_DEFAULT);
    status = H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
                     H5P_DEFAULT, ss);
    status = H5Dclose(dset);
    for (int g = 0; g < ng; g++)
      for (int gp = 0; gp < ng; gp++)
        mat->set_sigma_s(m, g, gp, ss[gp + g * ng]);
    delete [] ss;

    // Close the this material's group.
    status = H5Gclose(group_m);
  }

  mat->finalize();

  // Close the group.
  status = H5Gclose(group);

  return mat;
}

//---------------------------------------------------------------------------//
detran_geometry::Mesh::SP_mesh IO_HDF5::read_mesh()
{
  // Mesh to fill
  SP_mesh mesh;

  // Open the file if necessary.
  if (!d_open) open(HDF5_READ_ONLY);

  // Open the input group
  Insist(exists(d_file_id, "mesh") > 0,
    "Mesh group does not exist; can't read data.");
  hid_t group = H5Gopen(d_file_id, "mesh", H5P_DEFAULT);

  // Read required attributes.
  int dim, nx, ny, nz;
  Insist(read_scalar_attribute(group, "dimension", dim),
    "Mesh dimension attribute missing from HDF5 file.");
  Insist(read_scalar_attribute(group, "number_cells_x", nx),
    "Number of x cells attribute missing from HDF5 file.");
  Insist(read_scalar_attribute(group, "number_cells_y", ny),
    "Number of y cells attribute missing from HDF5 file.");
  Insist(read_scalar_attribute(group, "number_cells_z", nz),
    "Number of z cells attribute missing from HDF5 file.");
  Insist(nx > 0 && ny > 0 && nz > 0,
    "The number of cells per direction must be positive");
  Insist(dim == 1 || dim == 2 || dim == 3,
    "The mesh dimension attribute must be 1, 2, or 3");

  // Read the discretization data.
  vec_dbl dx(nx, 0.0);
  vec_dbl ex(nx + 1, 0.0);
  Insist(read_vec(group, "dx", dx), "Failed to read dx from HDF5 file.");
  for (int i = 0; i < nx; i++)
    ex[i + 1] = ex[i] + dx[i];
  vec_dbl dy(ny, 0.0);
  vec_dbl ey(ny + 1, 0.0);
  Insist(read_vec(group, "dy", dy), "Failed to read dx from HDF5 file.");
  for (int i = 0; i < ny; i++)
    ey[i + 1] = ey[i] + dy[i];
  vec_dbl dz(nz, 0.0);
  vec_dbl ez(nz + 1, 0.0);
  Insist(read_vec(group, "dz", dz), "Failed to read dx from HDF5 file.");
  for (int i = 0; i < nz; i++)
    ez[i + 1] = ez[i] + dz[i];

  // Fill the mesh maps, and extract the material map.
  detran_geometry::Mesh::mesh_map_type map;
  Insist(read_map(group, "mesh_map", map),
    "Problem reading mesh map.  It is missing or empty.");
  vec_int mt = map["MATERIAL"];

  // Create the mesh.
  if (dim == 1)
    mesh  = std::make_shared<detran_geometry::Mesh1D>(ex, mt);  else if (dim == 2)
    mesh  = std::make_shared<detran_geometry::Mesh2D>(ex, ey, mt);  else
    mesh  = std::make_shared<detran_geometry::Mesh3D>(ex, ey, ez, mt);
  // Add the rest of the maps.
  detran_geometry::Mesh::mesh_map_type::iterator it = map.begin();
  for (; it != map.end(); it++)
  {
    if (it->first != "MATERIAL")
      mesh->add_mesh_map(it->first, it->second);
  }

  // Close the group.
  herr_t status = H5Gclose(group);

  Ensure(mesh);
  return mesh;
}

//---------------------------------------------------------------------------//
IO_HDF5::SP_trackcollection IO_HDF5::read_trackcollection()
{
  // Open the file if necessary.
  if (!d_open) open(HDF5_READ_ONLY);

  hid_t geometry = open_required_group(d_file_id, "geometry");
  hid_t products = open_required_group(geometry, "products");
  hid_t root = open_required_group(products, "tracks");
  hid_t directions = open_required_group(root, "directions");
  hid_t track_group = open_required_group(root, "tracks");
  hid_t segments = open_required_group(root, "segments");

  std::vector<int> direction_key0;
  std::vector<int> direction_key1;
  std::vector<double> direction_weight;
  read_int_dataset(directions, "key0", direction_key0);
  read_int_dataset(directions, "key1", direction_key1);
  read_double_dataset(directions, "weight", direction_weight);

  std::vector<int> track_direction_index;
  std::vector<int> track_segment_offset;
  std::vector<int> track_segment_count;
  std::vector<double> track_enter;
  std::vector<double> track_exit;
  std::vector<double> track_spatial_weight;
  std::vector<double> track_length;
  std::vector<hsize_t> point_dims;
  read_int_dataset(track_group, "direction_index", track_direction_index);
  read_int_dataset(track_group, "segment_offset", track_segment_offset);
  read_int_dataset(track_group, "segment_count", track_segment_count);
  read_double_dataset(track_group, "enter", track_enter, point_dims);
  Insist(point_dims.size() == 2 && point_dims[1] == 3,
    "Track entrance points must be stored as an N by 3 dataset.");
  read_double_dataset(track_group, "exit", track_exit, point_dims);
  Insist(point_dims.size() == 2 && point_dims[1] == 3,
    "Track exit points must be stored as an N by 3 dataset.");
  read_double_dataset(track_group, "spatial_weight", track_spatial_weight);
  read_double_dataset(track_group, "length", track_length);

  std::vector<int> segment_track_index;
  std::vector<int> segment_region_id;
  std::vector<double> segment_length;
  std::vector<double> segment_s_in;
  std::vector<double> segment_s_out;
  read_int_dataset(segments, "track_index", segment_track_index);
  read_int_dataset(segments, "region_id", segment_region_id);
  read_double_dataset(segments, "length", segment_length);
  read_double_dataset(segments, "s_in", segment_s_in);
  read_double_dataset(segments, "s_out", segment_s_out);

  const int number_directions = direction_key0.size();
  const int number_tracks = track_direction_index.size();
  const int number_segments = segment_region_id.size();
  Insist(direction_key1.size() == number_directions,
    "Track direction key datasets differ in size.");
  Insist(direction_weight.size() == number_directions,
    "Track direction weights do not match direction count.");
  Insist(track_segment_offset.size() == number_tracks,
    "Track segment offsets do not match track count.");
  Insist(track_segment_count.size() == number_tracks,
    "Track segment counts do not match track count.");
  Insist(track_spatial_weight.size() == number_tracks,
    "Track spatial weights do not match track count.");
  Insist(track_length.size() == number_tracks,
    "Track lengths do not match track count.");
  Insist(track_enter.size() == 3 * number_tracks,
    "Track entrance dataset does not match track count.");
  Insist(track_exit.size() == 3 * number_tracks,
    "Track exit dataset does not match track count.");
  Insist(segment_track_index.size() == number_segments,
    "Segment track indices do not match segment count.");
  Insist(segment_length.size() == number_segments,
    "Segment lengths do not match segment count.");
  Insist(segment_s_in.size() == number_segments,
    "Segment s_in values do not match segment count.");
  Insist(segment_s_out.size() == number_segments,
    "Segment s_out values do not match segment count.");

  std::vector<detran_geometry::TrackCollection::key_type> keys;
  detran_geometry::TrackCollection::map_track map;
  for (int di = 0; di < number_directions; ++di)
  {
    keys.push_back(detran_geometry::TrackCollection::key_type
                   (direction_key0[di], direction_key1[di]));
    map[keys.back()] = detran_geometry::TrackCollection::vec_track();
  }

  for (int ti = 0; ti < number_tracks; ++ti)
  {
    const int di = track_direction_index[ti];
    Insist(di >= 0 && di < number_directions,
      "Track references an invalid direction index.");

    detran_geometry::Point enter(track_enter[3 * ti],
                                 track_enter[3 * ti + 1],
                                 track_enter[3 * ti + 2]);
    detran_geometry::Point exit(track_exit[3 * ti],
                                track_exit[3 * ti + 1],
                                track_exit[3 * ti + 2]);
    detran_geometry::Track::SP_track track(
      new detran_geometry::Track(enter, exit, track_spatial_weight[ti]));

    double path_length = 0.0;
    const int offset = track_segment_offset[ti];
    const int count = track_segment_count[ti];
    Insist(offset >= 0 && count >= 0 && offset + count <= number_segments,
      "Track segment range is invalid.");
    for (int sj = 0; sj < count; ++sj)
    {
      const int si = offset + sj;
      Insist(segment_track_index[si] == ti,
        "Segment track index is inconsistent with track offsets.");
      Insist(std::fabs(segment_s_in[si] - path_length) < 1.0e-12,
        "Segment s_in is inconsistent with accumulated length.");
      path_length += segment_length[si];
      Insist(std::fabs(segment_s_out[si] - path_length) < 1.0e-12,
        "Segment s_out is inconsistent with accumulated length.");
      track->add_segment(detran_geometry::Segment(segment_region_id[si],
                                                  segment_length[si]));
    }
    Insist(std::fabs(track_length[ti] - path_length) < 1.0e-12,
      "Track length is inconsistent with accumulated segment length.");
    map[keys[di]].push_back(track);
  }

  SP_trackcollection tracks(new detran_geometry::TrackCollection(map));
  for (int di = 0; di < number_directions; ++di)
    tracks->set_weight(keys[di].first, keys[di].second, direction_weight[di]);

  herr_t status;
  status = H5Gclose(segments);
  status = H5Gclose(track_group);
  status = H5Gclose(directions);
  status = H5Gclose(root);
  status = H5Gclose(products);
  status = H5Gclose(geometry);

  Ensure(tracks);
  return tracks;
}

//---------------------------------------------------------------------------//
herr_t find_db_groups(hid_t              loc_id,
                      const char        *name,
                      const H5L_info_t  *info,
                      void              *data)
{
  herr_t status;
  H5O_info_t infobuf;
  std::vector<std::string> &names = *((std::vector<std::string>*)data);

  // Get type of the object.  There should *only* be groups.
  status = H5Oget_info_by_name(loc_id, name, &infobuf, H5O_INFO_BASIC, H5P_DEFAULT);
  Insist(infobuf.type == H5O_TYPE_GROUP,
         "Something other than a group was found nested in a parameter DB.");

  // Keep the name
  names.push_back(std::string(name));

  return 0;
}

//---------------------------------------------------------------------------//
template <>
bool IO_HDF5::read_data<IO_HDF5::SP_input>(SP_input      db,
                                           hid_t         root,
                                           std::string   name)
{
  Require(db);

  // Open the root db group
  if (!exists(root, name.c_str())) return false;
  hid_t group = H5Gopen(root, "db_data", H5P_DEFAULT);

  // Note, we need to iterate through the groups in ~/db_data, as these
  // represent imbedded db's.
  std::vector<std::string> names;
  hid_t status = H5Literate(group,
                            H5_INDEX_NAME,
                            H5_ITER_NATIVE,
                            NULL,
                            find_db_groups,
                            (void *) &names);

  // Loop through the nested groups, and add the resulting db's to the main db.
  for (int i = 0; i < names.size(); ++i)
  {
    Assert(exists(group, names[i].c_str()));
    SP_input nested_db = read_input(group, names[i].c_str());
    db->put<SP_input>(names[i], nested_db);
  }

  return true;
}

#else

//-------------------------------------------------------------------------//
IO_HDF5::IO_HDF5(std::string filename)
{
  THROW("NOT IMPLEMENTED");
}

//-------------------------------------------------------------------------//
IO_HDF5::~IO_HDF5(){}

//-------------------------------------------------------------------------//
void IO_HDF5::open(const int flag){}

//-------------------------------------------------------------------------//
void IO_HDF5::write(SP_input input){}

//-------------------------------------------------------------------------//
void IO_HDF5::write(SP_material mat){}

//-------------------------------------------------------------------------//
void IO_HDF5::write(SP_mesh mesh){}

//-------------------------------------------------------------------------//
void IO_HDF5::write(SP_trackcollection tracks){}

//-------------------------------------------------------------------------//
void IO_HDF5::close(){}

//-------------------------------------------------------------------------//
IO_HDF5::SP_input IO_HDF5::read_input(){return SP_input(0);}

//-------------------------------------------------------------------------//
IO_HDF5::SP_material IO_HDF5::read_material(){return SP_material(0);}

//-------------------------------------------------------------------------//
IO_HDF5::SP_mesh IO_HDF5::read_mesh(){return SP_mesh(0);}

//-------------------------------------------------------------------------//
IO_HDF5::SP_trackcollection IO_HDF5::read_trackcollection()
{
  return SP_trackcollection(0);
}

#endif // DETRAN_ENABLE_HDF5

} // end namespace detran_ioutils



//---------------------------------------------------------------------------//
//              end of file IO_HDF5.cc
//---------------------------------------------------------------------------//
