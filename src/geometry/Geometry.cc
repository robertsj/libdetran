//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  Geometry.cc
 *  @brief Geometry member definitions
 *  @note  Copyright (C) 2013 Jeremy Roberts
 */
//----------------------------------------------------------------------------//

#include "geometry/Geometry.hh"
#include "geometry/CSG.hh"
#include "geometry/Mesh.hh"
#include "geometry/QuadraticSurfaceFactory.hh"
#include "geometry/Point.hh"

namespace detran_geometry
{

//----------------------------------------------------------------------------//
Geometry::Geometry(double x, double y, double z, int dimension)
  : d_x(x), d_y(y), d_z(z)
{
  Require(d_x > 0);
  Require(d_y > 0);
  Require(d_z >= 0);
  if (dimension == 0)
    d_dimension = (d_z > 0.0) ? 3 : 2;
  else
    d_dimension = dimension;
  Require(d_dimension == 2 || d_dimension == 3);
  if (d_dimension == 3) Require(d_z > 0.0);
}

//----------------------------------------------------------------------------//
Geometry::Geometry(std::shared_ptr<Mesh> mesh)
  : d_x(mesh->total_width_x()),
    d_y(mesh->total_width_y()),
    d_z(mesh->total_width_z()),
    d_dimension(mesh->dimension())
{
  Require(d_x > 0);
  Require(d_y > 0);
  Require(d_z >= 0);
  Require(d_dimension == 2 || d_dimension == 3);
  if (d_dimension == 3) Require(d_z > 0.0);

  typedef QuadraticSurfaceFactory QSF;

  Require(mesh);
  Require(mesh->dimension() > 1);

  // create a plane-based geometry out of the mesh
  std::vector<double> edges[3];
  Surface::vec_surface surfaces[3];
  for (size_t d = 0; d < 3; ++d)
  {
    size_t n = mesh->number_cells(d);
    edges[d].resize(n + 1);
    surfaces[d].resize(n + 1);
    size_t c[3] = {0, 0, 0};
    c[d] = 1;
    double edge = 0.0;
    for (size_t i = 0; i <= n; ++i)
    {
      edges[d][i]    = edge;
      surfaces[d][i] = QSF::CreatePlane(c[0], c[1], c[2], edge);
      if (i < n) edge += mesh->width(d, i);
    }
  }

  const auto &mat_map = mesh->mesh_map("MATERIAL");
  for (size_t k = 0; k < mesh->number_cells_z(); ++k)
  {
    for (size_t j = 0; j < mesh->number_cells_y(); ++j)
    {
      for (size_t i = 0; i < mesh->number_cells_x(); ++i)
      {
        size_t m    = mat_map[mesh->index(i, j, k)];
        Point b_min, b_max;
        b_min = Point(edges[0][i  ], edges[1][j  ], edges[2][k  ]) - 1e-5;
        b_max = Point(edges[0][i+1], edges[1][j+1], edges[2][k+1]) + 1e-5;
        SP_region r = std::make_shared<Region>(m, b_min, b_max);
        r->append(surfaces[0][i  ], true);
        r->append(surfaces[0][i+1], false);
        r->append(surfaces[1][j  ], true);
        r->append(surfaces[1][j+1], false);
        if (mesh->dimension() == 3) r->append(surfaces[2][k  ], true);
        if (mesh->dimension() == 3) r->append(surfaces[2][k+1], false);
        add_region(r);
      }
    }
  }

}

void Geometry::add_region(SP_region r)
{
  Require(r);
  d_regions.push_back(r);
}

//----------------------------------------------------------------------------//
Geometry::SP_region Geometry::region(int r) const
{
  Require(r >= 0);
  Require(r < d_regions.size());
  return d_regions[r];
}

//----------------------------------------------------------------------------//
int Geometry::find(const Point &r)
{
  int region = -1;
  for (size_t i = 0; i < number_regions(); i++)
  {
    if (d_regions[i]->contains(r))
    {
      region = i;
      break;
    }
  }
  return region;
}

//----------------------------------------------------------------------------//
int Geometry::number_regions() const
{
  return d_regions.size();
}

//----------------------------------------------------------------------------//
int Geometry::material_index(int r) const
{
  return region(r)->attribute("MATERIAL");
}

//----------------------------------------------------------------------------//
Geometry2D::Geometry2D(double x, double y)
  : Geometry(x, y, 0.0, 2)
{
  /* ... */
}

//----------------------------------------------------------------------------//
Geometry2D::Geometry2D(std::shared_ptr<Mesh> mesh)
  : Geometry(mesh)
{
  Require(d_dimension == 2);
}

//----------------------------------------------------------------------------//
Geometry3D::Geometry3D(double x, double y, double z)
  : Geometry(x, y, z, 3)
{
  /* ... */
}

//----------------------------------------------------------------------------//
Geometry3D::Geometry3D(std::shared_ptr<Mesh> mesh)
  : Geometry(mesh)
{
  Require(d_dimension == 3);
}

//----------------------------------------------------------------------------//
namespace
{

class PlanarSliceXY: public Geometry2D
{
public:

  PlanarSliceXY(Geometry::SP_geometry3d geometry, double z)
    : Geometry2D(geometry->width_x(), geometry->width_y())
    , d_geometry(geometry)
    , d_z(z)
  {
    Require(d_geometry);
    Require(d_z >= 0.0);
    Require(d_z <= d_geometry->width_z());
  }

  SP_region region(int r) const override
  {
    return d_geometry->region(r);
  }

  int find(const Point &r) override
  {
    return d_geometry->find(Point(r.x(), r.y(), d_z));
  }

  int number_regions() const override
  {
    return d_geometry->number_regions();
  }

  int material_index(int r) const override
  {
    return d_geometry->material_index(r);
  }

private:

  Geometry::SP_geometry3d d_geometry;
  double d_z;
};

} // namespace

//----------------------------------------------------------------------------//
Geometry::SP_geometry3d
extrude(Geometry::SP_geometry2d geometry, double z0, double z1)
{
  Require(geometry);
  Require(z0 >= 0.0);
  Require(z1 > z0);

  typedef QuadraticSurfaceFactory QSF;

  auto out = std::make_shared<Geometry3D>(geometry->width_x(),
                                          geometry->width_y(),
                                          z1);
  auto z_min = QSF::CreatePlaneZ(z0);
  auto z_max = QSF::CreatePlaneZ(z1);

  for (int r = 0; r < geometry->number_regions(); ++r)
  {
    auto source = geometry->region(r);
    Point b_min = source->bound_min();
    Point b_max = source->bound_max();
    b_min[2] = z0 - 1.0e-8;
    b_max[2] = z1 + 1.0e-8;

    auto region = std::make_shared<Region>(geometry->material_index(r),
                                           b_min,
                                           b_max);
    region->append(source, INTERSECTION);
    region->append(z_min, true);
    region->append(z_max, false);
    out->add_region(region);
  }

  return out;
}

//----------------------------------------------------------------------------//
Geometry::SP_geometry2d
slice_xy(Geometry::SP_geometry3d geometry, double z)
{
  return std::make_shared<PlanarSliceXY>(geometry, z);
}

} // namespace detran_geometry

//----------------------------------------------------------------------------//
//              end of Geometry.cc
//----------------------------------------------------------------------------//
