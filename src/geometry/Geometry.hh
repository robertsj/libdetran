//----------------------------------*-C++-*----------------------------------//
/**
 *  @file  Geometry.hh
 *  @brief Geometry class definition
 *  @note  Copyright (C) 2013 Jeremy Roberts
 */
//---------------------------------------------------------------------------//

#ifndef detran_GEOMETRY_HH_
#define detran_GEOMETRY_HH_

#include "geometry/Region.hh"
#include <memory>

namespace detran_geometry
{

class Mesh;
class Geometry2D;
class Geometry3D;

/**
 *  @class Geometry
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Represents a complete geometry comprised of @ref Region objects.
 *
 *  Geometry owns a Cartesian bounding box and an ordered set of CSG regions.
 *  Region order is the classification order used by find(): the first region
 *  containing a point supplies the returned region index.
 *
 *  New code should prefer the dimension-explicit Geometry2D and Geometry3D
 *  derived types.  The base class remains as the common query interface and for
 *  compatibility with older mesh-to-CSG and Tracker call paths.
 */
class GEOMETRY_EXPORT Geometry
{

public:

  //--------------------------------------------------------------------------//
  // TYPEDEFS
  //--------------------------------------------------------------------------//

  typedef std::shared_ptr<Geometry>         SP_geometry;
  typedef std::shared_ptr<Geometry2D>       SP_geometry2d;
  typedef std::shared_ptr<Geometry3D>       SP_geometry3d;
  typedef Region::SP_region                 SP_region;
  typedef std::vector<SP_region>            vec_region;
  typedef detran_utilities::size_t          size_t;
  typedef detran_utilities::vec_size_t      vec_size_t;

  //--------------------------------------------------------------------------//
  // PUBLIC FUNCTIONS
  //--------------------------------------------------------------------------//

  /**
   *  @brief Construct a geometry with a Cartesian bounding box.
   *  @param x          Width in x.
   *  @param y          Width in y.
   *  @param z          Width in z; use zero for analytic 2-D geometries.
   *  @param dimension  Optional explicit dimension.  When zero, dimension is
   *                    inferred as 2 for z == 0 and 3 otherwise.
   */
  Geometry(double x, double y, double z, int dimension = 0);
  /**
   *  @brief Construct a CSG region representation from a Cartesian mesh.
   *
   *  Region indices retain mesh-cell order, and each mesh cell becomes a
   *  plane-bounded Region with the mesh MATERIAL map value.
   */
  Geometry(std::shared_ptr<Mesh> mesh);
  /// Virtual destructor
  virtual ~Geometry() {}
  /// Add a region
  virtual void add_region(SP_region r);
  /// Get region
  virtual SP_region region(int r) const;
  /// Find region containing cell. Returns index >= 0 or -1 if none found
  virtual int find(const Point &r);
  /// Return number of regions in the system
  virtual int number_regions() const;
  /// Return material index for a region
  virtual int material_index(int r) const;
  /// Return regions in storage/classification order.
  const vec_region& regions() const {return d_regions;}
  //@{
  /// Get geometry bounding box coordinates
  double width_x() const {return d_x;}
  double width_y() const {return d_y;}
  double width_z() const {return d_z;}
  //@}
  /// Return effective analytic dimension used by tracking/slicing APIs.
  int dimension() const {return d_dimension;}

protected:

  //--------------------------------------------------------------------------//
  // DATA
  //--------------------------------------------------------------------------//

  //@{
  ///  Bounding box coordinates, where the origin is always at [0, 0, 0]
  double d_x;
  double d_y;
  double d_z;
  //@}

  /// Effective geometry dimension for tracking/slicing APIs.
  int d_dimension;

  /// Regions
  vec_region d_regions;
};

/**
 *  @class Geometry2D
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Explicit 2-D analytic CSG geometry.
 *
 *  Geometry2D is the required input type for Tracker2D.  It has an x-y bounding
 *  box and zero z width.  A 2-D model can be promoted to a Geometry3D by using
 *  extrude().
 */
class GEOMETRY_EXPORT Geometry2D: public Geometry
{
public:

  typedef std::shared_ptr<Geometry2D> SP_geometry2d;

  /// Construct an empty 2-D geometry with an x-y bounding box.
  Geometry2D(double x, double y);
  /// Construct a 2-D CSG region representation from a 2-D mesh.
  explicit Geometry2D(std::shared_ptr<Mesh> mesh);

};

/**
 *  @class Geometry3D
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Explicit 3-D analytic CSG geometry.
 *
 *  Geometry3D is the required input type for Tracker3D.  It also supports
 *  classification through 2-D views created with slice_xy().
 */
class GEOMETRY_EXPORT Geometry3D: public Geometry
{
public:

  typedef std::shared_ptr<Geometry3D> SP_geometry3d;

  /// Construct an empty 3-D geometry with an x-y-z bounding box.
  Geometry3D(double x, double y, double z);
  /// Construct a 3-D CSG region representation from a 3-D mesh.
  explicit Geometry3D(std::shared_ptr<Mesh> mesh);

};

/**
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Extrude a 2-D CSG geometry between z0 and z1.
 *
 *  The returned Geometry3D reuses the source regions' CSG trees and intersects
 *  each region with z planes.  Region order and MATERIAL attributes are
 *  preserved.  This is useful for making an explicitly 3-D analytic geometry
 *  from a planar model without changing the source 2-D model.
 */
GEOMETRY_EXPORT Geometry::SP_geometry3d
extrude(Geometry::SP_geometry2d geometry, double z0, double z1);

/**
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Create an XY classification slice through a 3-D CSG geometry.
 *
 *  The returned Geometry2D is a lightweight adapter: find(Point(x,y)) delegates
 *  to the source Geometry3D at Point(x,y,z).  It is an analytic classification
 *  view, not a pixelized slice product.
 */
GEOMETRY_EXPORT Geometry::SP_geometry2d
slice_xy(Geometry::SP_geometry3d geometry, double z);

} // end namespace detran_geometry

#endif /* detran_GEOMETRY_HH_ */

//----------------------------------------------------------------------------//
//              end of Geometry.hh
//----------------------------------------------------------------------------//
