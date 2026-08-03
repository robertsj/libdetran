//----------------------------------*-C++-*-----------------------------------//
/**
 *  @file  CSG.hh
 *  @brief Classes to represent CSG tree
 *  @note  Copyright (C) 2013 Jeremy Roberts
 */
//----------------------------------------------------------------------------//

#ifndef detran_geometry_CSG_HH_
#define detran_geometry_CSG_HH_

#include "Point.hh"
#include "Surface.hh"
#include "utilities/DBC.hh"

namespace detran_geometry
{

enum NODE_OPERATORS
{
  UNION, INTERSECTION, DIFFERENCE, END_NODE_OPERATORS
};

/**
 *  @class CSG_Node
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Base class for nodes in a CSG tree
 *
 *  CSG_Node is the analytic query interface beneath Geometry.  A node can
 *  answer point containment and ray intersection queries without depending on
 *  transport state, meshes, quadrature, or solver objects.  TrackSegmenter uses
 *  these methods to convert generated tracks into region-length segments.
 */
class CSG_Node
{

public:

  //--------------------------------------------------------------------------//
  // TYPEDEFS
  //--------------------------------------------------------------------------//

  typedef std::shared_ptr<CSG_Node>         SP_node;
  typedef detran_utilities::size_t          size_t;
  typedef std::vector<Point>                vec_point;
  typedef const Ray                         c_Ray;
  typedef const Point                       c_Point;
  typedef const double                      c_dbl;

  //--------------------------------------------------------------------------//
  // PUBLIC FUNCTIONS
  //--------------------------------------------------------------------------//

  /// Virtual destructor
  virtual ~CSG_Node() {/* ... */}
  /// Does the node contain the point?
  virtual bool contains(c_Point &r) const = 0;
  /// Return ordered ray intersection points up to t_max.
  virtual vec_point intersections(c_Ray &r, c_dbl t_max) = 0;

};

/// Comparison of two points with respect to the given origin
struct IntersectionPointCompare
{
  IntersectionPointCompare(const Point &o) : d_origin(o) {/* ... */}
  bool operator() (const Point &r0, const Point &r1)
  {
    return distance(r0, d_origin) < distance(r1, d_origin);
  }
  const Point &d_origin;
};

/**
 *  @class CSG_Primitive
 *  @ingroup detran_geometry_csg_tracking
 *  @brief A leaf (i.e.) terminal node consisting of a surface
 */
class CSG_Primitive: public CSG_Node
{

public:

  //--------------------------------------------------------------------------//
  // TYPEDEFS
  //--------------------------------------------------------------------------//

  typedef Surface::SP_surface   SP_surface;

  //--------------------------------------------------------------------------//
  // PUBLIC FUNCTIONS
  //--------------------------------------------------------------------------//

  /// Constructor.  The node is "in" (true) or "out" (false) of the surface.
  CSG_Primitive(SP_surface surface, bool sense);
  bool contains(c_Point &r) const;
  vec_point intersections(c_Ray &r, c_dbl t_max);

private:

  /// The surface defining this leaf
  SP_surface d_surface;
  /// The sense of the surface
  bool d_sense;

};

/**
 *  @class CSG_Operator
 *  @ingroup detran_geometry_csg_tracking
 *  @brief An intermediate node representing an operation between two nodes
 */
class CSG_Operator: public CSG_Node
{
public:
  CSG_Operator(SP_node L, SP_node R);
  vec_point intersections(c_Ray &r, c_dbl t_max);
protected:
  SP_node d_L;
  SP_node d_R;
};

/**
 *  @class CSG_Union
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Union of two CSG nodes.
 */
class CSG_Union: public CSG_Operator
{
public:
  CSG_Union(SP_node L, SP_node R);
  bool contains(c_Point &r) const;
};

/**
 *  @class CSG_Intersection
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Intersection of two CSG nodes.
 */
class CSG_Intersection: public CSG_Operator
{
public:
  CSG_Intersection(SP_node L, SP_node R);
  bool contains(c_Point &r) const;
};

/**
 *  @class CSG_Difference
 *  @ingroup detran_geometry_csg_tracking
 *  @brief Difference of two CSG nodes, specifically L - R.
 */
class CSG_Difference: public CSG_Operator
{
public:
  CSG_Difference(SP_node L, SP_node R);
  bool contains(c_Point &r) const;
};

/**
 *  @class CSG_Translation
 *  @ingroup detran_geometry_csg_tracking
 *  @brief An intermediate node representing translation of a node by a point
 */
class CSG_Translation: public CSG_Node
{
public:
  /// For a node with natural origin at R_0, translates to R_0 + R_t
  CSG_Translation(SP_node node, c_Point &translation);
  vec_point intersections(c_Ray &r, c_dbl t_max);
  bool contains(c_Point &r) const;
private:
  /// Node to be translated
  SP_node d_node;
  /// Translation
  c_Point d_translation;
};

} // end namespace detran_geometry

#endif /* detran_geometry_CSG_HH_ */

//----------------------------------------------------------------------------//
//              end of file CSG.hh
//----------------------------------------------------------------------------//
