CSG Tracking
============

The CSG tracking layer now separates analytic geometry from deterministic track
products. The legacy ``Tracker`` remains available for ``InputDB`` and
``ProductQuadrature`` workflows, while new code should prefer explicit geometry
and direction objects.

Geometry Roles
--------------

``Geometry2D`` and ``Geometry3D`` make dimensional intent explicit. A 2-D CSG
model can be promoted with ``extrude(geometry, z0, z1)``, and
``slice_xy(geometry, z)`` provides a lightweight classification view through a
3-D model.

Tracking Products
-----------------

``Tracker2D`` consumes a ``Geometry2D``, a ``DirectionSet2D``, and
``TrackingOptions``. ``Tracker3D`` consumes the corresponding 3-D types. Both
return a ``TrackCollection``: tracks grouped by direction keys, with
region-length segments suitable for HDF5 export under
``/geometry/products/tracks`` and for Python inspection tools.

``Tracker3D`` places a two-dimensional lattice in the plane normal to each
requested direction, clips each ray to the 3-D bounding box, and then uses the
same CSG segmentizer as the 2-D path.

The same product vocabulary is available from Python.  A ``TrackProduct`` can be
kept as NumPy arrays for direct analysis or written to HDF5 at the stable
``/geometry/products/tracks`` path.  A sampled ``SliceProduct`` uses
``/geometry/products/slices/<name>`` entries with ``region_id``, optional
``material_id``, and x/y edge arrays.  These product schemas are deliberately
separate from any one geometry backend so CSG, CAD, mesh-derived, and sampled-ray
producers can feed the same visualization and future solver bridge code.

.. code-block:: python

   import detran as dt

   model = dt.CSGModel2D(1.0, 1.0).add_disk(1, 0.5, 0.5, 0.25)
   product = model.track(vectors=[(1.0, 0.0)], spacing=0.05)
   arrays = product.to_numpy()
   product.to_hdf5("tracks.h5")  # /geometry/products/tracks

Slice products can also carry solver or material data by projection.  The CSG
slice itself remains a region/material classification product; Python utilities
map region-indexed quantities, such as MOC scalar fluxes, onto that fixed grid
for plotting.

.. code-block:: python

   import detran as dt

   model = dt.CSGModel2D(1.0, 1.0).add_rectangle(0, 0.0, 1.0, 0.0, 1.0)
   result = model.vacuum_fixed_source_sweep(
       sigma_t=[2.0],
       source=[4.0],
       angles=[0.0],
       spacing=10.0,
       minimum_tracks=1,
   )

   slice_product = model.sample_slice(80, 80)
   flux_grid = dt.slice_region_quantity(slice_product, result.scalar_flux)
   svg = dt.slice_region_quantity_to_svg(
       slice_product,
       result.scalar_flux,
       colorbar_label="scalar flux",
   )

Track products can carry solver data in the same spirit.  The
``track_region_quantity()`` and ``track_region_quantity_to_svg()`` helpers map
region-indexed values onto every segment in a ``TrackProduct``.  For
mesh-derived MOC tracks, the segment ``region_id`` is the fine-mesh cell id, so
a cell-centered scalar flux vector can be rendered directly as colored track
segments.

For time-dependent workflows, this product mapping should be read as a
cell- or region-average transient surface.  The current neutral product schema
does not preserve a separate time history for the internal angular-flux profile
along each MOC segment.  A transient MOC result can therefore move scalar fluxes
in time and color tracks by those changing cell or region values, but it should
not be interpreted as segment-resolved within-region time dependence unless a
future product explicitly stores that extra segment history.

The C5G7 native MOC example drivers use ``mesh_track_product()`` to expose the
legacy mesh tracks through the same ``TrackProduct`` schema, then write
per-group scalar-flux SVGs with the cell ids as the scalar index.  The pin and
assembly MOC variants are fully reflected.  The core variant uses the benchmark
quarter-core boundary convention, with west/south reflected and east/north
vacuum.  The drivers can also write compact mesh-cell SVGs; those cell plots
use the normal matplotlib mesh plotting path, so multigroup fluxes get the
familiar colorbar labels.

Vacuum Fixed-Source MOC Bridge
------------------------------

The first solver bridge consumes the same ``TrackProduct`` schema.  It performs a
vacuum, fixed-source, step-characteristic sweep with region-indexed total cross
sections and flat angular sources.  This is intentionally smaller than the full
transport manager path: it has no scattering iteration, reflective boundaries,
or eigenvalue update.  Its purpose is to keep the route from CSG model building
to MOC attenuation explicit and hand-checkable.

.. code-block:: python

   import detran as dt

   model = dt.CSGModel2D(1.0, 1.0).add_rectangle(0, 0.0, 1.0, 0.0, 1.0)
   result = model.vacuum_fixed_source_sweep(
       sigma_t=[2.0],
       source=[4.0],
       angles=[0.0],
       spacing=10.0,
       minimum_tracks=1,
   )

   print(result.region_volume)        # [1.0]
   print(result.scalar_flux)          # segment-averaged scalar flux
   print(result.track_outgoing_flux)  # outgoing angular flux per track

For a single length-one segment with vacuum incident flux, ``sigma_t = 2`` and
``source = 4``, the exact outgoing angular flux is
``2 * (1 - exp(-2))`` and the exact segment-average flux is ``1 + exp(-2)``.

Analytic Quadratic Slices And Projections
-----------------------------------------

Detran exposes a native analytic feature layer for quadratic surfaces.  It is
separate from tracking: the feature layer produces exact two-dimensional conics
from plane slices and orthographic projections, while CSG classification and
tracking remain the source of truth for material regions and track segments.
The Python CSG facade keeps lightweight metadata for spheres, spheroids, and
ellipsoids created with ``CSGModel3D.add_sphere()``,
``CSGModel3D.add_spheroid()``, and their ``box_minus_*`` counterparts, then
uses the native quadratic feature routines to return user-facing ``Conic2D``
objects.

A quadratic surface can be written in homogeneous coordinates as

.. math::

   x^T Q x = 0, \qquad x = [X, Y, Z, 1]^T .

For a plane slice, choose a plane basis

.. math::

   p(u, v) = p_0 + u e_1 + v e_2

and substitute it into the quadratic:

.. math::

   p(u, v)^T Q p(u, v) = 0 .

The result is a two-dimensional conic.  For an axis-aligned spheroid,

.. math::

   \left(\frac{x-c_x}{r_x}\right)^2 +
   \left(\frac{y-c_y}{r_y}\right)^2 +
   \left(\frac{z-c_z}{r_z}\right)^2 = 1 ,

an ``xy`` slice at ``z = z_0`` is

.. math::

   \left(\frac{x-c_x}{r_x}\right)^2 +
   \left(\frac{y-c_y}{r_y}\right)^2 =
   1 - \left(\frac{z_0-c_z}{r_z}\right)^2 .

If the right-hand side is positive, the slice is an ellipse or circle.  If it is
zero, the slice is a tangent point.  If it is negative, the plane misses the
spheroid.

For an orthographic projection, use a projection direction ``d``:

.. math::

   p(u, v, t) = p_0 + u e_1 + v e_2 + t d .

Substitution gives a quadratic in ``t``.  Points on the projection footprint are
those for which the ray has a real intersection; the silhouette boundary is
where the discriminant is zero.  For axis-aligned spheroids projected onto
coordinate planes this reduces to the expected ellipse, such as

.. math::

   \left(\frac{x-c_x}{r_x}\right)^2 +
   \left(\frac{y-c_y}{r_y}\right)^2 = 1

for the ``xy`` projection.

Python Usage
------------

The Python API returns these analytic boundaries as ``Conic2D`` objects.  A
``Conic2D`` stores the coordinate plane, axis labels, coefficients for

.. math::

   A u^2 + B u v + C v^2 + D u + E v + F = 0,

plus center, semi-axes, bounds, and sampling helpers.

.. code-block:: python

   import detran as dt

   model = (
       dt.CSGModel3D(1.0, 1.0, 1.0)
       .add_spheroid(7, 0.5, 0.5, 0.5, 0.49, 0.245, 0.1225)
       .add_box_minus_spheroid(
           3, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0,
           0.5, 0.5, 0.5, 0.49, 0.245, 0.1225
       )
   )

   # Exact midplane ellipse in real x-y coordinates.
   ellipse = model.quadratic_slices("xy", 0.5)[0]
   assert ellipse.axis_labels == ("x", "y")
   assert ellipse.center == (0.5, 0.5)
   assert ellipse.axes == (0.49, 0.245)

   # Exact orthographic footprints for feature clustering.
   xy_footprint = model.quadratic_projections("xy")[0]
   xz_footprint = model.quadratic_projections("xz")[0]

   # Rectilinear mesh hints from projection extrema, clipped to the model box.
   coordinates = model.quadratic_projection_coordinates("xy")
   print(coordinates["u"])  # x candidates
   print(coordinates["v"])  # y candidates

   # Standalone analytic SVG products.
   svg = model.quadratic_slice_svg("xy", 0.5)

These conics are feature hints, not a replacement for CSG truth queries.
``region_at()``, ``material_at()``, sampled slices, and trackers still go
through the native C++ geometry.

Feature Projections Versus Flattened Tracking
---------------------------------------------

An analytic projection is not the same thing as flattening a 3-D transport
problem into a 2-D tracking problem.  Projection answers geometric questions:
where does a quadratic surface slice a plane, what is its footprint on a
coordinate plane, and which real coordinates are useful as visualization or mesh
features?

A flattened 2-D tracker can be much cheaper than a 3-D tracker because, for a
spacing ``h``, a 2-D track family scales like ``O(1/h)`` rays per direction
while the 3-D lattice scales like ``O(1/h^2)`` rays per direction.  That speedup
is only physically meaningful when the material assignment is homogeneous along
the collapsed axis or when the user supplies an explicit collapse policy, such
as volume-fraction mixing or dominant material selection.  Until such policies
are part of the API, analytic projections should be treated as deterministic
feature products for visualization, rectilinear mesh seeding, AMR hints, and
unstructured meshing inputs.
