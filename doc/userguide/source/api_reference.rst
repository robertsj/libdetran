Python API Reference
====================

The user-facing Python layer is implemented in ``detran_user`` and re-exported
by the generated ``detran`` module. User code should normally import the API as:

.. code-block:: python

   import detran as dt

The reference below documents the typed layer directly so the Sphinx build does
not need to import the compiled SWIG extension.

.. currentmodule:: detran_user

Problem Objects
---------------

.. autoclass:: EigenvalueProblem
   :members:

.. autoclass:: DiffusionEigenvalue
   :members:

.. autoclass:: FixedSourceProblem
   :members:

.. autoclass:: FixedBoundarySource
   :members:

.. autoclass:: TimeDependentProblem
   :members:

.. autoclass:: TimeDependentResult
   :members:

.. autoclass:: TransientHistory
   :members:

.. autoclass:: TimeStepRecord
   :members:

Problem Builders
----------------

.. autofunction:: eigenvalue_input

.. autofunction:: diffusion_eigenvalue_input

.. autofunction:: fixed_source_input

.. autofunction:: time_dependent_input

Solver Configuration
--------------------

See :doc:`solver_options` for how these objects propagate to Detran and Callow
``InputDB`` keys.

.. autoclass:: EigenSolver
   :members:

.. autoclass:: IterationSolver
   :members:

.. autoclass:: LinearSolver
   :members:

.. autoclass:: SolverDatabase
   :members:

Geometry And Materials
----------------------

.. autoclass:: CartesianMesh
   :members:

.. autoclass:: MaterialTable
   :members:

.. autoclass:: MaterialLibrary
   :members:

.. autoclass:: Boundary
   :members:

.. autoclass:: Quadrature
   :members:

CSG, Tracking, And Analytic Features
------------------------------------

.. autoclass:: CSGModel2D
   :members:

.. autoclass:: CSGModel3D
   :members:

.. autoclass:: TrackingDirections2D
   :members:

.. autoclass:: TrackingDirections3D
   :members:

.. autofunction:: mesh_track_product

.. autoclass:: Conic2D
   :members:

.. autofunction:: conics_to_svg

Geometry Product Schemas
------------------------

.. currentmodule:: detran_viz

.. autoclass:: DirectionTable
   :members:

.. autoclass:: TrackTable
   :members:

.. autoclass:: SegmentTable
   :members:

.. autoclass:: TrackProduct
   :members:

.. autoclass:: SliceProduct
   :members:

.. autofunction:: read_track_product_hdf5

.. autofunction:: write_track_product_hdf5

.. autofunction:: read_slice_product_hdf5

.. autofunction:: write_slice_product_hdf5

.. autofunction:: track_product_to_svg

.. autofunction:: track_region_quantity

.. autofunction:: track_region_quantity_to_svg

.. autofunction:: slice_product_to_svg

.. autofunction:: slice_region_quantity

.. autofunction:: slice_region_quantity_to_svg

MOC Product Bridge
------------------

.. currentmodule:: detran_moc

.. autoclass:: StepCharacteristicResult
   :members:

.. autofunction:: vacuum_fixed_source_sweep_2d

Time Integration
----------------

.. currentmodule:: detran_user

.. autoclass:: TimeStepper
   :members:

Results And Errors
------------------

.. autoclass:: Result
   :members:

.. autoexception:: DetranInputError
