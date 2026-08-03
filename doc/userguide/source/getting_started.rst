Getting Started
===============

The Python API builds typed problem descriptions and compiles them to the
``InputDB`` structure used internally by Detran. The raw SWIG bindings remain
available, but most scripts should start from the higher-level helpers.

Diffusion Eigenvalue Solve
--------------------------

.. code-block:: python

   import detran as dt

   materials = (
       dt.MaterialTable(groups=1)
       .add(
           "fuel",
           sigma_t=[1.0],
           diffusion=[1.2],
           sigma_f=[0.25],
           chi=[1.0],
       )
       .build()
   )

   mesh = dt.CartesianMesh.from_coarse(
       x=[0.0, 10.0],
       xdiv=[20],
       materials=["fuel"],
       material_map=materials,
   )

   problem = dt.DiffusionEigenvalue(
       mesh=mesh,
       materials=materials,
       boundary=("reflect", "vacuum"),
       solver=dt.EigenSolver.arnoldi(
           inner=dt.LinearSolver.gmres(rtol=1.0e-8, atol=1.0e-8),
       ),
   )

   result = problem.solve()
   print(result.keff)

Input Database Access
---------------------

Each high-level problem object can still expose the generated ``InputDB`` for
advanced workflows:

.. code-block:: python

   input_db = problem.to_input_db()
   raw_solver = problem.create_raw_solver()

Use ``input_overrides`` or explicit solver databases when a workflow still needs
options that are not yet represented by typed convenience arguments.

The :doc:`solver_options` page explains how solver fields become ``InputDB``
keys and which C++ layer consumes each key.
