Solver Options
==============

Detran's Python API has two solver layers. Most naming confusion comes from
mixing them:

* The top-level Detran solver selects the transport or diffusion algorithm that
  builds the physics operator.
* The nested Callow solver selects the linear or eigenvalue kernel used by that
  algorithm.

For example, ``EigenSolver.arnoldi()`` writes ``eigen_solver = "arnoldi"`` at
the top level, so :code:`EigenvalueManager` creates the Detran
:code:`EigenArnoldi` wrapper. By default it also writes
``eigen_solver_db.eigen_solver_type = "gd"``, so the wrapper uses Callow's
generalized Davidson eigensolver. In other words, "arnoldi" names the Detran
outer wrapper, not necessarily the inner eigensolver kernel.

Propagation Order
-----------------

High-level problem objects compile to ``InputDB`` in a predictable order:

1. Base problem fields write ``number_groups``, ``dimension``,
   ``problem_type``, ``equation``, and boundary keys such as ``bc_left``.
2. ``inner`` and ``outer`` :class:`IterationSolver` objects write top-level
   iteration keys such as ``inner_solver`` and ``outer_tolerance``.
3. ``solver`` :class:`EigenSolver` objects write top-level eigenvalue keys and
   nested solver databases.
4. ``quadrature`` writes top-level quadrature keys.
5. ``solver_databases`` writes or replaces nested databases such as
   ``inner_solver_db``, ``outer_solver_db``, and ``eigen_solver_db``.
6. ``input_overrides`` writes last and can replace top-level scalar keys or
   whole nested ``InputDB`` objects.

Eigenvalue Solvers
------------------

.. list-table::
   :header-rows: 1
   :widths: 24 22 22 32

   * - Python API
     - Top-level key
     - Nested key
     - C++ use
   * - ``EigenSolver.power_iteration()``
     - ``eigen_solver = "PI"``
     - ``eigen_solver_type = "power"``
     - ``EigenvalueManager`` creates ``EigenPI``.
   * - ``EigenSolver.arnoldi()``
     - ``eigen_solver = "arnoldi"``
     - ``eigen_solver_type = "gd"`` by default
     - ``EigenArnoldi`` builds an eigen-operator and asks
       ``EigenSolverCreator`` for the nested Callow solver.
   * - ``EigenSolver.diffusion()``
     - ``eigen_solver = "diffusion"``
     - ``eigen_solver_type = "gd"`` by default
     - ``EigenDiffusion`` requires a diffusion discretization and uses the
       nested Callow solver.
   * - ``EigenSolver.slepc()``
     - ``eigen_solver = "arnoldi"`` unless ``method`` is supplied
     - ``eigen_solver_type = "slepc"``
     - ``EigenSolverCreator`` creates ``SlepcSolver`` when Detran was built
       with SLEPc.
   * - ``EigenSolver(method="GD", algorithm="gd")``
     - ``eigen_solver = "GD"``
     - forced to ``eigen_solver_type = "gd"``
     - ``EigenGD`` builds a generalized problem directly. It requires the
       multigroup transport solver to be GMRES.

The default for :class:`DiffusionEigenvalue` is ``EigenSolver.arnoldi()``. That
means the default diffusion eigenvalue path is the Detran Arnoldi wrapper with
Callow generalized Davidson unless the user changes ``algorithm``.

Callow eigensolver options are placed in ``eigen_solver_db``:

.. list-table::
   :header-rows: 1
   :widths: 24 26 50

   * - Python field or option
     - InputDB key
     - Meaning
   * - ``algorithm``
     - ``eigen_solver_type``
     - Callow backend: ``power``, ``gd``, ``slepc``, or ``eispack``.
   * - ``tolerance``
     - ``eigen_solver_tol``
     - Convergence tolerance passed to the Callow eigensolver.
   * - ``max_iters``
     - ``eigen_solver_maxit``
     - Maximum Callow eigensolver iterations.
   * - ``monitor_level``
     - ``eigen_solver_monitor_level``
     - Callow eigensolver residual output level.
   * - ``number_values``
     - ``eigen_number_values``
     - Number of eigenvalues requested from SLEPc.
   * - ``subspace_size``
     - ``eigen_solver_subspace_size``
     - Davidson or dense eigensolver subspace size.
   * - ``slepc_type`` or ``eigen_solver_slepc_type``
     - ``eigen_solver_slepc_type``
     - SLEPc EPS type such as ``krylovschur`` or ``arnoldi``.

Top-level eigenvalue options are consumed by Detran's eigen wrappers before the
Callow kernel is created:

.. list-table::
   :header-rows: 1
   :widths: 24 28 48

   * - Python field
     - InputDB key
     - Meaning
   * - ``method``
     - ``eigen_solver``
     - Selects ``PI``, ``arnoldi``, ``diffusion``, ``cmfd``, or ``GD`` in
       ``EigenvalueManager``.
   * - ``max_iters``
     - ``eigen_max_iters``
     - Maximum iterations for Detran's eigen wrapper.
   * - ``tolerance``
     - ``eigen_tolerance``
     - Tolerance for Detran's eigen wrapper.
   * - ``monitor_level``
     - ``eigen_print_level``
     - Detran wrapper print level.
   * - ``print_interval``
     - ``eigen_print_interval``
     - Detran wrapper print interval.
   * - ``top_options``
     - ``eigen_*``
     - Escape hatch for additional top-level eigen wrapper keys.

Transport Iteration Solvers
---------------------------

The :class:`IterationSolver` class configures Detran's source-iteration and
multigroup iteration loops. It does not create a Callow solver by itself unless
the selected loop later asks for one.

.. list-table::
   :header-rows: 1
   :widths: 24 26 50

   * - Python API
     - InputDB keys
     - C++ use
   * - ``IterationSolver.source_iteration()``
     - ``inner_solver = "SI"``
     - ``WGSolverSI`` performs within-group source iteration.
   * - ``IterationSolver.gmres()``
     - ``inner_solver = "GMRES"`` or ``outer_solver = "GMRES"``
     - ``WGSolverGMRES`` or ``MGSolverGMRES`` creates a Callow linear solver
       from the matching nested database.
   * - ``IterationSolver.gauss_seidel()``
     - ``outer_solver = "GS"``
     - ``MGSolverGS`` performs group-wise Gauss-Seidel iteration.
   * - ``IterationSolver(method="CMFD")``
     - ``outer_solver = "CMFD"``
     - ``MGSolverCMFD`` performs CMFD-accelerated multigroup iteration.

Iteration fields propagate by prefix. For ``inner`` the prefix is ``inner_``;
for ``outer`` it is ``outer_``.

.. list-table::
   :header-rows: 1
   :widths: 24 30 46

   * - Python field
     - InputDB key
     - Meaning
   * - ``method``
     - ``inner_solver`` or ``outer_solver``
     - Selects the Detran iteration loop.
   * - ``tolerance``
     - ``inner_tolerance`` or ``outer_tolerance``
     - Loop convergence tolerance.
   * - ``max_iters``
     - ``inner_max_iters`` or ``outer_max_iters``
     - Loop iteration cap.
   * - ``print_level``
     - ``inner_print_level`` or ``outer_print_level``
     - Loop print level.
   * - ``print_interval``
     - ``inner_print_interval`` or ``outer_print_interval``
     - Loop print interval.
   * - ``options``
     - ``inner_*`` or ``outer_*``
     - Escape hatch for additional loop options, such as
       ``outer_krylov_group_cutoff``.

Linear Solvers
--------------

The :class:`LinearSolver` class configures Callow linear solves. It is compiled
to a nested ``InputDB`` and consumed by ``LinearSolverCreator``.

.. list-table::
   :header-rows: 1
   :widths: 24 28 48

   * - Python field or option
     - InputDB key
     - Meaning
   * - ``method``
     - ``linear_solver_type``
     - Callow backend: ``richardson``, ``jacobi``, ``gauss-seidel``, ``sor``,
       ``gmres``, or ``petsc``.
   * - ``atol``
     - ``linear_solver_atol``
     - Absolute tolerance.
   * - ``rtol``
     - ``linear_solver_rtol``
     - Relative tolerance.
   * - ``max_iters``
     - ``linear_solver_maxit``
     - Linear iteration cap.
   * - ``restart``
     - ``linear_solver_gmres_restart``
     - GMRES restart length.
   * - ``monitor_level``
     - ``linear_solver_monitor_level``
     - Linear residual output level.
   * - ``monitor_diverge``
     - ``linear_solver_monitor_diverge``
     - Enable divergence monitoring.
   * - ``options``
     - ``linear_solver_*``, ``pc_*``, ``petsc_*``, ``ilu_*``
     - Escape hatch for Callow and PETSc preconditioner settings.

Common PETSc options include:

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - InputDB key
     - Meaning
   * - ``pc_type = "petsc_pc"``
     - Use a native PETSc preconditioner instead of a Callow shell
       preconditioner.
   * - ``petsc_pc_type = "none"``
     - Disable PETSc preconditioning.
   * - ``petsc_pc_type = "ilu"``
     - Use PETSc ILU. ``petsc_pc_factor_levels`` controls the fill level.
   * - ``petsc_pc_type = "lu"``
     - Use PETSc LU.
   * - ``pc_type = "ilu0"`` or ``"jacobi"``
     - Use Callow ILU0 or Jacobi as a PETSc shell preconditioner.
   * - ``pc_side``
     - Select left or right preconditioning. Detran uses ``1`` for left and
       ``2`` for right.

Time Integration
----------------

The :class:`TimeStepper` class configures Detran's transient transport
time-discretization keys.  It is consumed by :class:`TimeDependentProblem` and
by ``time_dependent_input``.

.. list-table::
   :header-rows: 1
   :widths: 24 30 46

   * - Python API
     - InputDB keys
     - Meaning
   * - ``TimeStepper.imp()``
     - ``ts_scheme = IMP``
     - Implicit midpoint rule.
   * - ``TimeStepper.bdf(order)``
     - ``ts_scheme = BDF1`` through ``BDF6``
     - Backward differentiation formula of order 1 through 6.
   * - ``step_size``
     - ``ts_step_size``
     - Fixed time-step size.
   * - ``final_time``
     - ``ts_final_time``
     - Requested final time.  The C++ stepper rounds up to a whole number of
       fixed steps, subject to ``max_steps``.
   * - ``max_steps``
     - ``ts_max_steps``
     - Maximum number of time steps.
   * - ``max_iters``
     - ``ts_max_iters``
     - Maximum nonlinear or fixed-point iterations per step.
   * - ``tolerance``
     - ``ts_tolerance``
     - Per-step convergence tolerance.
   * - ``monitor_level``
     - ``ts_monitor_level``
     - C++ monitor gate/output level.  When omitted, the C++ default is used.
       Setting this to ``0`` disables monitor callbacks, including Python
       transient history collection.
   * - ``no_extrapolation``
     - ``ts_no_extrapolation``
     - Disable the first-step extrapolation used to start higher-order BDF
       methods.
   * - ``discrete``
     - ``ts_discrete``
     - Use angular-flux synthetic source treatment instead of scalar moment
       treatment.
   * - ``store_angular_flux``
     - ``store_angular_flux``
     - Store angular fluxes in the raw state when the selected solver path
       supports it.

``TimeDependentProblem.solve()`` can create its own steady-state eigenvalue
initial condition, run the matching ``Time1D``, ``Time2D``, or ``Time3D`` raw
stepper, attach additional time-dependent external sources, and return a
``TimeDependentResult``.  Its optional ``TransientHistory`` records accepted
time samples as scalar flux vectors by group over mesh cells, plus precursor
fields when precursors are active.

Nested Solver Databases
-----------------------

Nested solver databases are the bridge between Detran loops and Callow kernels:

.. list-table::
   :header-rows: 1
   :widths: 24 36 40

   * - Database key
     - Created by
     - Consumed by
   * - ``inner_solver_db``
     - ``solver_databases`` or advanced overrides
     - ``WGSolverGMRES`` when ``inner_solver = "GMRES"``.
   * - ``outer_solver_db``
     - ``EigenSolver.inner`` or ``solver_databases``
     - ``MGSolverGMRES`` when ``outer_solver = "GMRES"``.
   * - ``eigen_solver_db``
     - ``EigenSolver``, ``SolverDatabase``, or ``solver_databases``
     - ``EigenArnoldi``, ``EigenDiffusion``, ``EigenCMFD``, and ``EigenGD``.
   * - ``eigen_solver_pc_db``
     - ``solver_databases``
     - Preconditioner database passed to Callow by ``EigenGD``.
   * - ``inner_pc_db`` and ``outer_pc_db``
     - ``solver_databases``
     - DSA, MGDSA, MGCMDSA, and MGTCDSA preconditioners.

If a GMRES loop does not receive a matching nested database, the C++ code
creates one from the loop-level tolerance, maximum iteration count, and print
level. Supplying a :class:`LinearSolver` writes those nested settings
explicitly, which overrides the C++ fallback defaults.

Implementation Trace
--------------------

The option path is concentrated in a few source files:

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - File
     - Role
   * - ``pydetran/detran_user.py``
     - Compiles typed Python objects to top-level and nested ``InputDB`` keys.
   * - ``source/src/solvers/EigenvalueManager.cc``
     - Reads ``eigen_solver`` and creates ``EigenPI``, ``EigenArnoldi``,
       ``EigenDiffusion``, ``EigenCMFD``, or ``EigenGD``.
   * - ``source/src/solvers/eigen/Eigensolver.cc``
     - Reads top-level ``eigen_max_iters``, ``eigen_tolerance``,
       ``eigen_print_level``, and ``eigen_print_interval``.
   * - ``source/src/solvers/eigen/EigenArnoldi.cc``
     - Reads ``eigen_solver_db`` and delegates to Callow's
       ``EigenSolverCreator``.
   * - ``source/src/solvers/eigen/EigenDiffusion.cc``
     - Reads ``eigen_solver_db`` and creates the Callow eigensolver for the
       diffusion generalized eigenproblem.
   * - ``source/src/solvers/eigen/EigenGD.cc``
     - Reads ``eigen_solver_db`` and ``eigen_solver_pc_db``, forces
       ``eigen_solver_type = "gd"``, and optionally installs MG preconditioners.
   * - ``source/src/callow/solver/EigenSolverCreator.cc``
     - Reads ``eigen_solver_*`` keys and creates ``PowerIteration``,
       ``Davidson``, ``SlepcSolver``, or ``Eispack``.
   * - ``source/src/solvers/mg/MGSolver.cc``
     - Reads ``outer_*`` loop controls.
   * - ``source/src/solvers/wg/WGSolver.cc``
     - Reads ``inner_*`` loop controls.
   * - ``source/src/solvers/mg/MGSolverGMRES.cc``
     - Reads ``outer_solver_db`` and multigroup preconditioner keys.
   * - ``source/src/solvers/wg/WGSolverGMRES.cc``
     - Reads ``inner_solver_db`` and within-group preconditioner keys.
   * - ``source/src/callow/solver/LinearSolverCreator.cc``
     - Reads ``linear_solver_*`` keys and creates the Callow linear solver.
   * - ``source/src/callow/solver/PetscSolver.cc``
     - Reads ``pc_*`` and ``petsc_*`` keys after a PETSc linear solver is
       selected.

Examples
--------

Use the default Detran Arnoldi wrapper with generalized Davidson:

.. code-block:: python

   solver = dt.EigenSolver.arnoldi(
       tolerance=1.0e-7,
       subspace_size=40,
       inner=dt.LinearSolver.gmres(rtol=1.0e-10, max_iters=2000),
   )

Use the Detran Arnoldi wrapper with SLEPc Krylov-Schur:

.. code-block:: python

   solver = dt.EigenSolver.slepc(
       slepc_type="krylovschur",
       tolerance=1.0e-9,
       number_values=1,
   )

Use the direct transport generalized Davidson wrapper:

.. code-block:: python

   solver = dt.EigenSolver(method="GD", algorithm="gd")
   outer = dt.IterationSolver.gmres(tolerance=1.0e-8, max_iters=100)

   problem = dt.EigenvalueProblem(
       mesh=mesh,
       materials=materials,
       equation="dd",
       solver=solver,
       outer=outer,
   )
