Portable trajectory input
=========================

Use the built-in ``pilots_frames_v1`` reader when an external engine or analysis
program can supply atom identities, unwrapped Cartesian coordinates and the cell
at each saved step. Set ``[general] input_format = pilots_frames_v1`` and set
``input`` to the trajectory path. Runs without an input format continue to use
the LAMMPS dump reader.

File layout
-----------

This manufactured example represents one tracer at two integration steps.
Header keys and records appear in the order shown. Whitespace separates fields.

.. code-block:: text

   PILOTS_FRAMESET 1
   length_unit nm
   step_seconds 2e-15
   model_id tracer_v1
   parent_id cube_01
   protocol_id translation
   coordinates unwrapped_cartesian
   pbc xyz
   species 1
   TYPE 7 tracer
   columns id type xu yu zu
   FRAME 0 1
   BOX 0 2 0 2 0 2 0 0 0
   41 7 0.1 0 0
   FRAME 100 1
   BOX 0 2 0 2 0 2 0 0 0
   41 7 0.3 0 0

The displacement is 2 Å over 0.2 ps. The header accepts ``nm`` or
``angstrom``. The reader converts coordinates, box lengths and tilts to Å
before evaluating selections and measures. The header gives the duration of
one integrator step in seconds. Omit ``[general] dt`` to use this value.
An explicitly configured ``dt`` must agree. Actual saved step IDs define time
lags. A configured ``expected_timestep_stride`` additionally checks the cadence.

Each ``BOX`` contains true Cartesian bounds
``xlo xhi ylo yhi zlo zhi`` and restricted-triclinic tilts ``xy xz yz``.
For cell lengths Lx, Ly, Lz, the three cell vectors are (Lx, 0, 0),
(xy, Ly, 0) and (xz, yz, Lz). Convert LAMMPS enclosing bounds to the true
cell bounds before writing this format. All three directions are periodic.
The caller supplies unwrapped coordinates. Wrapped positions alone cannot
determine the image history.

A frame contains its declared number of atom rows. IDs are positive integers.
Optional molecule IDs are nonnegative and add the ``mol`` column between
``type`` and ``xu`` in the header and every row. Stable IDs permit row
permutations between frames. Membership, atom types and molecule assignments
must agree throughout the file. Each positive type code maps to a unique
case-sensitive label. For example, ``[groups] mobile = species:tracer`` selects
the declared tracer independently of its local code. See :doc:`groups`.
Model, parent and protocol identifiers are printable ASCII tokens without
whitespace and apply to the whole stream.

The results index records the reader in ``run.input_format`` and source and
analysis units, species map and provenance in ``run.reader_metadata``. The
interchange format carries positions and optional molecule memberships.
Measures requiring bonds, charges or other inputs need those data separately.
The v1 reader supports sequential offline analysis. If a measure requires
a finite range, supply the exported frame count as ``[general] expected_frame_count``
or set an inclusive, zero-based ``frame_end`` for that measure.
Live following and restart from a byte checkpoint are unsupported for this reader.

Python and C++ entry points
---------------------------

The installed Python package exposes ``pilotsio.TrajectoryFrame`` and
``pilotsio.write_frameset``. The writer accepts a frame iterator and publishes
the completed file after validation. For an end-to-end two-format example
with independent geometry and displacement values, see
``examples/ionic_film`` in the source distribution.

To register another format in a C++ application, link to ``PILOTS::core``,
implement ``pilots::ITrajectoryReader`` from ``pilots/io/TrajectoryReader.hpp``
and call ``pilots::ReaderRegistry::instance().add(name, factory)`` before
constructing the normal run. The factory receives the input path and returns
a reader. Implement ``next``, ``tell_offset`` and ``metadata``. Return false
at clean EOF and throw on an invalid offline frame. Document additional
capabilities on the reader. The installed-consumer example
``tests/installed_consumer/registered_reader.cpp`` registers and runs a
third-party reader using only the public SDK.
