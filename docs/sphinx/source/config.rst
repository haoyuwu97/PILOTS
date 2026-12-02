Configuration
=============

PILOTS is configured with an INI file.
A typical layout is:

.. code-block:: ini

   [general]
   input = dump.lammpstrj
   dt = 0.01
   output_dir = ./out

   [groups]
   ...

   [measure.msd]
   type = msd
   enabled = true
   group = all

[general]
---------

``input``
   Path to the trajectory file. Select its reader with ``input_format``.

``input_format``
   Defaults to ``lammps``. The engine-neutral ``pilots_frames_v1`` reader uses a
   header that declares length units, integration timestep and species. See
   :doc:`portable-frames`.

``dt``
   Duration of one integrator timestep. A separation of 600 integration steps
   at 2 fs per step is 1.2 ps. For LAMMPS, set ``dt = 2e-15`` for output
   in seconds. The portable reader takes this value from the file and checks
   agreement if the configuration also supplies it.

``expected_timestep_stride``
   Optional positive integer. Set this to the number of integration steps
   between adjacent records when the exported trajectory has a known uniform
   save interval. PILOTS checks the actual step IDs against it. For an
   intentionally irregular selection, omit this key. Step IDs must still
   increase throughout the input. See :doc:`trajectory-time`.

``expected_frame_count``
   Optional positive integer for an offline input. Use the total number of
   frames in the exported file, including frames outside a measure's window.
   This supplies the count to measures with an implicit end and lets PILOTS
   check for missing or extra frames at the ends of a regular sequence.
   See :doc:`trajectory-time` for verification and single-pass settings.

``output_dir``
   Directory for text outputs, ``results.json``, and checkpoints.

``follow``
   If true, PILOTS blocks at EOF and waits for new frames appended to the dump file.

``flush_every_frames`` / ``flush_every_seconds``
   Periodic partial output and ``results.json`` updates during long runs.

``checkpoint_out`` / ``resume_from``
   Binary checkpointing and resume.

Measures
--------

Each measure is configured in a section named ``[measure.<instance>]``.
At minimum, define:

``type``
   The registered measure type, for example ``msd``.

``enabled``
   Whether the measure is active.

Common measure-level keys include ``group``, ``topo_group``, ``combine``, ``output``,
``frame_start``, and ``frame_end``.

See also: :doc:`groups`, :doc:`topology`, :doc:`mapping`, and :doc:`measures-reference`.
