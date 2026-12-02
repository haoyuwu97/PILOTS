Streaming & Restart
===================

PILOTS is designed to run robustly on long HPC jobs.

Follow mode
-----------

If ``general.follow=true``, the LAMMPS dump reader waits for additional data
instead of failing at EOF. This supports real-time analysis while LAMMPS is still writing.
An atom row in a growing file is complete when its terminating newline arrives.

Atom identity
-------------

The first frame establishes the canonical atom ID order. Each later frame must
contain each of those integer IDs exactly once. Row order may change. The reader
aligns coordinates and extra fields by ID and rejects duplicate, unknown, or
malformed IDs. With a fixed atom count, a duplicate also implies a missing atom.
For a LAMMPS input containing ``type`` or ``mol`` (also spelled
``molecule``), each supplied value must remain fixed for its atom ID.
PILOTS checks these fields on each frame, including rows in a different
order. ``allow_header_change`` permits changes to optional extra columns
while preserving these identity requirements. A change in species or
molecule membership ends the run with an error identifying the affected atom.
Streams without these columns retain their usual support for measures
that do not need them.

For a reactive or retyped trajectory, restrict a fixed-topology analysis
to an interval with constant identities. Preserve the original parent
and step range when reporting a segment. If earlier results used a type
or molecule selection and the assignments may have changed, recheck the
original dump. Older releases could silently reuse the first assignments.
Only a complete, accepted frame advances the reader's checkpoint offset.

Flush
-----

Results are periodically flushed to output files and ``results.json`` using atomic write patterns.

Checkpoint/resume
-----------------

Checkpointing is optional. Every enabled measure instance must support it
when either checkpoint setting is present with a nonempty value. The bundled
``msd`` supports ``correlator=exact`` and ``correlator=multitau``.
``charge_displacement`` supports ``correlator=exact``. Other bundled measures,
including ``conductivity_einstein`` and ``alpha2``, require both settings
to be omitted.
An unsupported instance causes the whole checkpoint request to fail before
measure output is written. Each measure descriptor in ``results.json``
reports ``supports_checkpoint``.

Set both paths in the existing ``[general]`` section to use one configuration
for the first run and subsequent restarts:

.. code-block:: ini

   [general]
   checkpoint_out = state.bin
   resume_from = state.bin

Relative checkpoint paths resolve under ``output_dir``. With matching paths,
a missing file starts the analysis at frame zero. A separately named resume
file must already exist. The runner saves state at each configured flush and
at normal completion. After interruption, rerun ``pilots --config run.ini`` to
continue from the last saved frame.

For a dump that grows *between* runs, set a fixed, inclusive ``frame_end``
in each exact measure before the first run. For a completed export with a
known frame inventory, ``general.expected_frame_count`` can supply the window
end instead. Set ``flush_every_frames`` or ``flush_every_seconds`` to save
intermediate checkpoints. See :doc:`trajectory-time` for count verification.
For a continuously growing dump with ``follow=true``, use multitau MSD.
Exact correlation requires offline input. The FFT correlator is unimplemented.

Charge displacement and MSD can share a checkpoint in a native LAMMPS run.
The charge measure saves its selected particles and charges, coordinate
history and lag accumulators. A restart includes pairs that span the
checkpoint in both the collective and self moments. For example, splitting
ten frames after the fifth frame gives 25 pairs across the split out of 45
possible pairs at positive lags. Processing the halves separately would
omit these pairs. Reserve checkpoint space for the exact history of each
measure. Earlier builds without charge recovery cannot restore this state.

Version 6 and migration
-----------------------

A v4 or later checkpoint records a running checksum through the last complete frame.
On restart the reader rereads that prefix once and verifies it before
consuming appended frames. Truncation or an edit inside the prefix raises an
error. Keep the same input path, topology and mapping. Of the parsed INI
settings, only ``general.checkpoint_out`` and ``general.resume_from`` may
change. For example, resume from ``state.bin`` and write to ``next.bin`` to
retain the previous checkpoint.

Versions 1–3 require the original configuration file byte for byte and an
eligible measure with restorable state. Mapping requires v3 or newer.
Legacy checkpoints lacked a source checksum and frame statistics.
``run.resume_source_check`` records ``legacy_no_stored_checksum`` on migration,
and ``run.inherited_unverified_source`` remains true in subsequent checkpoints.
A later restart can verify the bytes seen at migration. Checking that these
match the original input requires an independent source fingerprint.

Version 5 also records that the writer checked the time order of complete frames.
The current reader accepts valid older histories. If an older checkpoint has
a missing or partial frame audit, migration reads the prefix to reconstruct
its timeline and run-level statistics. The original sampling and source
verification limits still apply. A legacy checkpoint whose timeline starts
at the minimum signed 64-bit step must be rebuilt from its source. Older
correlators used that step as an empty-buffer marker. An old exact-correlator
checkpoint reconstructs lag-duration bounds once from its saved sequence of
steps. Allow time proportional to its original number of contributing pairs.

Once the prefix is accepted, ``run.frame_stats`` includes both sides of the
restart. Dynamic-selection audits describe the current invocation, as recorded
in ``run.dynamic_selection_audit_scope``. A new checkpoint requires a reader
that supports v6. Keep the original checkpoint during migration.

For native LAMMPS inputs, the v6 writer checks stable per-ID type and molecule
assignments as it reads each frame. Resuming v1–5 decodes the saved prefix
once using the current reader, also checking its saved checksum when available.
A changed assignment inside that prefix stops migration before any new
measure output or checkpoint is written. Consistent files can continue from
their saved observables. Subsequent v6 resumes verify the source digest and
validate assignments in the appended frames.
