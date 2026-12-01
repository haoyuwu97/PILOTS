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
Only a complete, accepted frame advances the reader's checkpoint offset.

Flush
-----

Results are periodically flushed to output files and ``results.json`` using atomic write patterns.

Checkpoint/resume
-----------------

Use ``general.checkpoint_out`` to write state and ``general.resume_from`` to continue a killed job.
Resuming a stateful observable additionally requires its measure implementation
to save and restore the accumulated state.
