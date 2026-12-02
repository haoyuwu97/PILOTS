Trajectory time and lag support
===============================

Read time from the saved integration step and the duration of one step.
An ordinal frame index identifies a record. The elapsed time between two
records is their step difference multiplied by ``general.dt``. Use one
analysis per continuous time origin and per integration timestep duration.

Input timeline
--------------

PILOTS expects strictly increasing integer step IDs in each input. A repeated
step at a concatenation boundary or a decreasing step following a restart
raises an error. Check the two source segments and their time origins before
combining them. Record the original step mapping if you reconstruct a
continuous timeline.

For an export known to contain every 600th integration step, configure

.. code-block:: ini

   [general]
   dt = 2e-15
   expected_timestep_stride = 600

A missing interior saved record will produce a larger step difference and
fail this check. The setting cannot detect missing records before the first
or after the last frame. With irregularly selected input, omit the setting.
The results index records the requested stride under
``run.expected_timestep_stride``, with ``null`` for an unspecified cadence.
A varying interval can be part of the sampling design. A modal stride inferred
from the observed frames cannot establish completeness.

Checking the frame count in one pass
------------------------------------

For a completed export, read the number of full frames from its manifest.
Use the count for the actual file passed to PILOTS. In this example the
manifest lists ten frames at a uniform stride of 600 integration steps.

.. code-block:: ini

   [general]
   expected_frame_count = 10
   expected_timestep_stride = 600

Measures that need the total input size can now use it without a counting
pass. For example, two exact MSD measures with implicit ends will use
zero-based index 9 as their last frame. A measure with an explicit
``frame_end`` retains its own window. The run checks the entire input even
when every requested window ends early. Exact correlation stores the
selected particles' history, so limit the window when memory is constrained.

PILOTS records the declaration in ``run.expected_frame_count``. In the
results index, ``run.frame_count_status`` is ``pending`` until a clean end
of file confirms the count, then ``verified``. A missing or extra frame
causes an error. A partial index or a successful ``--validate-config``
alone cannot confirm completeness. The count check includes frames restored
from a checkpoint. Omit the count for live ``follow`` mode. Without a
declaration the status is ``not_requested``.

Offline runs compute an input fingerprint by default. For the native
``lammps`` and ``lammps_metadata_v1`` formats, PILOTS hashes the raw bytes
as it reads the frames. A new run with a declared frame count needs no
extra counting or hashing pass. At clean EOF, PILOTS checks the file
size, cursor and modification time before publishing the full digest.
The digest includes trailing empty lines. A checkpoint still ends at
the last complete frame, and restart verifies the saved prefix.

Intermediate native results now have
``run.input_fingerprint.hash_computed = false``, even when hashing is on.
Check this flag before using the digest. Setting ``hash_input = false``
disables the published fingerprint and leaves checkpoint verification
enabled. Other offline readers can still need a separate fingerprint
pass. Live follow mode defaults to no full input digest.

For compatibility the ``hash_fnv1a64`` field uses the historical PILOTS
offset basis 1469598103934665603. It differs from the standard FNV-1a
offset. Each byte is XORed into the state before multiplication by
1099511628211 modulo 2 to the power 64. Keep an independent SHA-256
manifest for provenance. Size and timestamp checks can miss changes
that preserve both. Use immutable inputs and compare first and last
step IDs with the manifest. A count and stride alone cannot detect a
shift by one whole time interval.

Exact MSD on irregular frames
-----------------------------

``correlator = exact`` offers three treatments of lag in each MSD measure:

* ``lag_axis = frame`` groups origins by the number of saved records between
  endpoints. For irregular spacing a row can mix several elapsed times.
* ``lag_axis = timestep`` groups origins with the same integration step
  difference. At constant integration timestep duration each row therefore
  has one physical lag.
* ``lag_axis = timebin`` pools elapsed times within configured bins.
  The reported time is the mean over contributing pairs, including after
  optional merging of sparsely populated bins.

For exact MSD, ``min_dtimestep`` and ``max_dtimestep`` are the smallest
and largest observed differences in each row. Multiply them by ``dt`` for
the physical lag range. ``mean_dtimestep`` and ``time`` are pair-weighted
means. ``count_pairs`` counts contributing pairs of frames. Several pairs can
share coordinates, a time origin or a trajectory parent. Independent sampling
uncertainty requires additional information about correlations and replication.

Reading an MSD standard error
-----------------------------

Use ``PilotsResults.load_msd_records`` for a named MSD table with explicit
sampling support. For example, if the measure instance is named ``msd``
and the CLI wrote to ``out``, run

.. code-block:: python

   from pathlib import Path
   from pilotsio import PilotsResults

   results = PilotsResults(Path("out"))
   for row in results.load_msd_records("msd"):
       print(row["time"], row["msd"], row["sem"], row["sem_status"])

* ``disabled`` means ``block_size = 0``. The returned SEM is ``None``.
* ``insufficient_blocks`` means fewer than two complete blocks contributed.
  The returned SEM is ``None``.
* ``block_estimate`` gives the sample standard deviation of the complete
  block means divided by the square root of ``n_blocks``. An estimate of
  zero is retained.

At each lag the MSD averages all contributing pairs. Each complete block
contains ``block_size`` pair contributions. A trailing incomplete block
contributes to the MSD only. When time bins merge, the estimator pools
completed blocks and excludes the partial blocks from each source bin.
Adjacent blocks may cover overlapping time intervals. For example, ten
equally spaced frames give four pairs separated by six sampling intervals.
With two pairs per block there are two complete blocks, yet all four
displacement intervals overlap. Interpreting the block estimate as a
sampling error requires evidence of decorrelation.

This method accepts schema 1.0 MSD archives with a recorded block size.
Read the units, parent and protocol from the run index before combining
observations. Raw tables and the generic table and DataFrame methods retain
the numeric zero placeholder. New MSD descriptors record ``sem_method``,
``sem_min_blocks`` and ``sem_unavailable_value`` under ``params``.

Migration
---------

The two range fields follow the existing seven columns in exact MSD output.
Use the column names in ``results.json`` when consuming results from different
versions. An older archive may contain the mean and count only. Recovering
the extremes requires the original time support. Multi-tau MSD uses coarsened
data and retains its seven-column output. Its integer timestamps at higher
levels come from pairwise decimation. Choose exact timestep grouping when a
measurement must correspond to a particular physical duration.

A worked example with prescribed polymer motion is available under
``examples/nonconducting_polymer``.
