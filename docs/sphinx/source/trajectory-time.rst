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
