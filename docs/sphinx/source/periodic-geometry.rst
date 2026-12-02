Periodic geometry
=================

PILOTS uses the boundary flags on each LAMMPS dump frame. It accepts fully
periodic orthorhombic boxes (``ITEM: BOX BOUNDS pp pp pp``) and restricted
triclinic boxes (``ITEM: BOX BOUNDS xy xz yz pp pp pp``). For the latter,
the reader reconstructs the cell origin and edge vectors from the enclosing
bounds and tilt factors. Each frame must supply atom IDs and one complete
coordinate representation from the following list, in preference order.

* ``xu yu zu`` gives unwrapped Cartesian positions.
* ``x y z ix iy iz`` gives Cartesian positions with integer image flags.
* ``xsu ysu zsu`` gives unwrapped fractional positions.
* ``xs ys zs ix iy iz`` gives fractional positions with integer image flags.

For fractional coordinates the reader reconstructs the Cartesian position
using the current frame's origin and three cell vectors. It adds the image
indices exactly once for wrapped coordinates. Unwrapped fractional components
can lie outside the unit interval. A dump containing only ``xs ys zs`` needs
image information to recover atom displacements across periodic faces.

Cutoffs and output distances use the length unit of the box bounds. A native
dump does not declare that unit. Check it against the simulation input. Existing
Cartesian inputs need no conversion. For new runs a suitable LAMMPS output is
``dump traj all custom 100 traj.dump id type xs ys zs ix iy iz``.
Rebuild C++ clients that instantiate ``LammpsDumpReader`` against the updated
headers and library. Raw scaled columns remain available by their dump names.
See the `LAMMPS dump format <https://docs.lammps.org/dump.html>`_ and the
`triclinic box convention <https://docs.lammps.org/Howto_triclinic.html>`_.

Mixed or missing periodic flags, general triclinic ``abc origin`` records,
invalid cell lengths and nonfinite Cartesian coordinates raise input errors.
If an earlier analysis used a header without boundary flags, check the original
simulation boundary settings before exporting the trajectory again. A general
triclinic trajectory requires a consistent transformation of both the cell and
Cartesian vector data to the supported representation.

Declaring native units, species and trajectory provenance
--------------------------------------------------------

Select ``input_format = lammps_metadata_v1`` to analyze a native dump with
the unit style and timestep from the simulation input and the atom-type labels
from its matching topology. Keep the model, morphology parent and protocol
identifiers with the run configuration. The versioned reader reuses the native
streaming and checkpoint paths. A runnable example is provided in
``examples/ionic_film/native.ini``.

.. code-block:: ini

   [general]
   input = reference.dump
   input_format = lammps_metadata_v1

   [lammps_metadata]
   units = metal
   timestep = 0.2
   model_id = ionic-film-fixture-v1
   parent_id = prescribed-slab
   protocol_id = translated-cations

   [lammps_species]
   3 = cation
   7 = anion
   11 = matrix
   20 = solvent

   [groups]
   mobile = species:cation

Supply the duration of one integration step in the stated unit style.
LAMMPS ``real`` uses femtoseconds and ``metal`` uses picoseconds. Both use Å
for length. PILOTS reports the time axis in seconds and retains the original
box length unit. Other numeric dump fields, including velocities, remain in
their source units. Consult the
`LAMMPS unit conventions <https://docs.lammps.org/units.html>`_ when
interpreting measures that use these fields. The adapter accepts the two unit
styles listed here. Split input where the timestep, model, atom typing or
trajectory history changes.

One case-sensitive label is required for every atom type that appears. A label
identifies a single numeric type, so a molecule with multiple atom types may
need a group combining several labels. Obtain the dictionary and identifiers
from the matching source records. A complete but incorrectly assigned
dictionary can pass the type-coverage check.

The result records the declaration source, original unit style and timestep,
seconds per step, atom-type mapping and trajectory identifiers in
``run.reader_metadata``. Include the source input and topology checksums when
handing off molecular data. The existing ``lammps`` format remains available for
files with unknown provenance. In that mode recover any physical time unit
from the original run configuration. Earlier text table headers can say
``seconds per timestep`` even when the results index lists ``simulation_time``.

Distances and contacts
----------------------

Given two positions and a cell matrix whose columns are periodic edge vectors,
``Box::min_image_displacement`` returns a shortest Euclidean displacement
over rigid translations by integer combinations of the cell vectors. In a
skewed cell, rounding each fractional component separately can miss the
nearest image. Contact graphs use the corrected distances for cutoff tests.
At an exact image tie, more than one displacement has the same length.
Extremely ill-conditioned cells and image indices exceeding numerical
resolution may raise a geometry error. A search exceeding one million candidate
probes stops before returning a distance.

The simple-liquid example contains two hand-specified frames. In the first
frame a pair separated by (4, 2.88, 0) Å lies 3.12 Å apart across a periodic
face. Run this example from the repository root to reproduce the contact count.

.. code-block:: bash

   pilots --config examples/simple_liquid/coordination.ini

The output at the 3.2 Å shell edge has cumulative coordination 1/3 over both
frames. Old versions can report zero for this fixture. For earlier tilted-cell
analyses that used a distance cutoff, recheck the pairs near the cutoff with
the updated CLI. Rebuild external C++ clients that compiled the inline Box
methods and relink them with the updated library.

Observable limits
-----------------

A distance algorithm alone does not establish the validity of an observable's
geometric normalization. For an RDF using full spherical-shell volumes, select
a maximum radius at or below half the shortest nonzero lattice-vector length
in every contributing frame. The cylindrical profile currently requires an
orthorhombic geometry. The graph spanning descriptor uses the extent of
wrapped fractional coordinates. A periodic winding statistic would require
an independent implementation.
