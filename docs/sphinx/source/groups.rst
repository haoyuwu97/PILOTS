Selections
==========

PILOTS supports two selection sources:

* **Atom groups** from ``[groups]`` based on dump fields, regions, id/type/mol, and similar predicates.
* **Topology groups** from ``[topo_groups]`` based on bonds, connectivity, components, and related topology-derived queries.

Both are converted into a per-frame atom set.
Measures can combine them with boolean logic at measure scope.

Atom groups
-----------

Atom groups are defined under ``[groups]``. Example:

.. code-block:: ini

   [groups]
   backbone = type:1
   ions = species:Na,Cl
   salt_layer = selection_mode:dynamic;species:Na,Cl;region:slab,z,0,10

``species:Na,Cl`` selects atoms labelled Na or Cl by the trajectory's
type-to-species dictionary. Labels are case-sensitive. A semicolon adds a
condition: the example above selects ions in the slab and recomputes their
membership each frame. The same species syntax works directly in a measure's
``group`` setting. Commas and semicolons are delimiters in this syntax.
Use a numeric ``type:`` selector for a label containing either delimiter.

The ``pilots_frames_v1`` reader supplies the dictionary. Native LAMMPS dump
groups can use ``type:1,2`` with the type assignments for their own model.
Requesting a species name from a source without a dictionary, or requesting
an undeclared label, gives an error.

Topology groups
---------------

Topology groups are defined under ``[topo_groups]`` and always produce an atom set.
They require topology bonds to be loaded.

.. code-block:: ini

   [topo_groups]
   bonded = atoms_in_any_bond
   big_components = atoms_in_component_size>=100

Measure-level combination
-------------------------

Each measure may specify:

* ``group``: atom-group expression (default: ``all``)
* ``topo_group``: topo-group expression (default: ``all``)
* ``combine``: boolean expression over ``A`` and ``T`` (default: ``A&T``)

The complement operators ``!A`` and ``!T`` are defined with respect to the current frame's atom universe.
Many time-correlation measures additionally require the resulting selection to be **static** across frames.
