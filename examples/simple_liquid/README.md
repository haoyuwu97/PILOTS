# Coordination across a tilted liquid cell

This manufactured, single-species fixture exercises a liquid coordination analysis in a fully periodic cell. The three atom IDs and the two frames are prescribed. Coordinates and cutoffs use ångströms.

From the repository root, run the installed CLI.

```sh
pilots --config examples/simple_liquid/coordination.ini
```

Read the last row of `examples/simple_liquid/results/rdf.dat`. Its upper shell edge is 3.2 Å, its cumulative coordination is 1/3 and its frame count is 2.

In frame 0 the Cartesian displacement between atoms 1 and 2 is (4, 2.88, 0) Å. Subtracting the periodic cell vector (4, 6, 0) Å gives a separation of 3.12 Å. Both atoms therefore have one neighbor inside the cutoff. In frame 1 their nearest separation is 3.70 Å and the contact disappears. Atom 3 lies 4 Å away along the third axis in both frames. Averaging the integer neighbor counts over all three atoms and both frames gives the reference value.

The cutoff lies inside half the shortest lattice-vector length (about 3.61 Å). Spherical-shell normalization applies throughout this example. The fixture tests a geometric observable. Estimating a liquid RDF or its sampling uncertainty requires a physical trajectory.
