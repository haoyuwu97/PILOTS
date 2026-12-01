SDK (L)
=======

The SDK layer wraps the K-layer algorithms and runner plumbing with:

* strongly-typed handles (fields, selections, topology, mapping)
* output builders that automatically populate ``results.json`` descriptors
* stable state IO helpers (checkpoint/resume safety)

This keeps the physical definition of a measure close to the formula, while the platform enforces correctness.

Typical structure
-----------------

PILOTS recommends a *one-translation-unit* measure layout:

.. code-block:: c++

   // src/measures/MyMeasure.cpp
   // 1) caps()
   // 2) create()
   // 3) class MyMeasure : IMeasure
   // 4) static MeasureRegistrar ...

See ``src/measures/template_measure.cpp``.

Opting into checkpoint recovery
-------------------------------

``IMeasure::supports_checkpoint() const`` defaults to ``false``. An existing
measure can keep this default for ordinary analysis and periodic output.
Rebuild external C++ measure binaries against the new headers because the
virtual interface has changed.

Override ``supports_checkpoint()`` only for settings whose full state can be
restored. Implement both ``save_state(std::ostream&) const`` and
``load_state(std::istream&)``. Their defaults raise an error. Serialize
accumulators, correlation history, pending blocks and any output cursor
needed to continue without dropping or repeating data. State headers can use
``sdk::StateWriter`` and ``sdk::StateReader`` to check the format version,
measure identity and configuration fingerprint.

For checkpoint-capable measures, keep construction, ``on_start`` and
``load_state`` free of output writes. The runner calls ``flush_partial``
after it has validated the checkpoint and input, before reading the next frame.

Exercise a checkpoint partway through a nonconstant input and compare the
resumed datasets, sample counts and uncertainties with an uninterrupted run.
``tests/checkpoint_resume.py`` shows this for exact and multitau MSD.
See :doc:`checkpoint-follow` for source checks and output metadata.
