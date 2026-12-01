Quickstart
==========

This page is the shortest path from a fresh checkout to a validated run.
If you are new to PILOTS, build the executable, validate a small config, then move to
:doc:`config`, :doc:`groups`, and :doc:`measures-reference`.

Build
-----

PILOTS uses CMake.

.. code-block:: bash

   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
   cmake --build build -j

The executable will be available as ``build/pilots`` on single-configuration
generators. For an installation shared by several projects, run:

.. code-block:: bash

   cmake --install build --prefix "$PWD/install" --config Release
   ./install/bin/pilots --list-measures
   cmake -S tests/installed_consumer -B consumer-build -DCMAKE_PREFIX_PATH="$PWD/install"
   cmake --build consumer-build --config Release

The external project uses these CMake commands:

.. code-block:: cmake

   find_package(PILOTS 0.2 CONFIG REQUIRED)
   add_executable(consumer main.cpp)
   target_link_libraries(consumer PRIVATE PILOTS::core)

The imported target provides headers, the C++20 requirement, compiled
measure registrations and, when enabled, the OpenMP dependency. The
installed executable is also available as the target ``PILOTS::pilots``.
Set ``PILOTS_ENABLE_OPENMP=OFF`` when configuring a serial installation.
The relocation test moves the installation to a second prefix before
building and running an external client:

.. code-block:: bash

   python3 tests/installed_package.py build --config Release

The current development CLI identifies itself as ``0.2.0-dev1``. CMake
matches package requests within the same major and minor series. Projects
that compiled the earlier inline registry should rebuild their measures
and link the exported library target. The Python distribution
``pilotsio`` installs separately with ``python -m pip install ./python``.
Point ``PILOTS_BIN`` at the installed executable or add its directory to
your path before launching an analysis from Python.

Run
---

PILOTS is configured with an INI file.

.. code-block:: bash

   ./build/pilots --config path/to/run.ini

Useful first-run commands:

* List the currently registered measure types:

  .. code-block:: bash

     ./build/pilots --list-measures

* Validate a configuration before processing the trajectory:

  .. code-block:: bash

     ./build/pilots --config run.ini --validate-config

* Run with an explicit thread count:

  .. code-block:: bash

     ./build/pilots --config run.ini --threads 8

View the manual
---------------

This repository contains a prebuilt manual under ``docs/manual/``.
Open ``docs/manual/index.html`` in a browser.

Rebuild the manual locally
--------------------------

To rebuild the HTML manual with Sphinx:

.. code-block:: bash

   python -m pip install -r docs/sphinx/requirements.txt
   sphinx-build -b html docs/sphinx/source docs/manual

Python integration
------------------

If you prefer a Python-first workflow for config generation and result loading, see :doc:`python`.
