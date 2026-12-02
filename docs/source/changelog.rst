Changelog
=========

Version 0.2.0
-------------

Kokkos and GPU Support
^^^^^^^^^^^^^^^^^^^^^^

- MIAM can build with Kokkos. A new CI job runs the tests with the Kokkos serial back end.
  (`#81 <https://github.com/NCAR/miam/pull/81>`_)
- The rate constants, the equilibrium constants, and the Henry's law constants are plain structs
  and functions, not ``std::function`` objects. ``std::function`` does not work on a GPU.
  (`#82 <https://github.com/NCAR/miam/pull/82>`_)
- The aerosol property providers, the processes, and the constraints can run on a device. They
  use the external model interface of MICM, which calls the functions directly.
  (`#83 <https://github.com/NCAR/miam/pull/83>`_,
  `#84 <https://github.com/NCAR/miam/pull/84>`_)
- New integration tests run on a Kokkos device.
  (`#85 <https://github.com/NCAR/miam/pull/85>`_)

MICM API
^^^^^^^^

- MIAM uses the UUID-based names from MICM for its processes and constraints.
  (`#90 <https://github.com/NCAR/miam/pull/90>`_)
- MIAM uses the MICM API without the ``micm::System`` class.
  (`#91 <https://github.com/NCAR/miam/pull/91>`_)

Other Changes
^^^^^^^^^^^^^

- The unused ``MiamProcessSet`` is removed.
  (`#87 <https://github.com/NCAR/miam/pull/87>`_)

Version 0.1.0
-------------

The first release of MIAM.
