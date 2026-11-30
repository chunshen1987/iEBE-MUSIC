Installation
============

Prerequisites:

The iEBE-MUSIC framework requires the following libraries to be pre-installed,

- CMake 3.28 or newer and a C++17 compiler for iSS's SMASH build
- GNU Fortran and ``patch`` for iSS's UrQMD build
- Git, curl, and GNU Make to build the transport dependencies automatically
- GSL
- h5py
- FFTW
- eigen

Installation:

All the code packages can be downloaded from online git repositories.

.. code-block:: bash

    cd codes
    ./get_code_packages.sh
    ./compile_code_packages.sh

iSS fetches the UrQMD source during CMake configuration and links it into
the sampler. For an offline build, set ``ISS_URQMD_SOURCE_DIR`` to an existing
UrQMD 3.4 ``urqmd/src`` directory before running ``compile_code_packages.sh``.

iSS also enables the SMASH 3.4.2 backend by default in this build. CMake can
reuse compatible SMASH and PYTHIA 8.316 installations found through
``CMAKE_PREFIX_PATH`` or build the dependencies during configuration. Keep
the SMASH libraries and PYTHIA XML data available at their build-time paths.

The build also enables JAM2 by default. Set ``ISS_ENABLE_JAM=OFF`` to
omit it. For local dependencies, set ``ISS_JAM_SOURCE_DIR`` and
``ISS_JAM_PYTHIA_SOURCE_DIR`` to the JAM2 and modified PYTHIA 8.244mod2
source trees. Keep the modified PYTHIA XML data at its build-time path
or set ``ISS_JAM_PYTHIA8DATA`` to its ``xmldoc`` directory at runtime.
