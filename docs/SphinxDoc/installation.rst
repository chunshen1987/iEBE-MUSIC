Installation
============

Prerequisites:

The iEBE-MUSIC framework requires the following libraries to be pre-installed,

- CMake
- GNU Fortran and ``patch`` for iSS's UrQMD build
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
