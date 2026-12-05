#!/usr/bin/env bash

# stop at the first failed command, also inside the build subshells
set -e

Green='\033[0;32m'
NC='\033[0m'

CCFlag=$1
CXXFlag=$2
FCFlag=$3

if [ -z "$CCFlag" ]; then
    CCFlag=gcc
fi
if [ -z "$CXXFlag" ]; then
    CXXFlag=g++
fi
if [ -z "$FCFlag" ]; then
    FCFlag=gfortran
fi

machine="$(uname -s)"
case "${machine}" in
    Linux*)     number_of_cores=`nproc --all`;;
    Darwin*)    number_of_cores=`sysctl -n hw.ncpu`;;
    *)          number_of_cores=1;;
esac
number_of_cores_to_compile=$(( ${number_of_cores} > 10 ? 10 : ${number_of_cores} ))

# compile 3dMCGlauber
echo -e "${Green}compile 3dMCGlauber ... ${NC}"
(
    cd 3dMCGlauber_code
    # The cached quark tables can be used without the PDF sets this downloads.
    # A missing LHAPDF library stops the build below.
    ./get_LHAPDF.sh || echo "Warning: get_LHAPDF.sh failed"
    rm -fr build
    mkdir -p build
    cd build
    CC=${CCFlag} CXX=${CXXFlag} cmake .. -Dlink_with_lib=OFF
    make -j${number_of_cores_to_compile}
    make install
)

# compile IPGlasma
echo -e "${Green}compile IPGlasma ... ${NC}"
(
    cd ipglasma_code
    rm -fr build
    mkdir -p build
    cd build
    CC=${CCFlag} CXX=${CXXFlag} cmake .. -DdisableMPI=ON
    make -j${number_of_cores_to_compile}
    make install
)

# compile KoMPoST
echo -e "${Green}compile KoMPoST ... ${NC}"
(
    cd kompost_code
    CXX=${CXXFlag} make
)

# compile MUSIC
# MUSIC_PHOTON_EMISSION=OFF builds MUSIC without the in-memory thermal photon
# and dilepton emission (which needs HDF5, GSL, Git and patch).
case "${MUSIC_PHOTON_EMISSION:-ON}" in
    OFF|off|0|FALSE|false|NO|no) music_photon_emission=OFF ;;
    *) music_photon_emission=ON ;;
esac
music_photon_options=(-Dphoton_emission="${music_photon_emission}")
if [ "${music_photon_emission}" = "ON" ]; then
    music_photon_source="${MUSIC_PHOTON_EMISSION_SOURCE_DIR:-$PWD/MUSIC_code/photonEmission_hydroInterface}"
    music_photon_options+=("-DPHOTON_EMISSION_SOURCE_DIR=$(cd "${music_photon_source}" && pwd)")
fi
music_cmake_options=(-Dcuda=OFF)
if command -v nvcc >/dev/null 2>&1; then
    # Docker builds typically have no visible GPU. An explicit list does not
    # rely on CMake's native mode. The last entry also embeds PTX for newer GPUs.
    music_cuda_architectures="${CUDAARCHS:-}"
    if [ -z "${music_cuda_architectures}" ]; then
        # Volta to Blackwell, without those this nvcc does not support
        supported=$(nvcc --list-gpu-code 2>/dev/null) || supported=""
        for arch in 70 75 80 86 89 90 100 120; do
            if [ -z "${supported}" ] || grep -qx "sm_${arch}" <<< "${supported}"; then
                music_cuda_architectures+="${arch}-real;"
            fi
        done
        music_cuda_architectures=${music_cuda_architectures%-real;}
    fi
    music_cmake_options=(-Dcuda=ON
                         "-DCMAKE_CUDA_ARCHITECTURES=${music_cuda_architectures}")
    echo -e "${Green}compile MUSIC with CUDA (architectures: ${music_cuda_architectures}, photon emission: ${music_photon_emission}) ... ${NC}"
else
    echo -e "${Green}compile MUSIC (photon emission: ${music_photon_emission}) ... ${NC}"
fi
(
    cd MUSIC_code
    rm -fr build
    mkdir -p build
    cd build
    CC=${CCFlag} CXX=${CXXFlag} cmake .. -Dlink_with_lib=OFF "${music_cmake_options[@]}" \
        "${music_photon_options[@]}"
    make -j${number_of_cores_to_compile}
    make install
    # MUSIC reads the photon rate tables from ph_rates/ in its run folder.
    # Stage them outside the build folder, which the images remove.
    rm -fr ../ph_rates
    if [ "${music_photon_emission}" = "ON" ]; then
        cp -r photon_emission_upstream/ph_rates ..
    fi
)
mkdir -p MUSIC
cp MUSIC_code/example_inputfiles/IPGlasma_2D/music_input_mode_2 MUSIC/
cp MUSIC_code/utilities/sweeper.sh MUSIC/
(cd MUSIC; mkdir -p initial)

# iSS resolves the transport and sampler dependencies during configuration.
echo -e "${Green}compile iSS with UrQMD, SMASH, and microcanonical sampling (JAM: ${ISS_ENABLE_JAM:-ON}) ... ${NC}"
(
    iss_cmake_options=(-Dlink_with_lib=OFF -DISS_ENABLE_URQMD=ON
                       -DISS_ENABLE_SMASH=ON -DISS_ENABLE_MICROCANONICAL=ON
                       -DISS_ENABLE_JAM="${ISS_ENABLE_JAM:-ON}")
    if [ -n "${ISS_URQMD_SOURCE_DIR:-}" ]; then
        urqmd_source_dir=$(cd "$ISS_URQMD_SOURCE_DIR" && pwd)
        iss_cmake_options+=("-DISS_URQMD_SOURCE_DIR=${urqmd_source_dir}")
    fi
    for source_option in ISS_JAM_SOURCE_DIR ISS_JAM_PYTHIA_SOURCE_DIR; do
        if [ -n "${!source_option:-}" ]; then
            source_dir=$(cd "${!source_option}" && pwd)
            iss_cmake_options+=("-D${source_option}=${source_dir}")
        fi
    done
    cd iSS_code
    rm -fr build
    mkdir -p build
    cd build
    CC=${CCFlag} CXX=${CXXFlag} FC=${FCFlag} cmake .. "${iss_cmake_options[@]}"
    make -j${number_of_cores_to_compile}
    make install
)
# The 4D HRG EoS and delta f tables for MUSIC EOS_to_use = 20 are on Zenodo.
# Only EOS 20 runs with regulateEOS = 1 need them, so a failed download
# does not stop the build.
echo -e "${Green}download the iSS HRG4D tables ... ${NC}"
bash iSS_code/iSS_tables/download_HRG4D_tables.sh \
    || echo "Warning: download_HRG4D_tables.sh failed; MUSIC EOS_to_use = 20 runs with regulateEOS = 1 will stop"

# download hadronic afterner
echo -e "${Green}compile hadronic afterburner toolkit ... ${NC}"
(
    cd hadronic_afterburner_toolkit_code
    rm -fr build
    mkdir -p build
    cd build
    CC=${CCFlag} CXX=${CXXFlag} cmake .. -Dlink_with_lib=OFF
    make -j${number_of_cores_to_compile}
    make install
    cd ../ebe_scripts
    ${CXXFlag} convert_to_binary.cpp -lz -o convert_to_binary.e
    mv convert_to_binary.e ../
    ${CXXFlag} concatenate_binary_files.cpp -lz -o concatenate_binary_files.e
    mv concatenate_binary_files.e ../
)
mkdir -p hadronic_afterburner_toolkit
cp hadronic_afterburner_toolkit_code/convert_to_binary.e hadronic_afterburner_toolkit/
cp hadronic_afterburner_toolkit_code/concatenate_binary_files.e hadronic_afterburner_toolkit/
cp hadronic_afterburner_toolkit_code/parameters.dat hadronic_afterburner_toolkit/
