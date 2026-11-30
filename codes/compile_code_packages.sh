#!/usr/bin/env bash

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
    ./get_LHAPDF.sh
    rm -fr build
    mkdir -p build
    cd build
    CC=${CCFlag} CXX=${CXXFlag} cmake .. -Dlink_with_lib=OFF
    make -j${number_of_cores_to_compile}
    make install
)
status=$?
if [ $status -ne 0 ]; then
    exit $status
fi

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
status=$?
if [ $status -ne 0 ]; then
    exit $status
fi

# compile KoMPoST
echo -e "${Green}compile KoMPoST ... ${NC}"
(
    cd kompost_code
    CXX=${CXXFlag} make
)
status=$?
if [ $status -ne 0 ]; then
    exit $status
fi

# compile MUSIC
music_cmake_options=(-Dcuda=OFF)
if command -v nvcc >/dev/null 2>&1; then
    # Docker builds typically have no visible GPU. An explicit architecture
    # also embeds PTX for newer GPUs without relying on CMake's native mode.
    music_cuda_architectures="${CUDAARCHS:-70;80}"
    music_cmake_options=(-Dcuda=ON
                         "-DCMAKE_CUDA_ARCHITECTURES=${music_cuda_architectures}")
    echo -e "${Green}compile MUSIC with CUDA (architectures: ${music_cuda_architectures}) ... ${NC}"
else
    echo -e "${Green}compile MUSIC ... ${NC}"
fi
(
    set -e
    cd MUSIC_code
    rm -fr build
    mkdir -p build
    cd build
    CC=${CCFlag} CXX=${CXXFlag} cmake .. -Dlink_with_lib=OFF "${music_cmake_options[@]}"
    make -j${number_of_cores_to_compile}
    make install
)
status=$?
if [ $status -ne 0 ]; then
    exit $status
fi
mkdir -p MUSIC
cp MUSIC_code/example_inputfiles/IPGlasma_2D/music_input_mode_2 MUSIC/
cp MUSIC_code/utilities/sweeper.sh MUSIC/
(cd MUSIC; mkdir -p initial)

# compile photonEmission_hydroInterface
echo -e "${Green}compile photonEmission_hydroInterface ... ${NC}"
(
    cd photonEmission_hydroInterface_code
    rm -fr build
    mkdir -p build
    cd build
    CC=${CCFlag} CXX=${CXXFlag} cmake ..
    make -j${number_of_cores_to_compile}
    make install
)
status=$?
if [ $status -ne 0 ]; then
    exit $status
fi

# iSS resolves the transport and sampler dependencies during configuration.
echo -e "${Green}compile iSS with UrQMD, SMASH, and microcanonical sampling (JAM: ${ISS_ENABLE_JAM:-ON}) ... ${NC}"
(
    set -e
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
status=$?
if [ $status -ne 0 ]; then
    exit $status
fi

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
status=$?
if [ $status -ne 0 ]; then
    exit $status
fi
mkdir -p hadronic_afterburner_toolkit
cp hadronic_afterburner_toolkit_code/convert_to_binary.e hadronic_afterburner_toolkit/
cp hadronic_afterburner_toolkit_code/concatenate_binary_files.e hadronic_afterburner_toolkit/
cp hadronic_afterburner_toolkit_code/parameters.dat hadronic_afterburner_toolkit/
cp hadronic_afterburner_toolkit_code/ebe_scripts/average_event_HBT_correlation_function.py hadronic_afterburner_toolkit/
