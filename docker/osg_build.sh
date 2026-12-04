#!/usr/bin/env bash
set -euo pipefail

install_rpms() {
    yum -y --setopt=install_weak_deps=False install "$@"
    yum clean all
    rm -rf /var/cache/dnf
}

install_builder() {
    install_rpms /usr/bin/curl git-core eigen3-devel gcc gcc-c++ gcc-gfortran \
        gsl-devel fftw-devel hdf5-devel zlib-devel make openmpi-devel patch \
        pkgconf-pkg-config python3 python3-pip time wget
    python3 -m pip install --no-cache-dir cmake==3.31.6
    python3 -m venv /opt/iebe-python
    /opt/iebe-python/bin/python -m pip install --no-cache-dir numpy h5py scipy
}

install_runtime() {
    install_rpms /usr/bin/curl git-core fftw-libs-double fftw-libs-single \
        fftw-libs-long gsl hdf5 libgfortran libgomp libstdc++ openmpi python3 \
        time wget zlib
}

install_cuda() {
    case "$(uname -m)" in
        x86_64) cuda_arch=x86_64 ;;
        aarch64) cuda_arch=sbsa ;;
        *) echo 'No CUDA repository for this architecture' >&2; return 1 ;;
    esac
    wget -q -O /etc/yum.repos.d/nvidia-cuda.repo \
        "https://developer.download.nvidia.com/compute/cuda/repos/rhel9/${cuda_arch}/cuda-rhel9.repo"
    install_rpms "$@"
    printf '%s\n' /usr/local/cuda/lib64 > /etc/ld.so.conf.d/iebe-cuda.conf
    ldconfig
}

# Build the given commit, which a newer push to the branch may have superseded.
checkout_commit() {
    if [[ -z "$1" ]]; then
        return
    fi
    if [[ $(git rev-parse HEAD) != "$1" ]]; then
        git fetch --depth=1 origin "$1"
        git checkout --quiet --detach FETCH_HEAD
    fi
    test "$(git rev-parse HEAD)" = "$1"
}

fetch_sources() {
    git config --global http.version HTTP/1.1
    if [[ -d /source-cache/github ]]; then
        git config --global url.file:///source-cache/github/.insteadOf https://github.com/
        git config --global protocol.file.allow always
    fi
    test -n "$1"
    git clone --depth=1 --branch "$1" https://github.com/chunshen1987/iEBE-MUSIC .
    checkout_commit "${2:-}"
    (cd codes && ./get_code_packages.sh)
}

install_datasets() {
    (cd EOS_database && bash download_EOSdatabase1D.sh && bash download_QGPViscositydatabase1D.sh)
    (cd initialcondition_database && bash download_smoothTATB.sh)
    (cd config/arXiv_2408.00537 && bash download_posteriorChain.sh)
}

prepare_runtime() {
    saved=$(mktemp -d)
    deps=codes/iSS_code/build/_deps/iss-smash
    # Preserve the shared library and data at the paths embedded in iSS and SMASH.
    cp -a --parents "$deps"/install/*/lib/libsmash.so* \
        "$deps"/pythia*/share/Pythia8/xmldoc \
        "$deps"/pythia*/share/Pythia8/tunes \
        "$deps"/pythia*/share/Pythia8/pdfdata "$saved/"
    jam_xml=codes/iSS_code/build/_deps/iss_jam_pythia-src/share/Pythia8/xmldoc
    if [[ -d "$jam_xml" ]]; then
        cp -a --parents "$jam_xml" "$saved/"
    fi
    find codes -mindepth 2 -maxdepth 2 -type d -name build -prune -exec rm -rf {} +
    # MUSIC's photon emission is built in; its staged ph_rates/ stays.
    rm -rf codes/MUSIC_code/photonEmission_hydroInterface
    cp -a "$saved/codes/." codes/
    rm -rf "$saved"
}

check_runtime() {
    cd /opt/iEBE-MUSIC/codes
    for binary in 3dMCGlauber_code/3dMCGlb.e ipglasma_code/ipglasma \
        kompost_code/KoMPoST.exe MUSIC_code/MUSIChydro \
        iSS_code/iSS.e hadronic_afterburner_toolkit_code/hadronic_afterburner_tools.e; do
        libraries=$(ldd "$binary")
        if grep -F 'not found' <<<"$libraries"; then
            echo "Missing runtime library for $binary" >&2
            return 1
        fi
    done
    libraries=$(ldd MUSIC_code/MUSIChydro)
    grep -F libcudart.so <<<"$libraries"
    if ldconfig -p | grep -E '^[[:space:]]+libcuda\.so'; then
        echo 'The CUDA driver must be supplied by the host' >&2
        return 1
    fi
    /usr/lib64/openmpi/bin/mpirun --version
    python3 -c 'import h5py, numpy, scipy'
}

"$@"
