FROM opensciencegrid/software-base:23-el9-release

MAINTAINER Chun Shen <chunshen@wayne.edu>

RUN yum -y install \
        cmake \
        cmake3 \
        git \
        eigen3-devel \
        gcc \
        gcc-c++ \
        gcc-gfortran \
        gsl-devel \
        fftw \
        fftw-devel \
        hdf5-devel \
        zlib-devel \
        make \
        openmpi-devel \
        python3 \
        python3-pip \
        time \
        vim \
        wget \
        && \
    yum clean all

# Opt in with a CUDA package series such as 12-8.
ARG CUDA_TOOLKIT_VERSION
ENV PATH=/usr/local/cuda/bin:${PATH}
RUN set -e; \
    if [ -n "${CUDA_TOOLKIT_VERSION}" ]; then \
        case "$(uname -m)" in \
            x86_64) cuda_arch=x86_64 ;; \
            aarch64) cuda_arch=sbsa ;; \
            *) echo 'No CUDA repository for this architecture' >&2; exit 1 ;; \
        esac; \
        wget -q -O /etc/yum.repos.d/nvidia-cuda.repo \
            "https://developer.download.nvidia.com/compute/cuda/repos/rhel9/${cuda_arch}/cuda-rhel9.repo"; \
        yum -y --setopt=install_weak_deps=False install \
            "cuda-compiler-${CUDA_TOOLKIT_VERSION}" \
            "cuda-libraries-${CUDA_TOOLKIT_VERSION}" \
            "cuda-libraries-devel-${CUDA_TOOLKIT_VERSION}"; \
        printf '%s\n' /usr/local/cuda/lib64 > /etc/ld.so.conf.d/iebe-cuda.conf; \
        ldconfig; \
        nvcc --version; \
        yum clean all; \
    fi

# Install pre-reqs python packages
RUN python3 -m pip install --upgrade pip && \
    python3 -m pip install numpy h5py scipy

ENV HOME /opt/

# download and compile the iEBE-MUSIC framework
RUN cd ${HOME} && \
    git clone --depth=1 https://github.com/chunshen1987/iEBE-MUSIC -b dev && \
    cd iEBE-MUSIC/codes && \
    ./get_code_packages.sh && \
    ./compile_code_packages.sh && \
    cd ../EOS_database && \
    bash download_EOSdatabase1D.sh && \
    bash download_QGPViscositydatabase1D.sh && \
    cd ../initialcondition_database && \
    bash download_smoothTATB.sh && \
    cd ../config/arXiv_2507.11394 && \
    bash download_posteriorChains.sh && \
    cd ../arXiv_2408.00537 && \
    bash download_posteriorChain.sh

# Cleaning caches to reduce size of image
RUN yum clean all

ENV PYTHONIOENCODING utf-8
WORKDIR ${HOME}
