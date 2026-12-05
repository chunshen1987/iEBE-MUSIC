#!/usr/bin/env bash

# download the code packages at the pinned commits; stop at the first error
set -e

# get_pinned <repository> <commit> <folder>: download exactly <commit>. It is
# fetched by its hash, so it is found however far the branch has moved on
# (a shallow clone of the branch loses it after a few new commits).
get_pinned() {
    rm -fr "$3"
    git init -q "$3"
    git -C "$3" fetch -q --depth=1 "$1" "$2"
    git -C "$3" checkout -q FETCH_HEAD
    echo "$3: $(git -C "$3" log -1 --format='%h %s')"
    rm -fr "$3/.git"
}

# download 3DMCGlauber
get_pinned https://github.com/chunshen1987/3dMCGlauber \
    7ad59b4a6cbfe746f972bf00614d13c11eb714d3 3dMCGlauber_code

# download IPGlasma (devel branch)
get_pinned https://github.com/schenke/ipglasma \
    8b3b2014b5e4526b410ab7c8888fef3709dfd52a ipglasma_code

# download KoMPoST
get_pinned https://github.com/chunshen1987/KoMPoST \
    ad5fe9d3b26434bb1d5c29820499ef26808b5a47 kompost_code

# download MUSIC (gpu branch)
get_pinned https://github.com/MUSIC-fluid/MUSIC \
    478ca98a14199eacefc3c2d76625c86b02c4b143 MUSIC_code

# MUSIC builds thermal photon and dilepton emission into MUSIChydro. Its CMake
# reads the photonEmission_hydroInterface revision it pins (in
# cmake/PhotonEmission.cmake) from a Git repository, so keep this clone's .git.
photon_revision=$(sed -n 's/.*set(photon_revision \([0-9a-f]\{40\}\)).*/\1/p' \
    MUSIC_code/cmake/PhotonEmission.cmake)
test -n "$photon_revision"
photon_dir=MUSIC_code/photonEmission_hydroInterface
rm -fr "$photon_dir"
git init -q "$photon_dir"
git -C "$photon_dir" fetch -q --depth=1 \
    https://github.com/chunshen1987/photonEmission_hydroInterface "$photon_revision"
git -C "$photon_dir" checkout -q FETCH_HEAD
echo "$photon_dir: $(git -C "$photon_dir" log -1 --format='%h %s')"

# download iSS particle sampler with in-memory UrQMD, SMASH, and JAM2 transport
get_pinned https://github.com/chunshen1987/iSS \
    2e8fa7edad691392501b50dd950b809d39ed64f2 iSS_code

# download hadronic afterner (dev branch)
get_pinned https://github.com/chunshen1987/hadronic_afterburner_toolkit \
    fc4a1c6ec2c3c8e658e2f033adf6afcc56cd4af2 hadronic_afterburner_toolkit_code

# download nucleus configurations for 3D-Glauber
(cd 3dMCGlauber_code/tables; bash download_nucleusTables.sh;)
# download nucleus configurations for IP-Glasma
(cd ipglasma_code/nucleusConfigurations; bash download_nucleusTables.sh;)
# download essential EOS files for hydro simulations
(
    cd MUSIC_code/EOS
    bash download_hotQCD.sh
    bash download_hotQCD.sh SMASH_binary
    bash download_Neos2D.sh bqs
    # 4D NEoS (UrQMD hadron gas) for EOS_to_use = 20
    bash download_Neos4D.sh
)
