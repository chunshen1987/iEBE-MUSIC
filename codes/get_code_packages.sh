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
    6cf5ea61ca5ffe2e51bff6365da18e179a9454be 3dMCGlauber_code

# download IPGlasma (devel branch)
get_pinned https://github.com/schenke/ipglasma \
    8b3b2014b5e4526b410ab7c8888fef3709dfd52a ipglasma_code

# download KoMPoST
get_pinned https://github.com/chunshen1987/KoMPoST \
    ad5fe9d3b26434bb1d5c29820499ef26808b5a47 kompost_code

# download MUSIC (gpu branch)
get_pinned https://github.com/MUSIC-fluid/MUSIC \
    e60244a39e5a984802a6dc81a2fea26a84bfe06b MUSIC_code

# download iSS particle sampler (dev branch)
get_pinned https://github.com/chunshen1987/iSS \
    fcfc5c27047aac68acd4adb883249bcdbcb0447b iSS_code

# download photonEmission wrapper
get_pinned https://github.com/chunshen1987/photonEmission_hydroInterface \
    aceacef05f610691e80ecfaf2a8a823d0323917b photonEmission_hydroInterface_code

# download UrQMD afterburner
get_pinned https://Chunshen1987@bitbucket.org/Chunshen1987/urqmd_afterburner.git \
    09eeac28b5861d68d166c1f89b2e97e0a0ebfe8f urqmd_code

# download hadronic afterner (dev branch)
get_pinned https://github.com/chunshen1987/hadronic_afterburner_toolkit \
    bd15f0283bcc835a89271bfa2b8ab0d1c6382234 hadronic_afterburner_toolkit_code

# download nucleus configurations for 3D-Glauber
(cd 3dMCGlauber_code/tables; bash download_nucleusTables.sh;)
# download nucleus configurations for IP-Glasma
(cd ipglasma_code/nucleusConfigurations; bash download_nucleusTables.sh;)
# download essential EOS files for hydro simulations
(cd MUSIC_code/EOS; bash download_hotQCD.sh; bash download_Neos2D.sh bqs;)
