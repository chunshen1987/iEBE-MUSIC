#!/usr/bin/env bash
set -euo pipefail

scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
archive="$scratch/posterior_chains.tar.gz"
cached_archive=/source-cache/posterior_chains.tar.gz
chains="$scratch/PosteriorChains"

download() {
    curl --fail --location --retry 3 --silent --show-error \
        --connect-timeout 15 --max-time 120 --output "$archive" "$1"
}

extract_archive() {
    printf 'b1f8efca2f73cb7a0b5233fe69dedc79  %s\n' "$archive" | md5sum -c -
    tar -xzf "$archive" -C "$scratch"
}

if [[ -f "$cached_archive" ]]; then
    cp "$cached_archive" "$archive"
    extract_archive
elif download 'https://zenodo.org/api/records/15920131/files/posterior_chains.tar.gz/content' ||
     download 'https://zenodo.org/records/15920131/files/posterior_chains.tar.gz?download=1'; then
    extract_archive
elif [[ -d /posterior-mirror ]]; then
    echo 'Zenodo download unavailable. Verifying the chains from the published image.'
    chains=/posterior-mirror
    (cd "$chains" && sha256sum -c <<'CHECKSUMS'
abda9d6d0d98e81d678165b371e186e5a7375d0274518ccf2803e1000436cc0c  Posterior1/posteriorChain.pkl
b80dce53d79da48660dcde2d737e9948bda5d1ff03c056899fe40e1abbee17eb  Posterior2/posteriorChain.pkl
27e32d885e28fc47f91038140c970971515ceaf64aa0c82f04231d05acf2da2d  Posterior3/posteriorChain.pkl
CHECKSUMS
    )
else
    echo 'Cannot download posterior_chains.tar.gz. Supply it in source_cache.' >&2
    exit 1
fi

models=(Posterior1 Posterior2 Posterior3)
for model in "${models[@]}"; do
    test -s "$chains/$model/posteriorChain.pkl"
done
for model in "${models[@]}"; do
    cp "$chains/$model/posteriorChain.pkl" "$model/"
done
