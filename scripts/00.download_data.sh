#!/usr/bin/env bash
# Author: Andrei Papkou (aapsonn@gmail.com)
# Download the input data and the precomputed adaptive walks and simulation summaries from Zenodo
# (10.5281/zenodo.25482637), check their MD5 and unpack them into the repository root.
# Afterwards ./run_all.sh can be run. Run from the repository root:  bash scripts/00.download_data.sh
set -e
URL=https://zenodo.org/records/25482637/files

download() {   # file, md5
    if [ ! -f "$1" ]; then
        curl --fail -L --progress-bar -o "$1" "$URL/$1?download=1"
    fi
    echo "$2  $1" | md5sum -c -
    unzip -o -q "$1"
}

download in_data.zip                      82400984df311a0795f2d2a1bd97e1c2
download adaptive_walks_and_summaries.zip e9e6b12b36bc1b0e03194f06e9cadcc2
