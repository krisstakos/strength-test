#!/bin/bash
# Makes release/out/strength-test-linux-x86_64.tar.gz in a container with an older Linux, so that it also starts there. Needs docker.
set -e
cd "$(dirname "$(readlink -f "$0")")"
docker build -q -t strength-test-release .
mkdir -p out
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/..:/source:ro" -v "$PWD/out:/out" strength-test-release bash /pack.sh
ls -l out
