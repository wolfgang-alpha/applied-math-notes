#!/usr/bin/env bash
# Start Jupyter with the notebooks of this repository in the Docker image of the notes.
#   ./batch.sh            port 8888
#   ./batch.sh 8899       another port, if 8888 is taken
# The container is removed when Jupyter stops (Ctrl-C); the notebooks stay in this folder, with your changes.
set -euo pipefail
cd "$(dirname "$0")"

port="${1:-8888}"
image="wolfla/fenics-notebook:2026-10-06"

echo "Open the URL with 127.0.0.1 printed below, with ${port} as the port; stop with Ctrl-C."
exec docker run --rm -it -p "${port}:8888" --user "$(id -u):$(id -g)" -v "$PWD":/home/fenics/shared "$image"
