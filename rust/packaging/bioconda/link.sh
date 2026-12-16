#!/bin/bash
set -euxo pipefail
mkdir -p "${PREFIX}/bin"
ln -s gatk-rs "${PREFIX}/bin/gatk"
