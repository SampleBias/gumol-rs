#!/usr/bin/env bash
# One cloud attempt. The provider must also enforce a 3600 s job timeout.
set -euo pipefail
umask 077
start=$SECONDS
export DEBIAN_FRONTEND=noninteractive
mkdir -p /outputs
exec > >(tee /outputs/bootstrap.log) 2>&1
trap 'code=$?; printf "%s\n" "$code" > /outputs/bootstrap-exit-code' EXIT

# The CUDA image previously used by this project did not include Python.
timeout -k 5s 180s apt-get update
timeout -k 5s 180s apt-get install -y --no-install-recommends python3
remaining=$((3000 - (SECONDS - start)))
if (( remaining < 1 )); then
    echo 'Internal work deadline reached during bootstrap' >&2
    exit 1
fi
python3 /input/source/scripts/phase2_gpu_job_watchdog.py \
    --scratch /tmp/gumol-phase2-job --output /outputs/pilot-artifacts \
    --timeout "$remaining" -- bash /input/source/scripts/phase2_gpu_hf_payload.sh
