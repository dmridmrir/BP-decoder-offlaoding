#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ -d "$here/../../../upmem_sdk" ]]; then
    root="$(realpath "$here/../../..")"
    sdk="$root/upmem_sdk"
else
    root="$(realpath "$here/..")"
    sdk="$root/qec_pim_package/sdk"
fi
for arg in "$@"; do
    case "$arg" in
        --reference|--reference=*|--help|-h) exec python3 "$here/run.py" "$@" ;;
    esac
done
export BP_TASKLETS="${BP_TASKLETS:-11}"
case "$BP_TASKLETS" in
    11|12|16|24) ;;
    *) echo "BP_TASKLETS must be 11, 12, 16 or 24" >&2; exit 2 ;;
esac
source "$sdk/upmem_env.sh" simulator
export DPU_ARCH_VERSION=v1A
work="$(realpath -m "${DECODER_WORK_DIR:-$root/.runs}")"
mkdir -p "$work/results"
out="$(mktemp -d "$work/results/bp10.XXXXXXXX")"
echo "BP10 run directory: $out"
build="$out/build"
mkdir -p "$build"
cp -R "$root/uPIMulator/src" "$build/"
cp "$root/uPIMulator/"go.{mod,sum} "$build/"
# Apply the experiment's 64 KiB WRAM, active-stack and ISA profile to a private build.
patch -s -d "$build" -p1 < "$here/upimulator.patch"
cp "$here/bpms.go.in" "$build/src/assembler/prim/bpms.go"
go build -C "$build" -buildvcs=false -o "$build/uPIMulator" ./src
cmake -S "$root/uPIMulator/sdk" -B "$build/sdk/build" -G Ninja -DNR_TASKLETS="$BP_TASKLETS"
cmake --build "$build/sdk/build" > "$out/sdk-build.log"
ccflags=(-O3 -std=gnu11 -fopenmp "$here/circuit_native.c" -lm)
gcc -DBR_VERIFY_I32=0 "${ccflags[@]}" -o "$build/cpu"
gcc -shared -fPIC "${ccflags[@]}" -o "$build/reference.so"
gcc -O3 -std=gnu11 -fopenmp -DBR_VERIFY_I32=0 "$here/cpu_memory_lifecycle_probe.c" -lm -o "$build/memory"
exec python3 "$here/run.py" --out "$out" --support "$root/uPIMulator/benchmark/BPMS/support" "$@"
