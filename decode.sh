#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
case "${1:-}" in
    bp) shift; exec bash "$root/bp10/run.sh" "$@" ;;
    -h|--help) echo "Usage: bash decode.sh bp [--code CODE --p P | --reference]"; exit 0 ;;
    *) echo "Usage: bash decode.sh bp [--code CODE --p P | --reference]" >&2; exit 2 ;;
esac
