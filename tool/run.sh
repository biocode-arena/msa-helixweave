#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    echo "usage: $0 <in.fasta> <out.afa> <threads>" >&2
    exit 2
fi

script_dir=$(cd -- "$(dirname -- "$0")" && pwd)
if [[ ! -x "$script_dir/proalign" ]]; then
    "$script_dir/build.sh"
fi
exec "$script_dir/proalign" "$1" "$2" "$3"
