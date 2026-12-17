#!/usr/bin/env bash

# Runs ccache, writing <pch>.sum from a precompiled header's preprocessed input
# for pch_external_checksum, as GCC doesn't build precompiled headers reproducibly.
# Usage: ccache_launcher.sh <ccache> <compiler> [compiler args...]

set -o pipefail

ccache="$1"
shift

if command -v sha256sum >/dev/null 2>&1; then
    checksum() { sha256sum; }
else
    checksum() { shasum -a 256; }
fi

output=""
pchs=()
prev=""
for arg in "$@"; do
    case "$prev" in
        -o) output="$arg" ;;
        -include) pchs+=("$arg.gch") ;;
        -include-pch) pchs+=("$arg") ;;
    esac
    if [ "$arg" != "-Xclang" ]; then
        prev="$arg"
    fi
done

case "$output" in
    *.gch | *.pch)
        sum="$output.sum"
        rm -f "$sum"

        "$ccache" "$@" || exit $?

        # Preprocess with the same arguments, minus the output and dependency files.
        args=()
        skip=0
        for arg in "$@"; do
            if [ "$skip" = 1 ]; then
                skip=0
                continue
            fi
            case "$arg" in
                -o | -MF | -MT | -MQ) skip=1 ;;
                -c | -MD | -MMD) ;;
                *) args+=("$arg") ;;
            esac
        done

        if { printf '%s\n' "${args[@]}"; "${args[@]}" -E -o - 2>/dev/null; } | checksum >"$sum.tmp"; then
            mv "$sum.tmp" "$sum"
        else
            rm -f "$sum.tmp"
        fi
        exit 0
        ;;
esac

# Never trust a checksum older than its precompiled header.
for pch in "${pchs[@]}"; do
    if [ -e "$pch.sum" ] && ! [ "$pch.sum" -nt "$pch" ]; then
        rm -f "$pch.sum"
    fi
done

exec "$ccache" "$@"
