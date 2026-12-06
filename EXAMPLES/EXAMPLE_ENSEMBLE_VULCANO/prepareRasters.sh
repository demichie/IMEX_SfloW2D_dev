#!/bin/bash
# Extract immutable shared raster inputs without overwriting local files.
set -euo pipefail
cd "$(dirname "$0")"

extract_raster() {
    local target=$1 archive tmp
    archive="${target%.asc}.zip"
    if [ -e "$target" ]; then
        if [ ! -f "$target" ] || [ ! -s "$target" ]; then
            echo "Invalid existing raster: $target" >&2
            return 1
        fi
        return 0
    fi
    if [ ! -f "$archive" ]; then
        echo "Missing raster archive: $archive" >&2
        return 1
    fi

    tmp=$(mktemp "${target}.XXXXXX")
    if ! unzip -p "$archive" "${target##*/}" > "$tmp" || [ ! -s "$tmp" ]; then
        rm -f "$tmp"
        echo "Could not extract $target from $archive" >&2
        return 1
    fi
    # Retain an existing raster even if another preparation has just created it.
    if ! mv -n "$tmp" "$target"; then
        rm -f "$tmp"
        return 1
    fi
    rm -f "$tmp"
    echo "Prepared $target"
}

extract_raster DEM/vulcano_sea0.asc
extract_raster SOURCE_AREA/mask_forgia_vecchia.asc
extract_raster OBSERVATIONS/vulcano_hmax_synthetic.asc
