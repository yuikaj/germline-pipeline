#!/usr/bin/env bash
# Download the input data listed in resources/data_manifest.tsv and verify it.
#
# Usage: scripts/download_data.sh [DATA_DIR] [PATH_REGEX]
#   DATA_DIR    target directory (default: data)
#   PATH_REGEX  only handle manifest paths that match (default: all)
#
# Partial files are kept as *.part and resumed on the next run. A file gets its
# final name only after its size and MD5 match the manifest. Where no MD5 is
# published, only the size is checked. The SHA-256 of every file is recorded in
# DATA_DIR/sha256/ so that later downloads can be compared with this one.
set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
manifest="$root/resources/data_manifest.tsv"
data_dir="${1:-$root/data}"
pattern="${2:-.}"

md5_of()    { if command -v md5sum >/dev/null; then md5sum "$1" | cut -d' ' -f1; else md5 -q "$1"; fi; }
sha256_of() { if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1; else shasum -a 256 "$1" | cut -d' ' -f1; fi; }
die()       { echo "ERROR: $*" >&2; exit 1; }

verify() { # file expected_bytes expected_md5 name
    local bytes md5
    bytes=$(wc -c < "$1" | tr -d ' ')
    if [ "$2" != "-" ] && [ "$bytes" != "$2" ]; then
        die "$4: size is $bytes bytes, expected $2"
    fi
    if [ "$3" != "-" ]; then
        md5=$(md5_of "$1")
        [ "$md5" = "$3" ] || die "$4: MD5 is $md5, expected $3"
        echo "OK (md5)   $4"
    else
        echo "OK (size)  $4  [no published MD5]"
    fi
}

matched=0
while IFS=$'\t' read -r path url bytes md5 _source; do
    [ "$path" = "path" ] && continue
    [[ "$path" =~ $pattern ]] || continue
    matched=$((matched + 1))
    out="$data_dir/$path"
    if [ ! -f "$out" ]; then
        mkdir -p "$(dirname "$out")"
        curl --fail --silent --show-error --location --retry 5 --retry-delay 10 \
             --continue-at - --output "$out.part" "$url" || die "$path: download failed"
        verify "$out.part" "$bytes" "$md5" "$path"
        mv "$out.part" "$out"
    else
        verify "$out" "$bytes" "$md5" "$path"
    fi
    mkdir -p "$data_dir/sha256"
    printf '%s  %s\n' "$(sha256_of "$out")" "$path" > "$data_dir/sha256/$(basename "$path").sha256"
done < "$manifest"

[ "$matched" -gt 0 ] || die "no manifest entry matches '$pattern'"
