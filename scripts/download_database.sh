#!/usr/bin/env bash
# Download the PCM database (family template sequences/structures and the
# classifier learning set) from Zenodo when it is not present in the
# repository. The tarball holds the content of database/ at its root
# (built with: tar -C database -czf pcm_database.tar.gz .).
#
# Usage:
#   DATABASE_ZENODO_URL=https://zenodo.org/records/<id>/files/pcm_database.tar.gz \
#   DATABASE_MD5=<md5> ./scripts/download_database.sh [target_dir]
#
# The pipeline can also point at a pre-downloaded directory with --database.
set -euo pipefail

target="${1:-$(cd "$(dirname "$0")/.." && pwd)/database}"

if [ -f "$target/families.tsv" ]; then
    echo "Database already present at $target" >&2
    exit 0
fi

: "${DATABASE_ZENODO_URL:?set DATABASE_ZENODO_URL to the pcm_database.tar.gz URL}"
: "${DATABASE_MD5:?set DATABASE_MD5 to the tarball md5 checksum}"

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
echo "Downloading $DATABASE_ZENODO_URL ..." >&2
curl -fSL -o "$tmp/pcm_database.tar.gz" "$DATABASE_ZENODO_URL"
echo "$DATABASE_MD5  $tmp/pcm_database.tar.gz" | md5sum -c - >&2
mkdir -p "$target"
tar -xzf "$tmp/pcm_database.tar.gz" -C "$target"
echo "Database extracted to $target" >&2
