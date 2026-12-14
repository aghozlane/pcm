#!/usr/bin/env bash
# Download the PCM database (family template sequences/structures and the
# classifier learning set) from Zenodo when it is not present in the
# repository. The tarball holds the content of database/ at its root
# (built with: tar -C database -czf pcm_database.tar.gz .).
#
# Usage:
#   ./scripts/download_database.sh [target_dir]
# (DATABASE_ZENODO_URL / DATABASE_MD5 override the archive, e.g. a mirror)
#
# The pipeline can also point at a pre-downloaded directory with --database.
set -euo pipefail

target="${1:-$(cd "$(dirname "$0")/.." && pwd)/database}"

if [ -f "$target/families.tsv" ]; then
    echo "Database already present at $target" >&2
    exit 0
fi

# PCM database 2.0.0, doi:10.5281/zenodo.25191834
: "${DATABASE_ZENODO_URL:=https://zenodo.org/records/25191834/files/pcm_database.tar.gz}"
: "${DATABASE_MD5:=921b0c958b6367810593a7f3b7e3da08}"

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
echo "Downloading $DATABASE_ZENODO_URL ..." >&2
curl -fsSL -o "$tmp/pcm_database.tar.gz" "$DATABASE_ZENODO_URL"
f="$tmp/pcm_database.tar.gz"
if command -v md5sum >/dev/null 2>&1; then sum=$(md5sum "$f" | cut -d' ' -f1); else sum=$(md5 -q "$f"); fi
[ "$sum" = "$DATABASE_MD5" ] || { echo "md5 mismatch: $sum, expected $DATABASE_MD5" >&2; exit 1; }
mkdir -p "$target"
tar -xzf "$tmp/pcm_database.tar.gz" -C "$target"
echo "Database extracted to $target" >&2
