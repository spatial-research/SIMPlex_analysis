#!/usr/bin/env bash
# Download the SIMPlex Zenodo deposit and unpack it into this repo.
#
# Usage (from anywhere):
#   bash scripts/fetch_data.sh --list           # list the files in the record
#   bash scripts/fetch_data.sh                  # download and unpack everything
#   bash scripts/fetch_data.sh other.tar ...    # only the named files
#
# Placement follows config.R: archives holding data/... or figs/... unpack at
# the repo root; archives holding single_nuclei/, spatial/ or other/ unpack into
# data/; other files go into data/. An archive with any other layout stops the
# script before unpacking. Each file is checked against Zenodo's MD5 first,
# archives are deleted after unpacking, and re-runs skip files already in place.
#
# While the record is not public, the script asks for the Zenodo share link
# (input hidden; the full link or just the token after "token=").
# For non-interactive runs, set the token instead: ZENODO_TOKEN='...'
# The link and token are never printed or stored.
set -euo pipefail

RECORD=21497736
API="https://zenodo.org/api/records/$RECORD/files"
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DOWNLOADS="$REPO_ROOT/data/.download"
MARKERS="$REPO_ROOT/data/.fetched"

# curl with the access token (if set) passed as a query parameter.
zenodo_curl() {
  if [[ -n "${ZENODO_TOKEN:-}" ]]; then
    curl -fL -G --data-urlencode "token=$ZENODO_TOKEN" "$@"
  else
    curl -fL "$@"
  fi
}

# Ask once for the share link when no token is set and we are in a terminal.
ask_token() {
  [[ -z "${ZENODO_TOKEN:-}" && -t 0 ]] || return 1
  local link
  read -rsp "Record not public. Paste the Zenodo share link (input hidden): " link
  echo >&2
  link=${link##*token=}
  ZENODO_TOKEN=${link%%&*}
  [[ -n "$ZENODO_TOKEN" ]]
}

list_record() {
  { zenodo_curl -s "$API" 2>/dev/null; } | python3 -c '
import json, sys
for f in json.load(sys.stdin)["entries"]:
    print(f["key"], f["size"], f["checksum"].split(":", 1)[1], sep="\t")
' 2>/dev/null
}

md5_of() {
  if command -v md5sum >/dev/null 2>&1; then md5sum "$1" | cut -d' ' -f1; else md5 -q "$1"; fi
}

# True if the marker for an archive matches its MD5 and the files it recorded
# (lines 2+, relative to the repo root) still exist.
in_place() {
  local marker=$1 md5=$2 p
  [[ -f "$marker" && "$(sed -n 1p "$marker")" == "$md5" ]] || return 1
  while IFS= read -r p; do
    [[ -e "$REPO_ROOT/$p" ]] || return 1
  done < <(sed 1d "$marker")
}

# Unpack (or place) one downloaded file, then record it in data/.fetched/.
unpack() {
  local file=$1 md5=$2 name list tops top at_root="" in_data="" odd="" prefix="" placed
  name=$(basename "$file")
  case "$name" in
    *.tar | *.tar.gz | *.tgz)
      list="$file.contents"
      tar -tf "$file" | sed 's|^\./||' >"$list"
      # Top-level folders, one level deeper for data/ and figs/.
      tops=$(awk -F/ '{ if (($1 == "data" || $1 == "figs") && $2 != "") print $1 "/" $2; else print $1 }' "$list" | sort -u)
      for top in $tops; do
        case "$top" in
          data | figs | ._* | */._* | .DS_Store | */.DS_Store) ;;
          data/* | figs/*) at_root="$at_root $top" ;;
          single_nuclei | spatial | other) in_data="$in_data data/$top" ;;
          *) odd="$odd $top" ;;
        esac
      done
      if [[ -n "$odd" || -z "$at_root$in_data" || (-n "$at_root" && -n "$in_data") ]]; then
        echo "$name has an unexpected layout (top level:$odd$at_root$in_data)." >&2
        echo "Stopped before unpacking; the archive is kept in data/.download/." >&2
        exit 1
      fi
      if [[ -n "$at_root" ]]; then
        echo "Unpacking $name into the repo root ($at_root ) ..."
        tar -xf "$file" -C "$REPO_ROOT" --exclude '._*' --exclude .DS_Store
      else
        echo "Unpacking $name into data/ ($in_data ) ..."
        tar -xf "$file" -C "$REPO_ROOT/data" --exclude '._*' --exclude .DS_Store
        prefix="data/"
      fi
      # Remember the archive's first and last file to detect later deletions.
      placed=$(grep -v -E '/$|(^|/)\._|(^|/)\.DS_Store$' "$list" | sed -n '1p;$p' | sed "s|^|$prefix|")
      rm -f "$file" "$list"
      ;;
    *)
      mv -f "$file" "$REPO_ROOT/data/$name"
      echo "Placed $name in data/"
      placed="data/$name"
      ;;
  esac
  mkdir -p "$MARKERS"
  printf '%s\n%s\n' "$md5" "$placed" >"$MARKERS/$name.done"
}

listing=$(list_record) || { ask_token && listing=$(list_record); } || {
  echo "Could not list the files of Zenodo record $RECORD." >&2
  echo "If it is not public yet, run this in a terminal to be asked for the share link, or set ZENODO_TOKEN." >&2
  exit 1
}

if [[ "${1:-}" == "--list" ]]; then
  printf '%s\n' "$listing" | awk -F'\t' '{ printf "%-45s %8.2f GB\n", $1, $2 / 1e9 }'
  exit 0
fi

mkdir -p "$DOWNLOADS"
found=" "
while IFS=$'\t' read -r -u 3 key size md5; do
  if [[ $# -gt 0 && " $* " != *" $key "* ]]; then continue; fi
  found="$found$key "
  if in_place "$MARKERS/$key.done" "$md5"; then
    echo "$key is already in place, skipping."
    continue
  fi
  out="$DOWNLOADS/$key"
  if [[ ! -f "$out" || "$(md5_of "$out")" != "$md5" ]]; then
    echo "Downloading $key ($(awk -v s="$size" 'BEGIN { printf "%.2f GB", s / 1e9 }')) ..."
    zenodo_curl --progress-bar -C - -o "$out" "$API/$key/content" ||
      { ask_token && zenodo_curl --progress-bar -C - -o "$out" "$API/$key/content"; } ||
      { echo "Download of $key failed." >&2; exit 1; }
  fi
  if [[ "$(md5_of "$out")" != "$md5" ]]; then
    rm -f "$out"
    echo "Checksum mismatch for $key; removed it, please re-run." >&2
    exit 1
  fi
  unpack "$out" "$md5"
done 3<<<"$listing"

for name in "$@"; do
  [[ "$found" == *" $name "* ]] || echo "Not in the record: $name (see --list)" >&2
done
rmdir "$DOWNLOADS" 2>/dev/null || true
echo "Done."
