#!/bin/bash
set -u
mkdir -p refs
fetch_public_eec_paper(){
  local id="$1"
  if ! test -s "refs/$id.pdf"; then
    curl -fLsS --retry 2 --max-time 90 "https://arxiv.org/pdf/$id" -o "refs/$id.tmp" && head -c 5 "refs/$id.tmp" | grep -q PDF && mv "refs/$id.tmp" "refs/$id.pdf"
  fi
  if test -s "refs/$id.pdf"; then
    pdftotext -layout "refs/$id.pdf" "refs/$id.txt"
    sha256sum "refs/$id.pdf"
  fi
}
export -f fetch_public_eec_paper
printf '%s\n' 1801.03219 1905.01310 2403.04077 2305.19311 1603.08927 1606.03453 1903.05314 2610.10734 | xargs -n 1 -P 8 bash -c 'fetch_public_eec_paper "$1"' sh
