#!/bin/sh
# The website = the built book (_book/) + the privacy page of the Windows app + its fonts.
# Used by GitHub and GitLab:  sh site/assemble.sh OUTPUT_DIR
set -eu
out="${1:?usage: sh site/assemble.sh OUTPUT_DIR}"
for f in _book/index.html _book/search.json _book/book-kindle.epub; do
  [ -s "$f" ] || { echo "missing: $f (run python tools/build_all.py and commit _book/)" >&2; exit 1; }
done
[ ! -e "$out" ] || { echo "$out already exists" >&2; exit 1; }
mkdir -p "$out/fonts"
cp -R _book/. "$out/"
cp site/privacy.html "$out/"
cp fonts/* "$out/fonts/"
echo "website: $(find "$out" -type f | wc -l) files, $(du -sh "$out" | cut -f1)"
