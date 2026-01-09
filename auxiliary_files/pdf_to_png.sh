#!/bin/bash

if [ -z "$1" ]; then
  echo "Usage: $0 /path/to/pdfs_folder"
  exit 1
fi

FOLDER="$1"
OUTDIR="$FOLDER/png"

mkdir -p "$OUTDIR"  # create output dir if it doesn't exist

for f in "$FOLDER"/*.pdf; do
  if [ ! -e "$f" ]; then
    echo "No PDF files found in $FOLDER"
    exit 1
  fi

  base=$(basename "$f" .pdf)
  echo "Converting $f to PNG..."
  pdftoppm -png -r 300 "$f" "$OUTDIR/$base"
if [ -f "$OUTDIR/${base}-1.png" ]; then
  mv "$OUTDIR/${base}-1.png" "$OUTDIR/${base}.png"
fi
done

echo "Done."

