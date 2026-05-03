#!/bin/bash
# Decode base64-encoded PNG data into binary files
OUT='/home/com4/.claude/skills/antismash-bgc/workspace/iteration-1/eval-0_without_skill/outputs'

# Read each .b64 file and decode to PNG
for f in "$OUT"/*.b64; do
  if [ -f "$f" ]; then
    png_file="${f%.b64}.png"
    base64 -d "$f" > "$png_file"
    echo "Created: $png_file ($(stat -c%s "$png_file") bytes)"
  fi
done
echo "Done!"
