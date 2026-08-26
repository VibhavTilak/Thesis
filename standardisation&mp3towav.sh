#!/bin/bash

SRC="/mnt/c/Users/vibha/Downloads/ALPO"
OUT="$SRC/DIPA_44100"
FAILED="$OUT/failed_files.txt"

mkdir -p "$OUT"
> "$FAILED"

find "$SRC" -maxdepth 1 -type f \
    \( -iname "*.wav" -o -iname "*.mp3" -o -iname "*.m4a" \) \
    -print0 |
while IFS= read -r -d '' infile; do

    base=$(basename "${infile%.*}")
    outfile="$OUT/${base}.wav"

    echo "Converting: $(basename "$infile")"

    if ffmpeg -nostdin -loglevel error -y \
        -i "$infile" \
        -ar 44100 \
        -ac 1 \
        -c:a pcm_s16le \
        "$outfile"
    then
        echo "  SUCCESS"
    else
        echo "  FAILED: $(basename "$infile")"
        echo "$(basename "$infile")" >> "$FAILED"
        rm -f "$outfile"
    fi

done

echo ""
echo "========================================"
echo "Done!"
echo "Output:"
echo "$OUT"
echo ""
echo "Failed files:"
if [[ -s "$FAILED" ]]; then
    cat "$FAILED"
else
    echo "NONE"
fi
