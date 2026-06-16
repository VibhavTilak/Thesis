#!/bin/bash

SRC="/mnt/c/Users/vibha/Downloads/BCFU Study"
OUT="$SRC/BCFU_WAV"

mkdir -p "$OUT"

find "$SRC" -type f \( -iname "*.mp3" -o -iname "*.m4a" \) -print0 |
while IFS= read -r -d '' infile; do

    base=$(basename "${infile%.*}")
    outfile="$OUT/${base}.wav"

    echo "Converting: $(basename "$infile")"

    ffmpeg -nostdin -loglevel warning -y \
           -i "$infile" \
           -acodec pcm_s16le \
           -ac 1 \
           "$outfile"

done

echo "Done! WAV files are in:"
echo "$OUT"
