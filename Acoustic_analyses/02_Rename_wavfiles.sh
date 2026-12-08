#!/bin/bash

CSV="/mnt/c/Users/vibha/Downloads/Vibhav_thesis_acoustics - Sheet38.csv"
DIR="/mnt/c/Users/vibha/Downloads/Malabar Flameback"

# Skip header, remove Windows CRs
tr -d '\r' < "$CSV" | tail -n +2 | \
while IFS=',' read -r ml renamed
do

    # Remove quotes if present
    ml=${ml//\"/}
    renamed=${renamed//\"/}

    for f in "$DIR/${ml}".*; do

        [[ -e "$f" ]] || continue

        ext="${f##*.}"

        echo "Renaming:"
        echo "  $(basename "$f")"
        echo "→ ${renamed}.${ext}"

        mv -v "$f" "$DIR/${renamed}.${ext}"

    done

done

echo "Done!"
