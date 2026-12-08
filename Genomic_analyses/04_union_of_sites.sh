#!/bin/bash
set -euo pipefail

OUT="/mnt/hdd/vishwa/vibhav/04_shared_SNPs"
GL_DIR="$OUT/07_shared_GL"
MASTER="$OUT/union_11species.refalt.sites"
MERGE_DIR="$OUT/08_combined_GL"
FINAL="$MERGE_DIR/union_11species.combined.beagle.gz"
species=(Acin Alpo Arst Arsu Cypa Geci Peru Poho Pyjo Rhat Zopa)

mkdir -p "$MERGE_DIR"

#sorts the species wise files..
for sp in "${species[@]}"; do

    FILE="$GL_DIR/$sp/${sp}_shared.beagle.gz"

    if [[ ! -s "$FILE" ]]; then
        echo "ERROR: Missing $FILE"
        exit 1
    fi

    echo "Sorting $sp"

    zcat "$FILE" |
    awk '
    NR==1 {next}
    {
        marker=$1

        if (!match(marker, /_[0-9]+$/)) {
            print "Invalid marker: " marker > "/dev/stderr"
            exit 1
        }

        chrom=substr(marker, 1, RSTART-1)
        pos=substr(marker, RSTART+1)

        printf "%s\t%020d\t%s\n", chrom, pos, $0
    }' |
    LC_ALL=C sort -T "$TMP" -t $'\t' -k1,1 -k2,2 \
    > "$TMP/${sp}.sorted.tsv"

done


export OUT GL_DIR MASTER MERGE_DIR FINAL TMP

python3 - <<'PY'
import os
import gzip
species = [
    "Acin", "Alpo", "Arst", "Arsu", "Cypa", "Geci",
    "Peru", "Poho", "Pyjo", "Rhat", "Zopa"
]
out = os.environ["OUT"]
gl_dir = os.environ["GL_DIR"]
master = os.environ["MASTER"]
final = os.environ["FINAL"]
tmp = os.environ["TMP"]
base_code = {"A": "0", "C": "1", "G": "2", "T": "3"}
headers = {}
gl_counts = {}
streams = {}
current = {}

# Read the original Beagle headers and determine sample counts.
combined_header = ["marker", "allele1", "allele2"]

for sp in species:
    path = f"{gl_dir}/{sp}/{sp}_shared.beagle.gz"

    with gzip.open(path, "rt") as f:
        header = f.readline().split()

    if header[:3] != ["marker", "allele1", "allele2"]:
        raise ValueError(f"Unexpected Beagle header: {sp}")

    values = header[3:]

    if len(values) % 3 != 0:
        raise ValueError(f"Invalid number of GL columns: {sp}")

    headers[sp] = header
    gl_counts[sp] = len(values)

    for i in range(0, len(values), 3):
        group = values[i:i+3]

        if len(set(group)) != 1:
            raise ValueError(f"Sample header mismatch: {sp}, {group}")

        sample_name = f"{sp}_{group[0]}"
        combined_header.extend([sample_name] * 3)

print(f"Total individuals: {(len(combined_header)-3)//3}")
print(f"Total output columns: {len(combined_header)}")


# Read one sorted species file at a time, maintaining one row in memory.....
def read_rows(sp):
    path = f"{tmp}/{sp}.sorted.tsv"

    with open(path) as f:
        for line in f:
            chrom, padded_pos, raw = line.rstrip("\n").split("\t", 2)
            fields = raw.split()

            expected = len(headers[sp])

            if len(fields) != expected:
                raise ValueError(
                    f"{sp}: incorrect number of fields at {fields[0]}"
                )

            marker_chrom, marker_pos = fields[0].rsplit("_", 1)

            if marker_chrom != chrom or int(marker_pos) != int(padded_pos):
                raise ValueError(f"{sp}: marker sorting mismatch")

            yield (chrom, int(padded_pos), fields)


for sp in species:
    streams[sp] = iter(read_rows(sp))
    current[sp] = next(streams[sp], None)

present = {sp: 0 for sp in species}
missing = {sp: 0 for sp in species}

total_sites = 0

with gzip.open(final, "wt", compresslevel=6) as out_file:

    out_file.write("\t".join(combined_header) + "\n")

    with open(master) as master_file:

        for line in master_file:

            chrom, pos, ref, alt = line.split()
            pos = int(pos)

            if ref not in base_code or alt not in base_code or ref == alt:
                raise ValueError(f"Invalid master alleles: {chrom}:{pos}")

            key = (chrom, pos)
            marker = f"{chrom}_{pos}"

            row = [
                marker,
                base_code[ref],
                base_code[alt]
            ]

            for sp in species:

                observed = current[sp]

                if observed is not None and observed[:2] < key:
                    raise ValueError(
                        f"{sp}: unexpected or duplicate marker "
                        f"{observed[2][0]} before {marker}"
                    )

                if observed is not None and observed[:2] == key:

                    fields = observed[2]

                    expected_alleles = [
                        base_code[ref],
                        base_code[alt]
                    ]

                    if fields[1:3] != expected_alleles:
                        raise ValueError(
                            f"{sp}: allele mismatch at {marker}. "
                            f"Expected {expected_alleles}, "
                            f"found {fields[1:3]}"
                        )

                    row.extend(fields[3:])
                    present[sp] += 1

                    current[sp] = next(streams[sp], None)

                else:

                    # Missing site: uninformative GL for every individual.
                    row.extend(["0.333333"] * gl_counts[sp])
                    missing[sp] += 1

            out_file.write("\t".join(row) + "\n")
            total_sites += 1


# Make sure no unexpected markers remain outside the master list.
for sp in species:
    if current[sp] is not None:
        raise ValueError(
            f"{sp}: unexpected marker remaining: {current[sp][2][0]}"
        )


print(f"Master positions: {total_sites:,}")

for sp in species:
    print(
        f"{sp}: present={present[sp]:,} | "
        f"missing={missing[sp]:,}"
    )

print(f"\nCombined dataset: {final}")
print(f"Data rows: {total_sites:,}")
print(f"Total columns: {len(combined_header)}")
print("MERGE COMPLETED SUCCESSFULLY")
PY



echo "complete"
