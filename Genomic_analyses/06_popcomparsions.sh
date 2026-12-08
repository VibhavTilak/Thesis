
#!/bin/bash
set -euo pipefail

ROOT="/mnt/hdd/vishwa/vibhav/04_shared_SNPs"
BASE="/mnt/hdd/vishwa/vibhav/03_ANGSD"

COMBINED="$ROOT/08_combined_GL/union_11species.combined.beagle.gz"
MASTER="$ROOT/union_11species.refalt.sites"

OUT="$ROOT/09_population_comparisons"
THREADS=8

PCANGSD_BIN="$(command -v pcangsd || true)"
NGSDIST_BIN="$HOME/softs/ngsDist/ngsDist"

species=(Acin Alpo Arst Arsu Cypa Geci Peru Poho Pyjo Rhat Zopa)
mkdir -p "$OUT"
NSITES=$(wc -l < "$MASTER")

# STEP 1: MAP ANGSD INDIVIDUALS TO POPULATIONS
python3 - "$COMBINED" "$OUT" "$ROOT" "$NSITES" <<'PY'
import gzip
import re
import os
import sys
from contextlib import ExitStack
combined, out, root, expected_sites = sys.argv[1:]
expected_sites = int(expected_sites)
species = [
    "Acin", "Alpo", "Arst", "Arsu", "Cypa", "Geci",
    "Peru", "Poho", "Pyjo", "Rhat", "Zopa"
]
code_to_pop = {
    "NP": "NPG",
    "SP": "SPG",
    "SG": "SGO",
    "NG": "NGO"
}
comparisons = {
    "NPG_vs_SPG": ("NPG", "SPG"),
    "SGO_vs_NGO": ("SGO", "NGO")
}
# Read combined Beagle header.
with gzip.open(combined, "rt") as f:
    header = f.readline().split()
if header[:3] != ["marker", "allele1", "allele2"]:
    raise SystemExit("Unexpected Beagle header.")
if (len(header) - 3) % 3:
    raise SystemExit("Invalid Beagle column count.")
header_indices = {sp: [] for sp in species}
for i in range((len(header) - 3) // 3):
    name = header[3 + 3*i]
    if header[3 + 3*i:6 + 3*i] != [name]*3:
        raise SystemExit(f"Invalid GL header triplet: {name}")
    match = re.fullmatch(r"([A-Za-z0-9]+)_Ind(\d+)", name)
    if not match:
        raise SystemExit(f"Unexpected individual identifier: {name}")
    sp = match.group(1)
    ind = int(match.group(2))
    if sp not in species:
        raise SystemExit(f"Unexpected species: {sp}")
    header_indices[sp].append((ind, i))

samples = []
for sp in species:
    argfile = f"{root}/07_shared_GL/{sp}/{sp}_shared.arg"
    if not os.path.isfile(argfile):
        raise SystemExit(f"Missing ANGSD ARG file: {argfile}")
    with open(argfile) as f:
        argtext = f.read()
    match = re.search(r"(?:^|\s)-bam\s+(\S+)", argtext)
    if not match:
        raise SystemExit(f"Cannot find BAM list in {argfile}")
    bamlist = match.group(1)
    if not os.path.isfile(bamlist):
        raise SystemExit(f"BAM list recorded in ARG is missing: {bamlist}")

    with open(bamlist) as f:
        bam_paths = [
            line.strip().split()[0]
            for line in f
            if line.strip() and not line.lstrip().startswith("#")
        ]

    indices = sorted(header_indices[sp])

    if [x[0] for x in indices] != list(range(len(indices))):
        raise SystemExit(f"{sp}: Individual indices are not consecutive from Ind0.")

    if len(bam_paths) != len(indices):
        raise SystemExit(
            f"{sp}: Beagle has {len(indices)} individuals but "
            f"BAM list has {len(bam_paths)} entries."
        )

    print(f"\n{sp}: {len(indices)} individuals")

    for ind, column_index in indices:

        bam = bam_paths[ind]
        basename = os.path.basename(bam)
        pop_match = re.search(
            r"_(NP|SP|SG|NG)_filtered",
            basename
        )
        if not pop_match:
            raise SystemExit(
                f"Cannot identify population from BAM filename: {basename}"
            )

        code = pop_match.group(1)
        population = code_to_pop[code]
        sample = re.sub(r"\.bam$", "", basename)
        sample = re.sub(r"_filtered.*$", "", sample)

        samples.append({
            "index": column_index,
            "sample": sample,
            "species": sp,
            "code": code,
            "population": population
        })
        print(f"  Ind{ind}: {sample} -> {population}")

# Save complete sample mapping.
with open(f"{out}/sample_population_map.tsv", "w") as f:
    f.write("sample\tspecies\tcode\tpopulation\n")
    for s in samples:
        f.write(
            f"{s['sample']}\t{s['species']}\t"
            f"{s['code']}\t{s['population']}\n"
        )



selections = {}

for sp in species:

    for comparison, (pop1, pop2) in comparisons.items():

        selected = [
            s for s in samples
            if s["species"] == sp
            and s["population"] in (pop1, pop2)
        ]
        counts = {
            pop: sum(s["population"] == pop for s in selected)
            for pop in (pop1, pop2)
        }
        if counts[pop1] < 2 or counts[pop2] < 2:
            raise SystemExit(
                f"{sp} {comparison}: insufficient individuals: {counts}"
           )
        selections[(sp, comparison)] = selected

        print(f"{sp} {comparison}: {counts}")

# Create 22 pair-specific Beagle files.
with ExitStack() as stack:

    writers = {}

    for (sp, comparison), selected in selections.items():

        directory = f"{out}/{sp}/{comparison}"
        os.makedirs(directory, exist_ok=True)
        beagle = f"{directory}/{sp}_{comparison}.beagle.gz"

        writers[(sp, comparison)] = stack.enter_context(
            gzip.open(beagle, "wt", compresslevel=6)
        )
        output_header = ["marker", "allele1", "allele2"]

        for s in selected:
            output_header.extend([s["sample"]]*3)

        writers[(sp, comparison)].write(
            "\t".join(output_header) + "\n"
        )

        with open(f"{directory}/samples.tsv", "w") as mf, \
             open(f"{directory}/labels.txt", "w") as lf:

            mf.write("sample\tpopulation\n")

            for s in selected:
                mf.write(f"{s['sample']}\t{s['population']}\n")
                lf.write(s["sample"] + "\n")

    nrows = 0

    with gzip.open(combined, "rt") as f:
        next(f)
        for line in f:

            fields = line.split()

            if len(fields) != len(header):
                raise SystemExit(
                    f"Incorrect GL columns at row {nrows+1}"
                )

            for key, selected in selections.items():

                output_fields = fields[:3]

                for s in selected:
                    start = 3 + 3*s["index"]
                    output_fields.extend(fields[start:start+3])

                writers[key].write(
                    "\t".join(output_fields) + "\n"
                )
            nrows += 1

if nrows != expected_sites:
    raise SystemExit(
        f"Expected {expected_sites} sites but found {nrows}"
    )
print(f"\nSites extracted: {nrows:,}")
print("22 population-specific Beagle files created.")

PY


# STEP 2: PCA PLOTTING SCRIPT

cat > "$OUT/plot_pcangsd.R" <<'RS'

args <- commandArgs(trailingOnly = TRUE)

prefix <- args[1]
metadata_file <- args[2]

meta <- read.delim(metadata_file, stringsAsFactors = FALSE)

C <- as.matrix(read.table(
    paste0(prefix, ".cov"),
    header = FALSE
))

if (nrow(C) != nrow(meta) || ncol(C) != nrow(meta)) {
    stop("Covariance matrix and sample metadata do not match.")
}

C <- (C + t(C)) / 2

e <- eigen(C, symmetric = TRUE)

ord <- order(e$values, decreasing = TRUE)

values <- e$values[ord]
vectors <- e$vectors[, ord, drop = FALSE]

positive_values <- pmax(values, 0)
denom <- sum(positive_values)

if (denom <= 0 || length(values) < 2) {
    stop("Unable to calculate two meaningful PCs.")
}

df <- data.frame(
    sample = meta$sample,
    population = factor(meta$population),
    PC1 = vectors[, 1],
    PC2 = vectors[, 2]
)

write.table(
    df,
    paste0(prefix, ".eigenvectors.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

p1 <- round(100 * positive_values[1] / denom, 2)
p2 <- round(100 * positive_values[2] / denom, 2)

pop_levels <- levels(df$population)
pop_cols <- seq_along(pop_levels)
point_cols <- pop_cols[as.integer(df$population)]

pdf(
    paste0(prefix, ".PCA.pdf"),
    width = 7,
    height = 6
)

plot(
    df$PC1,
    df$PC2,
    pch = 21,
    bg = point_cols,
    col = "black",
    cex = 1.3,
    xlab = paste0("PC1 (", p1, "%)"),
    ylab = paste0("PC2 (", p2, "%)"),
    main = basename(prefix)
)

legend(
    "topright",
    legend = pop_levels,
    pt.bg = pop_cols,
    pch = 21,
    bty = "n"
)

dev.off()

cat("PCA plot saved:", paste0(prefix, ".PCA.pdf"), "\n")

RS


# STEP 3: PCAngsd AND ngsDist
SUMMARY="$OUT/analysis_manifest.tsv"

printf "Species\tComparison\tIndividuals\tSites\tPCA_plot\tDistance_matrix\n" > "$SUMMARY"

for sp in "${species[@]}"; do

    for comparison in NPG_vs_SPG SGO_vs_NGO; do

        DIR="$OUT/$sp/$comparison"

        BEAGLE="$DIR/${sp}_${comparison}.beagle.gz"
        META="$DIR/samples.tsv"
        LABELS="$DIR/labels.txt"

        NIND=$(wc -l < "$LABELS")

        echo
       
        echo "$sp: $comparison"
        echo "Individuals: $NIND"
        echo "Sites: $NSITES"
     

        # PCAngsd
        PCA_PREFIX="$DIR/${sp}_${comparison}.PCAngsd"

        echo "Running PCAngsd..."

        "$PCANGSD_BIN" \
            -b "$BEAGLE" \
            -e 2 \
            -t "$THREADS" \
            --maf 0.05 \
            -o "$PCA_PREFIX" \
            > "${PCA_PREFIX}.run.log" 2>&1

        if [[ ! -s "${PCA_PREFIX}.cov" ]]; then
            echo "ERROR: PCAngsd covariance matrix missing."
            tail -n 40 "${PCA_PREFIX}.run.log"
            exit 1
        fi

        Rscript "$OUT/plot_pcangsd.R" \
            "$PCA_PREFIX" "$META" \
            > "${PCA_PREFIX}.plot.log" 2>&1

        # ngsDist
        DIST="$DIR/${sp}_${comparison}.dist"

        echo "Running ngsDist..."

        "$NGSDIST_BIN" \
            --geno "$BEAGLE" \
            --probs \
            --pairwise_del \
            --n_ind "$NIND" \
            --n_sites "$NSITES" \
            --labels "$LABELS" \
            --out "$DIST" \
            --n_threads "$THREADS" \
            > "${DIST}.log" 2>&1

        if [[ ! -s "$DIST" ]]; then
            echo "ERROR: ngsDist distance matrix missing."
            tail -n 40 "${DIST}.log"
            exit 1
        fi

    done
done


echo "Results directory: $OUT"
echo "Sample map: $OUT/sample_population_map.tsv"
echo "Manifest: $SUMMARY"
echo "complete"