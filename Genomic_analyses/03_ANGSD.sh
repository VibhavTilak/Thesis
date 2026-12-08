#!/bin/bash
set -euo pipefail

#This will take care of even re-indexing the reference.. if required!. Some find it convenieint to mindex the reference
#while variant calling. here the variants are called using beagle likliehood model with SAMTOOLS as the GL model.

# Paths
BAM_DIR="/mnt/hdd/vishwa/vibhav/02_mapping/Zopa"
REF="/mnt/hdd/vishwa/vibhav/corvus_ref/GCA_987196915.1_bCorCor1.hap1.1_genomic.fna"
OUTDIR="/mnt/hdd/vishwa/vibhav/03_ANGSD/Zopa"
SAMTOOLS="/home/birdlab/miniconda3/envs/phyluce-1.7.3/bin/samtools"
THREADS=8
MIN_IND=14 #Adviced to be at 70% of the total individuals. 

mkdir -p "$OUTDIR" "$OUTDIR/mapping_QC"

# Check inputs
for f in "$REF" "$SAMTOOLS"; do
    [[ -f "$f" ]] || { echo "ERROR: Missing file: $f"; exit 1; }
done

command -v angsd >/dev/null || {
    echo "ERROR: ANGSD not found"
    exit 1
}

[[ -f "${REF}.fai" ]] || "$SAMTOOLS" faidx "$REF"

# Generate BAM list
shopt -s nullglob
bams=("$BAM_DIR"/*_filtered_sorted.bam)

if [[ ${#bams[@]} -ne 20 ]]; then
    echo "ERROR: Expected 20 BAMs, found ${#bams[@]}"
    exit 1
fi

bamlist="${OUTDIR}/bamlist_Zopa.txt"
printf '%s\n' "${bams[@]}" > "$bamlist"

echo "Found ${#bams[@]} individuals."

# Check BAMs and generate mapping QC
for bam in "${bams[@]}"; do

    sample=$(basename "$bam" .bam)

    echo "Checking $sample..."

    "$SAMTOOLS" quickcheck -v "$bam"

    if [[ ! -f "${bam}.bai" ]]; then
        "$SAMTOOLS" index -@ "$THREADS" "$bam"
    fi

    "$SAMTOOLS" flagstat "$bam" \
        > "${OUTDIR}/mapping_QC/${sample}.flagstat.txt"

    "$SAMTOOLS" coverage "$bam" \
        > "${OUTDIR}/mapping_QC/${sample}.coverage.txt"

done

# ANGSD genotype likelihoods and SNP discovery
angsd \
    -bam "$bamlist" \
    -ref "$REF" \
    -GL 1 \
    -doMajorMinor 1 \
    -doMaf 1 \
    -doGlf 2 \
    -SNP_pval 1e-6 \
    -minMaf 0.05 \
    -skipTriallelic 1 \
    -minInd "$MIN_IND" \
    -minMapQ 20 \
    -minQ 20 \
    -setMinDepth 28 \     #3x was the minimum coverage
    -setMaxDepth 540 \    #kept as 30X.. better to keep it high as we wont miss any high coverage sites.  
    -setMinDepthInd 2 \
    -setMaxDepthInd 30 \
    -uniqueOnly 1 \
    -remove_bads 1 \
    -only_proper_pairs 1 \
    -C 50 \
    -baq 1 \
    -doCounts 1 \
    --ignore-RG 0 \
    -nThreads "$THREADS" \
    -out "${OUTDIR}/Zopa_ALL"

echo "ANGSD completed: $(date)"

# Count retained SNPs
n_mafs=$(gzip -cd "${OUTDIR}/Zopa_ALL.mafs.gz" | awk 'END {print NR-1}')
n_beagle=$(gzip -cd "${OUTDIR}/Zopa_ALL.beagle.gz" | awk 'END {print NR-1}')


echo "Individuals: 18"
echo "ANGSD MAF SNPs: $n_mafs"
echo "BEAGLE sites:   $n_beagle"

if [[ "$n_mafs" -ne "$n_beagle" ]]; then
    echo "WARNING: MAF and BEAGLE site counts differ!"
fi

echo "BEAGLE: ${OUTDIR}/Zopa_ALL.beagle.gz"
echo "MAFS:   ${OUTDIR}/Zopa_ALL.mafs.gz"
echo "complete"
