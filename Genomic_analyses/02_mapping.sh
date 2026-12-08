#!/bin/bash
set -euo pipefail

#will take care of mapping and sorting and filtering.. here I will map everything to the same reference that is 
#Corvus Raven. This is a common outgroup found using the MRCA (most recent common ancestor ananlysis)
#this even does a preimnary QC, though using Qualimap is recommended (BURN RAM FOR A GOOD CAUSE :)) 

# Paths
inpath="/mnt/SERB_NAS_Biogeography/Naman/Ch3/rerun_070725/trimmed-reads/Zopa"
outpath="/mnt/hdd/vishwa/vibhav/02_mapping/Zopa"
reffile="/mnt/hdd/vishwa/vibhav/corvus_ref/GCA_987196915.1_bCorCor1.hap1.1_genomic.fna"
email="tilak_20221152@students.iisertirupati.ac.in"

# Software paths
bwa="/home/birdlab/softs/bwa/bwa"
samtools="/home/birdlab/miniconda3/envs/phyluce-1.7.3/bin/samtools"
picard="/home/birdlab/softs/picard.jar"

# Setup
mkdir -p "$outpath" "$outpath/tmp"

# Check inputs
for f in "$reffile" "$bwa" "$samtools" "$picard"; do
    [[ -f "$f" ]] || { echo "ERROR: Missing file: $f"; exit 1; }
done

# Index reference if required... advised to index using samtools.faidx
if [[ ! -f "${reffile}.bwt" ]]; then
    "$bwa" index "$reffile"
fi

# Start notification gives the email
echo "Starting Zopa ddRAD mapping at $(date)" \
    | mail -s "Mapping Started - Zopa" "$email"

# Loop through paired-end FASTQs
shopt -s nullglob
r1_files=("${inpath}"/*_R1_paired.fastq.gz)

if [[ ${#r1_files[@]} -eq 0 ]]; then
    echo "ERROR: No R1 paired FASTQs found in $inpath"
    exit 1
fi

echo "Found ${#r1_files[@]} samples."

for i in "${r1_files[@]}"; do

    file=$(basename "$i" _R1_paired.fastq.gz)
    r2="${inpath}/${file}_R2_paired.fastq.gz"

    [[ -f "$r2" ]] || {
        echo "ERROR: Missing R2 for $file"
        exit 1
    }

    echo "Processing sample: $file"

    # Step 1: BWA MEM
    echo "Mapping $file with BWA MEM..."

    "$bwa" mem -t 8 -M \
        -R "@RG\tID:${file}\tSM:${file}\tLB:IlluminaWGS\tPL:ILLUMINA" \
        "$reffile" "$i" "$r2" |
    "$samtools" view -bh - |
    "$samtools" sort -@ 8 \
        -T "${outpath}/tmp/${file}_tmp" \
        -o "${outpath}/${file}_mapped.bam" -

    # Step 2: Filter by mapping quality
    echo "Filtering $file BAM for quality >= 20"

    "$samtools" view -bh -F 4 -q 20 \
        -o "${outpath}/${file}_filtered.bam" \
        "${outpath}/${file}_mapped.bam"

    # Step 3: Final sort
    echo "Sorting filtered BAM for $file..."

    "$samtools" sort -@ 8 \
        -T "${outpath}/tmp/${file}_sort" \
        -o "${outpath}/${file}_filtered_sorted.bam" \
        "${outpath}/${file}_filtered.bam"

    echo "Completed alignment + sorting for $file"

done

# Completion notification
echo "Zopa ddRAD mapping completed at $(date)" \
    | mail -s "Mapping Pipeline Finished - Zopa" "$email"
echo "complete"
