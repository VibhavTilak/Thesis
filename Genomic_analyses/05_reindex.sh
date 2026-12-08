#!/bin/bash
set -uo pipefail

#runs angsd on the intersected or the unioned sites. So that cross species comparison is possible upto some extent 

BASE="/mnt/hdd/vishwa/vibhav/03_ANGSD"
OUT="/mnt/hdd/vishwa/vibhav/04_shared_SNPs"

ANGSD="/home/birdlab/softs/angsd/angsd"
REF="/mnt/hdd/vishwa/vibhav/corvus_ref/GCA_987196915.1_bCorCor1.hap1.1_genomic.fna"
SITES="/mnt/hdd/vishwa/vibhav/04_shared_SNPs/union_11species.refalt.sites"
BAMLIST="/mnt/hdd/vishwa/vibhav/03_ANGSD/Zopa/bamlist_Zopa.txt"

DIR="/mnt/hdd/vishwa/vibhav/04_shared_SNPs/07_shared_GL/Zopa"
PREFIX="/mnt/hdd/vishwa/vibhav/04_shared_SNPs/07_shared_GL/Zopa/Zopa_shared"
LOG="/mnt/hdd/vishwa/vibhav/04_shared_SNPs/07_shared_GL/Zopa/Zopa_shared.log"
BEAGLE="/mnt/hdd/vishwa/vibhav/04_shared_SNPs/07_shared_GL/Zopa/Zopa_shared.beagle.gz"

mkdir -p "$DIR"


echo " RUNNING ANGSD: Zopa "

"$ANGSD" \
    -bam "$BAMLIST" \
    -ref "$REF" \
    -sites "$SITES" \
    -GL 1 \
    -doMajorMinor 3 \
    -doGlf 2 \
    -minInd 0 \
    -minMapQ 20 \
    -minQ 20 \
    -skipTriallelic 1 \
    -uniqueOnly 1 \
    -remove_bads 1 \
    -only_proper_pairs 1 \
    -C 50 \
    -baq 1 \
    --ignore-RG 0 \
    -nThreads 8 \
    -out "$PREFIX" 

echo "complete"


