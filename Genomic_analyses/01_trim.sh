#!/bin/bash
set -euo pipefail

trimmomatic="/home/birdlab/softs/Trimmomatic-0.39/trimmomatic-0.39.jar"
adapter="/home/birdlab/softs/Trimmomatic-0.39/adapters/TruSeq3-PE.fa"
outpath="/mnt/hdd/vishwa/vibhav/trimTBBFC"
trimpath="$outpath/trimlog"

mkdir -p "$outpath" "$trimpath"


# Function to trim paired-end FASTQ files
trim_sample() {

    local R1="$1"
    local R2="$2"
    local filename

    filename=$(basename "$R1" _R1_001.fastq.gz)

    /usr/bin/java -jar "$trimmomatic" PE \
        -phred33 \
        -threads 30 \
        -summary "$trimpath/${filename}.txt" \
        "$R1" \
        "$R2" \
        "$outpath/${filename}_R1_paired.fastq.gz" \
        "$outpath/${filename}_R1_unpaired.fastq.gz" \
        "$outpath/${filename}_R2_paired.fastq.gz" \
        "$outpath/${filename}_R2_unpaired.fastq.gz" \
        "ILLUMINACLIP:${adapter}:2:30:10:2:True" \
        LEADING:3 \
        TRAILING:3 \
        MINLEN:36

    echo "Completed: $filename"
}

#mention paths

trim_sample \
"/mnt/SERB_NAS_Biogeography/raw-genomics/Naman_Ch2_NCGM-2197_NCGM-2691_lcwgs/40907400357-113-NCGM-2691_L001_R1_001.fastq.gz" \
"/mnt/SERB_NAS_Biogeography/raw-genomics/Naman_Ch2_NCGM-2197_NCGM-2691_lcwgs/40907400357-113-NCGM-2691_L001_R2_001.fastq.gz"

trim_sample \
"/mnt/SERB_NAS_Biogeography/raw-genomics/Naman_Ch2_NCGM-2197_NCGM-2691_lcwgs/40907400355-111-NCGM-2691_L001_R1_001.fastq.gz" \
"/mnt/SERB_NAS_Biogeography/raw-genomics/Naman_Ch2_NCGM-2197_NCGM-2691_lcwgs/40907400355-111-NCGM-2691_L001_R2_001.fastq.gz"

trim_sample \
"/mnt/SERB_NAS_Biogeography/raw-genomics/Naman_Ch2_NCGM-2197_NCGM-2691_lcwgs/40907400394-150-NCGM-2691_L001_R1_001.fastq.gz" \
"/mnt/SERB_NAS_Biogeography/raw-genomics/Naman_Ch2_NCGM-2197_NCGM-2691_lcwgs/40907400394-150-NCGM-2691_L001_R2_001.fastq.gz"

trim_sample \
"/mnt/SERB_NAS_Biogeography/raw-genomics/Naman_Ch2_NCGM-2197_NCGM-2691_lcwgs/40907400354-110-NCGM-2691_L001_R1_001.fastq.gz" \
"/mnt/SERB_NAS_Biogeography/raw-genomics/Naman_Ch2_NCGM-2197_NCGM-2691_lcwgs/40907400354-110-NCGM-2691_L001_R2_001.fastq.gz"

trim_sample \
"/mnt/SERB_NAS_Biogeography/raw-genomics/NCGM-5402/FTP_6048_14102026/00_Raw_Data/60907406729-Z185-NCGM-5402_L001_R1_001.fastq.gz" \
"/mnt/SERB_NAS_Biogeography/raw-genomics/NCGM-5402/FTP_6048_14102026/00_Raw_Data/60907406729-Z185-NCGM-5402_L001_R2_001.fastq.gz"

trim_sample \
"/mnt/SERB_NAS_Biogeography/raw-genomics/NCGM-5402/FTP_6048_14102026/00_Raw_Data/60907406730-Z4083-NCGM-5402_L001_R1_001.fastq.gz" \
"/mnt/SERB_NAS_Biogeography/raw-genomics/NCGM-5402/FTP_6048_14102026/00_Raw_Data/60907406730-Z4083-NCGM-5402_L001_R2_001.fastq.gz"

trim_sample \
"/mnt/SERB_NAS_Biogeography/raw-genomics/NCGM-5402/FTP_6048_14102026/00_Raw_Data/60907406731-Z4027-NCGM-5402_L001_R1_001.fastq.gz" \
"/mnt/SERB_NAS_Biogeography/raw-genomics/NCGM-5402/FTP_6048_14102026/00_Raw_Data/60907406731-Z4027-NCGM-5402_L001_R2_001.fastq.gz"

trim_sample \
"/mnt/SERB_NAS_Biogeography/raw-genomics/NCGM-5402/FTP_6048_14102026/00_Raw_Data/60907406737-Z7602-NCGM-5402_L001_R1_001.fastq.gz" \
"/mnt/SERB_NAS_Biogeography/raw-genomics/NCGM-5402/FTP_6048_14102026/00_Raw_Data/60907406737-Z7602-NCGM-5402_L001_R2_001.fastq.gz"

trim_sample \
"/mnt/SERB_NAS_Biogeography/raw-genomics/NCGM-5402/FTP_6048_14102026/00_Raw_Data/60907406739-Z7608-NCGM-5402_L001_R1_001.fastq.gz" \
"/mnt/SERB_NAS_Biogeography/raw-genomics/NCGM-5402/FTP_6048_14102026/00_Raw_Data/60907406739-Z7608-NCGM-5402_L001_R2_001.fastq.gz"

trim_sample \
"/mnt/SERB_NAS_Biogeography/raw-genomics/NCGM-5517/FTP_6213_18112026/00_Raw_Data/61007406645-Z0056-NCGM-5517_L001_R1_001.fastq.gz" \
"/mnt/SERB_NAS_Biogeography/raw-genomics/NCGM-5517/FTP_6213_18112026/00_Raw_Data/61007406645-Z0056-NCGM-5517_L001_R2_001.fastq.gz"


echo "complete"