#!/bin/bash
#SBATCH --account=def-shaferab
#SBATCH --time=23:59:00
#SBATCH --cpus-per-task=48
#SBATCH --mem=250G
#SBATCH --job-name=hifiasm
set -euo pipefail

# Load Modules
module load StdEnv/2020 samtools hifiasm/0.19.5

# Base Paths
SPERM="/home/devan/projects/rrg-shaferab/devan/Odo_HiFi/SPERM/HiFi_3"
BASE_DIR=$(pwd)

# Loop over individuals
for S in Lakota 838; do
  echo "Starting assembly for individual: $S"

  # Prepare Directories
  mkdir -p "$BASE_DIR/$S"
  cd "$BASE_DIR/$S" || exit

  # Generate FOFNs
  ls "$SPERM"/"${S}"/*.bam > "${S}".fofn
  echo "fofn Genereated for "${S}""

  # 1. BAM -> FASTQ (hifiasm can't read BAM)
  for b in "$SPERM/$S/"*.bam; do
    samtools fastq -@48 "$b"
  done | gzip > "${S}.hifi.fq.gz"

  # 2. Assemble
  hifiasm -o "$S" -t 48 "${S}.hifi.fq.gz"

  # 3. GFA -> FASTA
  for g in bp.p_ctg bp.hap1.p_ctg bp.hap2.p_ctg; do
    awk '/^S/{print ">"$2"\n"$3}' "${S}.${g}.gfa" > "${S}.${g}.fa"
  done

  # 4. Build the two files the tool wants
  cp "${S}.bp.p_ctg.fa" "${S}_haploid.fa"
  cat "${S}.bp.hap1.p_ctg.fa" "${S}.bp.hap2.p_ctg.fa" > "${S}_diploid.fa"

  samtools faidx "${S}_haploid.fa"
  samtools faidx "${S}_diploid.fa"

echo "Finished processing $S"
  echo "-----------------------------------"

done
