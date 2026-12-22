#!/bin/bash
#SBATCH --account=def-shaferab
#SBATCH --time=23:59:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --array=0-1
#SBATCH --job-name=pbmm2
set -euo pipefail

# usage (from Odo_HiFi/): S=(Lakota 838); sbatch --array=0-$((2*${#S[@]}-1)) 02.pbmm2.sh "${S[@]}"

module load StdEnv/2023 samtools smrtlink/25.3.0.273777

REFS=(haploid diploid)
S=${@:$((SLURM_ARRAY_TASK_ID / 2 + 1)):1}
R=${REFS[$((SLURM_ARRAY_TASK_ID % 2))]}
[ -n "$S" ] || { echo "array index $SLURM_ARRAY_TASK_ID has no sample"; exit 1; }
cd "$SLURM_SUBMIT_DIR/$S"

SAMPLES=(Lakota 838)
S=${SAMPLES[$SLURM_ARRAY_TASK_ID]}
cd /project/6007974/devan/Odo_HiFi/$S

# pbmm2 align
pbmm2 align --preset HiFi --sort --strip -j $((SLURM_CPUS_PER_TASK - 4)) -J 4 -m 8G --sample "$S" \
    ${S}_${R}.fa ${S}.fofn ${S}_${R}.bam
samtools quickcheck ${S}_${R}.bam
