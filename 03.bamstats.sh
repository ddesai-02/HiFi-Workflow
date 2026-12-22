#!/bin/bash
#SBATCH --account=def-shaferab
#SBATCH --time=5:59:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --array=0-1
set -euo pipefail
module load StdEnv/2023 samtools
S=(Lakota 838); S=${S[$SLURM_ARRAY_TASK_ID]}
samtools stats -@ 8 -F 0x900 -q 60 $S/${S}_diploid.bam | grep ^SN | cut -f2- > $S/${S}_diploid.mapq60.stats.txt
