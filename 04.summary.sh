#!/bin/bash
#SBATCH --account=def-shaferab
#SBATCH --time=6:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --job-name=dnm_summary
# usage: bash summary.sh > summary.md
set -euo pipefail

# Load Modules
module load StdEnv/2023 samtools

ODO=${ODO:-/project/6007974/devan/Odo_HiFi}
SAMPLES=(ovir:Lakota:Lakota ohem:MD838:838)   # species:pipeline_id:assembly_dir
T=${SLURM_CPUS_PER_TASK:-4}

declare -A V; IDS=(); STEPS=()
num() { awk -v x="$1" -v d="$2" -v f="$3" 'BEGIN{printf "%."f"f", x/d}'; }
pct() { awk -v a="$1" -v b="$2" 'BEGIN{printf "%.1f%%", 100*a/b}'; }

for x in "${SAMPLES[@]}"; do
  IFS=: read -r sp id dir <<< "$x"; IDS+=("$id")
  A=$ODO/$dir/$dir
  VC=$ODO/pacbio_var_call/results/variant_calling/$sp/$id/diploid
  RT=$ODO/repeatmasker/results/repeatmask/$sp/$id/${id}_diploid_final_table_sorted.txt
  ISO=$VC/${id}_final_mutation_table_no_clusters.tsv
  CLU=$VC/${id}_final_mutation_table_clusters.tsv
  LOG=$VC/${id}_dnm_filtration_log.txt
  ST=${A}_diploid.mapq60.stats.txt
  for f in ${A}.fofn ${A}_diploid.fa.fai ${A}_diploid.bam "$RT" "$ISO" "$CLU" "$LOG"; do
    [ -s "$f" ] || { echo "missing or empty: $f" >&2; exit 1; }
  done

  # MAPQ60 stats; recomputed only when the BAM is newer than the stats file
  [ "$ST" -nt ${A}_diploid.bam ] || samtools stats -@ "$T" -F 0x900 -q 60 ${A}_diploid.bam | grep ^SN | cut -f2- > "$ST"

  # assembly
  read -r tot h1 h2 n50 big < <(sort -k2,2nr ${A}_diploid.fa.fai | awk '
    {l[NR]=$2; t+=$2; if($1~/^h1/)h1+=$2; else if($1~/^h2/)h2+=$2; if($2>1e6)b+=$2}
    END{for(i=1;i<=NR;i++){c+=l[i]; if(c>=t/2){n=l[i];break}} print t,h1,h2,n,b}')
  masked=$(awk -F'\t' '{if($1!=c||$2>e){if(c!="")m+=e-s+1;c=$1;s=$2;e=$3}else if($3>e)e=$3} END{m+=e-s+1;print m}' "$RT")
  input=$(du -cb $(cat ${A}.fofn) | tail -1 | cut -f1)
  read -r reads bases < <(awk -F'\t' '$1=="reads mapped:"{r=$2} $1=="bases mapped (cigar):"{b=$2} END{print r,b}' "$ST")

  V[input,$id]="$(num "$input" 1e9 0) GB"
  V[dip,$id]="$(num "$tot" 1e9 2) Gb"
  V[haps,$id]="$(num "$h1" 1e9 2) / $(num "$h2" 1e9 2) Gb"
  V[n50,$id]="$(num "$n50" 1e6 1) Mb"
  V[big,$id]=$(pct "$big" "$tot")
  V[mask,$id]=$(pct "$masked" "$big")
  V[reads,$id]="$(num "$reads" 1e6 2) M"
  V[bases,$id]="$(num "$bases" 1e9 1) Gb"

  # filter cascade (log lines are "<count> <step>"); trim cutoff is chosen per sample (trim_ends_<bp>)
  cut=""
  while read -r cnt step; do
    if [[ $step =~ ^trim_ends_([0-9]+)$ ]]; then cut=${BASH_REMATCH[1]}; step=trim_ends; cnt="$cnt (${cut} bp)"; fi
    V[log:$step,$id]=$cnt
    [ ${#IDS[@]} -eq 1 ] && STEPS+=("$step")
  done < <(awk '$1 ~ /^[0-9]+$/ && NF == 2' "$LOG")
  [ -n "$cut" ] || { echo "no trim_ends_<bp> line in $LOG" >&2; exit 1; }
  callable=$((bases - 2 * cut * reads))   # trimming removes <cut> bp from each read end
  V[call,$id]="$(num "$callable" 1e9 1) Gb (${cut} bp/end)"

  # calls and rates
  iso=$(($(wc -l < "$ISO") - 1)); clu=$(($(wc -l < "$CLU") - 1))
  V[iso,$id]=$iso; V[clu,$id]=$clu; V[tot,$id]=$((iso + clu))
  V[r_iso,$id]=$(awk -v n=$iso -v d=$callable 'BEGIN{printf "%.2e", n/d}')
  V[r_all,$id]=$(awk -v n=$((iso + clu)) -v d=$callable 'BEGIN{printf "%.2e", n/d}')
  V[n_raw,$id]=$iso; V[d_raw,$id]=$callable

  # spectrum and haplotype balance, isolated calls
  while read -r k v; do V[$k,$id]=$v; done < <(awk -F'\t' '
    NR==1{for(i=1;i<=NF;i++)h[$i]=i; next}
    {r=$h["oriented_ref"]; a=$h["oriented_alt"]; c=$h["oriented_context"]; n++; s[r">"a]++
     if(r a=="CT"||r a=="TC")ti++
     if(r=="C"&&a=="T"&&substr(c,3,1)=="G")cpg++
     hap[substr($h["diploid_contig"],1,2)]++}
    END{for(k in s)printf "%s %.1f%%\n",k,100*s[k]/n
        printf "TiTv %.2f\nCpG %.1f%%\nh1h2 %d/%d\n", ti/(n-ti), 100*cpg/n, hap["h1"], hap["h2"]}' "$ISO")
done

# rate ratio vs the first sample (isolated calls; Poisson CI on the log ratio)
for id in "${IDS[@]:1}"; do
  V[rr,$id]=$(awk -v a=${V[n_raw,${IDS[0]}]} -v da=${V[d_raw,${IDS[0]}]} -v b=${V[n_raw,$id]} -v db=${V[d_raw,$id]} \
    'BEGIN{rr=(b/db)/(a/da); se=sqrt(1/a+1/b); printf "%.2f (95%% CI %.2f-%.2f)", rr, rr*exp(-1.96*se), rr*exp(1.96*se)}')
done
V[rr,${IDS[0]}]="1 (reference)"

# ── markdown ──
hdr() { printf "| %s |" "$1"; for id in "${IDS[@]}"; do printf " %s |" "$id"; done; echo
         printf "| --- |"; for id in "${IDS[@]}"; do printf " --- |"; done; echo; }
row()  { printf "| %s |" "$1"; for id in "${IDS[@]}"; do printf " %s |" "${V[$2,$id]:-}"; done; echo; }

echo "# Deer sperm HiFi DNM summary"
echo; echo "Generated $(date +%F). Samples: ${SAMPLES[*]}"
echo; echo "## Quality control"; echo
hdr Metric
row "HiFi input (BAMs in fofn)" input
row "Diploid assembly size" dip
row "hap1 / hap2 size" haps
row "Contig N50" n50
row "Bases in contigs >1 Mb" big
row "Repeat-masked (of contigs >1 Mb)" mask
row "Reads at MAPQ 60 (diploid BAM)" reads
row "Bases at MAPQ 60" bases
row "Callable bases (minus trimmed read ends)" call
echo; echo "## Results"; echo
hdr ""
row "Final calls" tot
row "Isolated calls (one per read)" iso
row "Clustered calls (several per read)" clu
row "Rate, isolated only (per bp)" r_iso
row "Rate, incl. clustered (per bp)" r_all
row "Rate ratio vs ${IDS[0]} (isolated)" rr
echo; echo "Rate = calls / callable bases; no mask or sensitivity correction."
echo; echo "## Filter cascade (candidates remaining)"; echo
hdr Step
for s in "${STEPS[@]}"; do row "$s" "log:$s"; done
echo; echo "## Mutation spectrum (isolated calls)"; echo
hdr ""
for k in "C>T" "C>A" "T>A" "T>C" "C>G" "T>G"; do row "$k" "$k"; done
row "Ti/Tv" TiTv
row "CpG C>T, share of all calls" CpG
row "hap1 / hap2 calls" h1h2
