#!/bin/zsh
# Step 1: from the 1000 Genomes high-coverage phased VCFs (GRCh38, 3202 samples) keep the config's
# populations (the 2504 unrelated samples of the phase-3 panel), biallelic SNPs with MAF >= min_maf
# in the kept samples.  One VCF per chromosome in work/vcf/.  Resumable.
#     ./01_extract.sh [jobs]
set -eu
export PATH=/opt/miniconda3/envs/genetics_env/bin:$PATH
HERE=${0:A:h}; REPO=${HERE:h}; cd $REPO
JOBS=${1:-4}
cfg() { python -c "import json,sys; c=json.load(open('real_data/config.json')); print(eval(sys.argv[1]))" $1; }
W=real_data/work; mkdir -p $W/vcf
POPS=$(cfg "'|'.join(c['populations'])")
awk -v pops="$POPS" 'BEGIN{n=split(pops,a,"|"); for(i=1;i<=n;i++) keep[a[i]]=1} NR>1 && keep[$2] {print $1}' \
    $(cfg "c['panel']") > $W/samples.txt
awk -v pops="$POPS" 'BEGIN{n=split(pops,a,"|"); for(i=1;i<=n;i++) keep[a[i]]=1} NR>1 && keep[$2] {print $1, $2}' \
    $(cfg "c['panel']") > $W/sample_pop.txt
MAF=$(cfg "c['min_maf']")
one() {
  local c=$1 out=$W/vcf/chr$1.vcf.gz
  [[ -s $out.tbi ]] && return 0
  local raw=$(cfg "c['raw_vcf'].format(chrom=$c)")
  bcftools view -S $W/samples.txt -Ou $raw | bcftools view -m2 -M2 -v snps -q $MAF:minor -Ou \
    | bcftools annotate -x INFO,ID -Oz -o $out.tmp && mv $out.tmp $out && tabix -f -p vcf $out
  echo "chr$c $(date '+%T')"
}
if [[ ${1:-} == --one ]]; then one $2; exit; fi
print -l {1..22} | xargs -P $JOBS -n1 $HERE/${0:t} --one
echo "extract done"
