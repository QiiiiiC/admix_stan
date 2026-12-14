#!/bin/zsh
# Step 2: IBD segments with hap-IBD, per chromosome, on all extracted samples at once.
#   thin the markers (every thin_stride-th SNP), call, then merge segments split by a short gap
#   (merge-ibd-segments).  Both .ibd (between individuals) and .hbd (within an individual) are kept:
#   the model's within-population exposure n(n-1)/2 counts both.  Masking is done after calling (step 3).
#     ./02_ibd.sh [jobs] [chromosomes, default 1..22]
set -eu
export PATH=/opt/miniconda3/envs/genetics_env/bin:$PATH
HERE=${0:A:h}; REPO=${HERE:h}; cd $REPO
JOBS=${1:-3}; CHROMS=(${=2:-{1..22}})   # worker mode: --one <chromosome>
cfg() { python -c "import json,sys; c=json.load(open('real_data/config.json')); print(eval(sys.argv[1]))" $1; }
W=real_data/work; mkdir -p $W/ibd
HAPIBD=/opt/miniconda3/envs/genetics_env/share/hap-ibd-1.0.rev20May22.818-0/hap-ibd.jar
MERGE=$(cfg "c['merge_jar']")
STRIDE=$(cfg "c['hapibd']['thin_stride']")
ARGS=$(cfg "'min-seed={min_seed} min-extend={min_extend} min-output={min_output} min-markers={min_markers}'.format(**c['hapibd'])")
GAP=$(cfg "c['hapibd']['merge_gap_cm']"); DISCORD=$(cfg "c['hapibd']['merge_discord']")
one() {
  local c=$1 out=$W/ibd/chr$1
  [[ -s $out.merged.hbd.gz ]] && return 0
  local map=$(cfg "c['genetic_map'].format(chrom=$c)")
  bcftools view $W/vcf/chr$c.vcf.gz | awk -v s=$STRIDE '/^#/ || (n++ % s == 0)' | bgzip > $out.thin.vcf.gz
  java -Xmx8g -jar $HAPIBD gt=$out.thin.vcf.gz map=$map out=$out ${=ARGS} nthreads=4 > $out.hapibd.out
  for kind in ibd hbd; do
    gzip -dc $out.$kind.gz | java -Xmx8g -jar $MERGE $out.thin.vcf.gz $map $GAP $DISCORD | gzip > $out.merged.$kind.tmp
    mv $out.merged.$kind.tmp $out.merged.$kind.gz
  done
  echo "chr$c $(date '+%T') $(gzip -dc $out.merged.ibd.gz | wc -l) segments"
}
if [[ ${1:-} == --one ]]; then one $2; exit; fi
print -l $CHROMS | xargs -P $JOBS -n1 $HERE/${0:t} --one
echo "ibd done"
