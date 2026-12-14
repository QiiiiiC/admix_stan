#!/bin/bash
# module load beagle/5.4-s2iv # we currently use beagle5.5 downloaded
module load apps/plink2/2.00a68LM
module load bcftools/1.19-openblas-5yp2
set -euo pipefail

# Input populations
POPS=(AFR AMR EAS EUR SAS)

# Threads
THREADS=8

# ================================
# Step 1: Get SNP intersection
# ================================
echo "Step 1: Finding intersecting SNPs..."

echo "Making chrpos format data"
for p in "${POPS[@]}"; do
    awk 'BEGIN{OFS="\t"} { $2=$1":"$4; print }' ${p}.bim > ${p}.chrpos.bim
    ln -s ${p}.bed ${p}.chrpos.bed
    cp ${p}.fam ${p}.chrpos.fam
    cp ${p}.fam ${p}.intersect.fam
done

echo "Extracting SNPs in chrpos format"
for p in "${POPS[@]}"; do
    cut -f2 ${p}.chrpos.bim | sort > ${p}.snps
done

echo "Making intersection"
cp AFR.snps intersect.snps
for p in AMR EAS EUR SAS; do
    comm -12 intersect.snps ${p}.snps > tmp.snps
    mv tmp.snps intersect.snps
done

echo "Number of common SNPs:"
wc -l intersect.snps


echo "Creating rsID mapping..."
#for p in "${POPS[@]}"; do
#    awk 'BEGIN{OFS="\t"} {print $2, $1":"$4}' ${p}.bim > ${p}.rsid_to_chrpos.txt
#done
for p in "${POPS[@]}"; do
    awk 'BEGIN{OFS="\t"} {print $1":"$4, $2}' ${p}.bim > ${p}.chrpos_to_rsid.txt
done
cat *.chrpos_to_rsid.txt | sort | uniq > chrpos_to_rsid_master.txt

echo "Tidying up..."
for p in "${POPS[@]}"; do
    rm ${p}.snps
done
rm *.rsid_to_chrpos.txt

# ================================
# Step 2: Filter each dataset to intersection SNPs
# ================================
echo "Step 2: Subsetting datasets..."

for p in "${POPS[@]}"; do
    plink2 --bfile ${p}.chrpos \
	  --extract intersect.snps \
	  --make-bed \
	  --out ${p}.intersect \
	  --threads ${THREADS}
done

# ================================
# Step 3: Merge datasets
# ================================
echo "Step 3: Merging datasets..."

# Create merge list
rm -f merge_list.txt
echo "AMR.intersect.bed AMR.intersect.bim AMR.intersect.fam" > merge_list.txt
echo "EAS.intersect.bed EAS.intersect.bim EAS.intersect.fam" >> merge_list.txt
echo "EUR.intersect.bed EUR.intersect.bim EUR.intersect.fam" >> merge_list.txt
echo "SAS.intersect.bed SAS.intersect.bim SAS.intersect.fam" >> merge_list.txt

# Merge into AFR as base
module load apps/plink1.9 ## As of 2025 plink2 still can't do this

plink --bfile AFR.intersect \
       --merge-list merge_list.txt \
       --make-bed \
       --out merged_all \
       --threads ${THREADS}


## Restore IDs
plink2 --bfile merged_all \
    --update-name chrpos_to_rsid_master.txt 2 1 \
    --make-bed \
    --out merged_all.with_rsid

## Tidy up:
rm *.chrpos.* *.intersect.*

# ================================
# Step 4: create population labels file
# ================================
echo "Step 4: Creating population labels..."

# Create mapping file: FID IID POP
> population_labels.txt

for p in "${POPS[@]}"; do
    awk -v POP=$p '{print $1, $2, POP}' ${p}.intersect.fam >> population_labels.txt
done

# ================================
# Step 5: Phase with Beagle
# ================================
echo "Step 5: Phasing with Beagle..."

rm -f phasing_cmds.txt
for c in `seq 1 22`; do
    echo "module load apps/plink2/2.00a68LM && \
    	 module load languages/java-sdk/22.0.2 && \
    plink2 --bfile merged_all.with_rsid \
	   --recode vcf \
	   --chr ${c} \
	   --out merged_all.chr${c} \
	   --threads ${THREADS}  && \ 
     java -Xmx20g -jar beagle.27Feb25.75f.jar \
	 gt=merged_all.chr${c}.vcf \
	 out=merged_all.phased.chr${c} \
	 map=genmap/plink.chr${c}.GRCh37.map \
	 nthreads=${THREADS} && rm merged_all.chr${c}.vcf" >> phasing_cmds.txt
done

#bcftools index merged_all.phased.chr${c}.vcf.gz
rm -f pruning_cmds.txt
for c in `seq 1 22`; do
    echo "module load bcftools/1.19-openblas-5yp2 && bcftools +prune -m 0.25 -w 1000 merged_all.phased.chr${c}.vcf.gz --output merged_all.chr${c}_pruned.vcf.gz" >> pruning_cmds.txt
done

# ================================
# Step 6: Re-merge (concatonate) chromosomes
# ================================


rm -f phased_chr_vcf_list.txt
for c in `seq 1 22`; do
    echo "merged_all.chr${c}_pruned.vcf.gz" >> phased_chr_vcf_list.txt

done
bcftools concat --file-list phased_chr_vcf_list.txt --output merged_phased_pruned.vcf.gz

# ================================
# Step 7: Filter rare SNPs (MAF < 1%)
# ================================
echo "Step 7: Filtering rare SNPs..."

# Using bcftools (recommended)
bcftools +fill-tags merged_phased.vcf.gz \
	 -- -t MAF | \
    bcftools view -i 'MAF>=0.01' \
	     -Oz -o merged_all.phased.filtered.vcf.gz

bcftools index merged_all.phased.filtered.vcf.gz

# ================================
# Step 8: Done
# ================================
echo "Pipeline complete!"

echo "Outputs:"
echo "- merged_all.phased.filtered.vcf.gz"
echo "- population_labels.txt"
