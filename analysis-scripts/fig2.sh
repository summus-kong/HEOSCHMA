#!/bin/bash
#SBATCH -D ./
#SBATCH -J profile
#SBATCH -p ojcompute
#SBATCH -n 20
#SBATCH -o %x-%j-%u.out
#SBATCH -N 1
#SBATCH --mem=50G

# Profile C1 peaks: matrix around 3 kb promoters and plotted profile.
# Inputs: c1_gene_promotor3kb.bed and bigwig files in the working directory.

source ~/.bashrc
conda activate cuttag

out=profile_C1
mkdir -p "$out"

computeMatrix scale-regions \
        -b 0 -a 0 --regionBodyLength 3000 \
        -R c1_gene_promotor3kb.bed -p 20 --averageTypeBins mean \
        -S *bw -bs 10 \
        --skipZeros -o "$out/c1.gz" --outFileSortedRegions "$out/c1.bed"

plotProfile -m "$out/c1.gz" -out "$out/c1_p.pdf" --perGroup
