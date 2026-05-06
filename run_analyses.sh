#!/usr/bin/env bash

# Stop execution immediately if any command fails
set -e

# ==============================================================================
# USER-DEFINED VARIABLES
# (Update these paths to match your local environment before running)
# ==============================================================================
PICARD="/path/to/picard.jar" # Path to your local Picard JAR file
EAGLE_GENETIC_MAP="reference_genomes/genetic_map_hg19_withX.txt.gz"
EAGLE_REF_PANEL="/1000genomes/ALL.chr7.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz"

# Create outputs directory if it doesn't exist
mkdir -p outputs

# ==============================================================================
# Software needed
# PICARD: https://broadinstitute.github.io/picard/
# EAGLE: https://alkesgroup.broadinstitute.org/Eagle/
# PhasedIBD: https://github.com/23andMe/phasedibd
# bcftools: https://samtools.github.io/bcftools/bcftools.html
# ==============================================================================

# ==============================================================================
# Resources needed
# lift over fasta and reference chain (hg19): https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/
# Phasing panel: phase3 (hg19) 1000 Genomes: https://www.internationalgenome.org/category/phase-3/
# ==============================================================================

# ==============================================================================
# Public Data needed
# EGFR INHERIT dataset (from dbGaP)
# 1000 Genomes (G1K): https://www.internationalgenome.org/data/
# Simons Genome Diversity Project (SGDP) : https://reichdata.hms.harvard.edu/pub/datasets/sgdp/
# Human Genome Diverstiy Project (HGDP) : https://rosenberglab.stanford.edu/hgdpsnpDownload.html
# Personal Genome Project (PGP) : https://pgp.med.harvard.edu/data
#
# See data/reproducibility_metadata.csv for publicly available individuals used in analyses
# ==============================================================================

echo "Starting Liftover..."
# Liftover HG38 genomic data to be compatible with 23andMe assembly.
java -jar $PICARD LiftoverVcf \
    I=chr7_INHERIT_all_020526.vcf.gz  \
    O=chr7_INHERIT_all_020526_hg19.vcf.gz \
    CHAIN=reference_genomes/hg38ToHg19.over.chain.gz \
    R=reference_genomes/hg19.fa

# Download, assemble, and phase other public datasets at chromosome 7 (G1K, SGDP, HGDP, PGP)
# into chr7_public_hg19.vcf.gz

echo "Indexing and merging VCFs..."
bcftools index -t chr7_INHERIT_all_020526_hg19.vcf.gz
bcftools index -t chr7_public_hg19.vcf.gz

bcftools merge chr7_INHERIT_all_020526_hg19.vcf.gz chr7_public_hg19.vcf.gz \
    -O z \
    -o chr7_combined_hg19.vcf.gz

echo "Phasing with Eagle..."
# Phased IBD requires phased VCF - phase with Eagle using 1000 genomes phase3 panel.
# (Note: Eagle automatically appends .vcf.gz to the outPrefix)
eagle \
  --vcfTarget chr7_combined_hg19.vcf.gz \
  --vcfRef $EAGLE_REF_PANEL \
  --geneticMapFile $EAGLE_GENETIC_MAP \
  --chrom 7 \
  --numThreads 4 \
  --outPrefix chr7_combined_hg19_phased

# These outputs can be used for selection tests
# split into carriers and non-carriers

echo "Splitting VCF into carriers and non-carriers..."
# Use awk to parse the CSV (using a comma as the delimiter: -F',')
# Once the INHERIT dataset is accessed via dbGaP, append rows to reproducibility_metadata.csv
awk -F',' '$5 == "T790M" {print $1}' data/reproducibility_metadata.csv > data/T790M_samples.txt

# Do the same for the "WT" samples
awk -F',' '$5 == "WT" {print $1}' data/reproducibility_metadata.csv > data/WT_samples.txt

# Extract t790M carriers and non carriers
bcftools view -S data/T790M_samples.txt chr7_combined_hg19_phased.vcf.gz \
    -O z \
    -o chr7_carriers_hg19.vcf.gz

bcftools view -S data/WT_samples.txt chr7_combined_hg19_phased.vcf.gz \
    -O z \
    -o chr7_noncarriers_hg19.vcf.gz

echo "Running Python selection tests..."
# Run selection tests and save outputs to the 'outputs' directory
python scripts/egfr_selection_tests.py \
    --carriers chr7_carriers_hg19.vcf.gz \
    --non_carriers chr7_noncarriers_hg19.vcf.gz \
    --outdir outputs

echo "Running R iHS analysis..."
# Run rehh R calculation for ihs
Rscript scripts/rehh_ihs.R \
    chr7_carriers_hg19.vcf.gz \
    outputs/carriers_ihs_results.tsv \
    outputs/carriers_ihs_plot.png

echo "Subsetting phased VCF to array SNPs..."
# For IBD tests, we can subset to 23andMe chr positions to keep consistent with array 
bcftools view -T data/ttam_chr_7_snps.txt chr7_combined_hg19_phased.vcf.gz \
    -O z \
    -o chr7_combined_hg19_phased_ttam.vcf.gz

echo "Running IBD analysis..."
# Run phased IBD
python scripts/run_ibd.py \
    --vcf chr7_combined_hg19_phased_ttam.vcf.gz \
    --out_full outputs/ibd_results.csv \
    --out_seg outputs/t790m_seg_lengths.csv \
    --pop_label t790m

# ibd_results.csv can be used for geographic plotting or haplotype frequencies.
# coordinate / location data is contained in data/
# t790m_seg_lengths is used for TMRCA estimates

echo "Running TMRCA estimates..."
Rscript scripts/tmrca_est.r \
    "outputs/t790m_seg_lengths.csv" \
    "t790m" \
    "t790m" \
    "outputs/t790m_tmrca_out"

echo "Pipeline complete!"