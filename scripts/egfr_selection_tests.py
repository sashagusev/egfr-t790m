#!/usr/bin/env python3

import argparse
import allel
import numpy as np
import matplotlib.pyplot as plt
import os

def main():
    # -------------------------------------------------------------------------
    # 1. Command Line Arguments
    # -------------------------------------------------------------------------
    parser = argparse.ArgumentParser(description='Run selection tests on EGFR region.')
    parser.add_argument('--carriers', required=True, help='Path to carriers VCF')
    parser.add_argument('--non_carriers', required=True, help='Path to non-carriers VCF')
    parser.add_argument('--outdir', default='outputs', help='Directory to save plots')
    args = parser.parse_args()

    # Ensure output directory exists
    os.makedirs(args.outdir, exist_ok=True)

    print("Loading VCFs and extracting genotypes...")

    # -------------------------------------------------------------------------
    # 2. Load Carriers and Extract Positions
    # -------------------------------------------------------------------------
    # Read the VCF file. Extract genotypes AND variant positions.
    egfr_callset = allel.read_vcf(args.carriers, fields=['calldata/GT', 'variants/POS'])
    
    # Extract variant positions into a 1D numpy array
    variant_pos = egfr_callset['variants/POS']

    # Convert the 3D genotype array -> (variants, haplotypes)
    egfr_gt = egfr_callset['calldata/GT']
    hap_array = allel.HaplotypeArray(egfr_gt.reshape(egfr_gt.shape[0], -1))

    # -------------------------------------------------------------------------
    # 3. Load Non-Carriers
    # -------------------------------------------------------------------------
    non_egfr_callset = allel.read_vcf(args.non_carriers, fields=['calldata/GT'])
    
    # FIXED: Reference the non_egfr_callset instead of egfr_callset
    non_egfr_gt = non_egfr_callset['calldata/GT']
    lal_array = allel.HaplotypeArray(non_egfr_gt.reshape(non_egfr_gt.shape[0], -1))

    # -------------------------------------------------------------------------
    # 4. XP-EHH Analysis
    # -------------------------------------------------------------------------
    print("Running XP-EHH...")
    ehh = allel.xpehh(hap_array, lal_array, variant_pos)
    sehh = allel.standardize(ehh)

    # Plot XP-EHH
    plt.figure(figsize=(10, 5))
    plt.scatter(variant_pos, sehh, s=10, alpha=0.7)
    plt.xlabel('bp')
    plt.ylabel('XP-EHH Score')
    plt.title('XP-EHH score across chromosome 7')

    plt.axvline(x=54019017, color='green', linestyle='-', linewidth=1) 
    plt.axvline(x=56211628, color='green', linestyle='-', linewidth=1) 
    plt.axvline(x=51573911, color='red', linestyle='--', linewidth=1) 
    plt.axvline(x=75177068, color='red', linestyle='--', linewidth=1) 

    # Save instead of show
    plt.savefig(os.path.join(args.outdir, 'xpehh_plot.png'), dpi=300, bbox_inches='tight')
    plt.close()

    # -------------------------------------------------------------------------
    # 5. Allele Count Standardization (Optional)
    # -------------------------------------------------------------------------
    print("Calculating Allele Counts natively...")
    # Get allele counts directly using scikit-allel (no need for bcftools/pandas hack)
    ac = allel.GenotypeArray(egfr_gt).count_alleles()
    # Extract the count of the alternate allele (index 1)
    egfr_ac = ac[:, 1]

    # Standardize the XP-EHH scores by allele count
    # (Note: In your draft this referenced 'ihs_out', but it seems you meant to standardize the XP-EHH/iHS results you generated)
    sehh_std = allel.standardize_by_allele_count(sehh, egfr_ac, bins=None, n_bins=None, diagnostics=False)

    plt.figure(figsize=(10, 5))
    plt.scatter(variant_pos, sehh_std[0], s=10, alpha=0.7)
    plt.xlabel("Variant Position")
    plt.ylabel("Standardized Score")
    plt.title("Standardized Scores Across Genomic Positions")
    
    plt.axvline(x=54019017, color='green', linestyle='-', linewidth=1)
    plt.axvline(x=56211628, color='green', linestyle='-', linewidth=1)
    plt.axvline(x=51573911, color='red', linestyle='--', linewidth=1)
    plt.axvline(x=75177068, color='red', linestyle='--', linewidth=1)
    
    plt.savefig(os.path.join(args.outdir, 'standardized_scores_plot.png'), dpi=300, bbox_inches='tight')
    plt.close()

    # -------------------------------------------------------------------------
    # 6. H12 (Garud's Test)
    # -------------------------------------------------------------------------
    print("Running H12...")
    wsize = 200
    step_size = 15

    h12 = allel.moving_garud_h(hap_array, wsize, start=0, stop=None, step=step_size)

    # Sample variant positions to match the length of h12 windows
    step = len(variant_pos) // len(h12[0])
    sampled_pos = variant_pos[::step][:len(h12[0])]

    plt.figure(figsize=(10, 5))
    plt.scatter(sampled_pos, h12[1], s=10, alpha=0.7)
    plt.plot(sampled_pos, h12[1], color='orange', linestyle='-', linewidth=1, label='Connected line')

    plt.axvline(x=55019017, color='green', linestyle='-', linewidth=1)
    plt.axvline(x=55211628, color='green', linestyle='-', linewidth=1)
    plt.axvline(x=51573911, color='red', linestyle='--', linewidth=1)
    plt.axvline(x=75177068, color='red', linestyle='--', linewidth=1)

    plt.xlabel("bp")
    plt.ylabel("h12 Score")
    plt.title("h12 Scores Across Chromosome 7")

    plt.savefig(os.path.join(args.outdir, 'h12_plot.png'), dpi=300, bbox_inches='tight')
    plt.close()

    print(f"Analysis complete! Plots saved to {args.outdir}/")

if __name__ == "__main__":
    main()