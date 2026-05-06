#!/usr/bin/env python3

#phased IBD https://github.com/23andMe/phasedibd

import argparse
import os
import pandas as pd
import phasedibd as ibd

def main():
    # -------------------------------------------------------------------------
    # 1. Command Line Arguments
    # -------------------------------------------------------------------------
    parser = argparse.ArgumentParser(description='Run Identity By Descent (IBD) analysis.')
    parser.add_argument('--vcf', required=True, help='Path to the phased input VCF')
    parser.add_argument('--out_full', required=True, help='Path to save the full IBD results CSV')
    parser.add_argument('--out_seg', required=True, help='Path to save the TMRCA segment lengths CSV')
    parser.add_argument('--pop_label', default='t790m', help='Population label for the output (e.g., t790m)')
    args = parser.parse_args()

    # Ensure output directories exist based on the provided file paths
    os.makedirs(os.path.dirname(args.out_full) or '.', exist_ok=True)
    os.makedirs(os.path.dirname(args.out_seg) or '.', exist_ok=True)

    print(f"Loading haplotypes from {args.vcf}...")

    # -------------------------------------------------------------------------
    # 2. IBD Analysis
    # -------------------------------------------------------------------------
    haplotypes = ibd.VcfHaplotypeAlignment(args.vcf)
    tpbwt = ibd.TPBWTAnalysis()
    
    print("Computing IBD...")
    res_df = tpbwt.compute_ibd(haplotypes, haplotypes, use_phase_correction=True, L_f=5.0)

    # Calculate size of the IBD segment in cM
    res_df["size"] = res_df["end_cm"] - res_df["start_cm"]

    # -------------------------------------------------------------------------
    # 3. Save Full Results
    # -------------------------------------------------------------------------
    print(f"Saving full IBD results to {args.out_full}...")
    res_df.to_csv(args.out_full, index=False)

    # -------------------------------------------------------------------------
    # 4. Prepare and Save TMRCA Segment Lengths
    # -------------------------------------------------------------------------
    print("Filtering self-matches and preparing TMRCA segments...")
    # Remove self-matches (where individual 1 is the same as individual 2)
    res_df = res_df[res_df["id1"] != res_df["id2"]].copy()

    # Subset to just the size column and add population labels
    tmrca_df = res_df[["size"]].copy()
    tmrca_df["pop1"] = args.pop_label
    tmrca_df["pop2"] = args.pop_label   

    print(f"Saving segment lengths to {args.out_seg}...")
    tmrca_df.to_csv(args.out_seg, index=False)

    print("IBD analysis complete!")

if __name__ == "__main__":
    main()