#!/usr/bin/env Rscript

# Suppress startup messages to keep your bash logs clean
suppressPackageStartupMessages(library(rehh))
suppressPackageStartupMessages(library(data.table))

# -------------------------------------------------------------------------
# 1. Command Line Arguments
# -------------------------------------------------------------------------
# This captures arguments passed from the bash script
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("Usage: Rscript run_stats.R <input_vcf> <output_table.tsv> <output_plot.png>", call. = FALSE)
}

input_vcf <- args[1]
out_table <- args[2]
out_plot <- args[3]

# -------------------------------------------------------------------------
# 2. Parse VCF
# -------------------------------------------------------------------------
cat("Loading VCF and converting to haplohh object...\n")
hh <- data2haplohh(hap_file = input_vcf,
                   polarize_vcf = FALSE,
                   vcf_reader = "data.table")

# -------------------------------------------------------------------------
# 3. Run iHS
# -------------------------------------------------------------------------
cat("Running scan_hh and computing iHS...\n")
scan <- scan_hh(hh)
wgscan.ihs <- ihh2ihs(scan)

# Extract df with rsid, chromosome, pos, ihs score, and pval
# Note: rehh automatically computes the p-value as a -log10(p-value) in the LOGPVALUE column
out_df <- wgscan.ihs$ihs

# -------------------------------------------------------------------------
# 4. Write Output Data Table
# -------------------------------------------------------------------------
cat("Saving data frame...\n")
# Using data.table's fwrite because it is incredibly fast and standardizes the output
fwrite(out_df, file = out_table, sep = "\t", row.names = FALSE)

# -------------------------------------------------------------------------
# 5. Generate and Save Plot
# -------------------------------------------------------------------------
cat("Generating and saving plot...\n")

# Open a PNG device (sets the dimensions and high resolution for publication)
png(filename = out_plot, width = 10, height = 5, units = "in", res = 300)

# Plot Position (x) vs -log10 p-value (y)
plot(out_df$POSITION, out_df$LOGPVALUE,
     pch = 16, cex = 0.5, col = rgb(0.2, 0.4, 0.6, 0.7), # Translucent blue points like Python's alpha=0.7
     xlab = "Position (bp)", 
     ylab = "-log10(p-value)",
     main = "iHS Significance Across Chromosome 7",
     bty = "l") # Cleans up the box around the plot

# Add the same reference lines from your Python script
abline(v = 54019017, col = "green", lwd = 1)
abline(v = 56211628, col = "green", lwd = 1)
abline(v = 51573911, col = "red", lty = 2, lwd = 1) # lty=2 makes it dashed
abline(v = 75177068, col = "red", lty = 2, lwd = 1)

# Turn off the plotting device to save the file
invisible(dev.off())

cat("R analysis complete! Outputs saved successfully.\n")