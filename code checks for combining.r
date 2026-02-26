# code checks for combining using the combining script
# we need to check our final output file for:
# 1. Correct number of rows/features
# 2. Did anything get accidentally duplicated or lost



# find feature labels and how many in each label
library(rtracklayer)

g1 <- import.gff3("output_after_RO-dhd-1.gff3")

table(g1$type)

# test the coverage length of features#

library(rtracklayer)
library(GenomicRanges)

input_files <- list.files(pattern="\\.gff3$", full.names=TRUE)
output_file <- "combined_gffs_23_02_26.gff3"

# import all originals and combined
orig_list <- lapply(input_files, import)
orig <- do.call(c, orig_list)
merged <- import(output_file)

# filter for the feature to test
orig_gene <- orig[orig$type == "putative_sRNA"]
merged_gene <- merged[merged$type == "putative_sRNA"]

# check coverage difference via bases
orig_union_bp <- sum(width(reduce(orig_gene)))
merged_union_bp <- sum(width(reduce(merged_gene)))

orig_union_bp
merged_union_bp
merged_union_bp - orig_union_bp

#> orig_union_bp
#[1] 448728
#> merged_union_bp
#[1] 369473
#> merged_union_bp - orig_union_bp
#[1] -79255
 # expected output as we filtered ncRNAs by nucleotides of over 1000 or longer
