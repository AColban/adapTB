

# DEEPTOOLS COVERAGE CODE OLD

bamCoverage -b test_region_sorted.bam -o testnoflag_fw.bw -of bigwig --filterRNAstrand forward --binSize 1 --minMappingQuality 60 --samFlagInclude 130

bamCoverage -b test_region_sorted.bam -o testnoflag_rv.bw -of bigwig --filterRNAstrand reverse --binSize 1 --minMappingQuality 60 --samFlagInclude 130




# after editing for the flags (v2)
#RO 

bamCoverage -b Ro-dhd-1_sorted.bam -o Ro-dhd-1_fw_new.bw -of bigwig --filterRNAstrand forward --binSize 1 --minMappingQuality 60 --extendReads --verbose

bamCoverage -b Ro-dhd-1_sorted.bam -o Ro-dhd-1_rv_new.bw -of bigwig --filterRNAstrand reverse --binSize 1 --minMappingQuality 60 --extendReads --verbose







#..............................................



#RO WT
bamCoverage -b Ro-WT-1_sorted.bam -o Ro-WT-1_fw.bw -of bigwig --filterRNAstrand forward --binSize 1 --minMappingQuality 60 --samFlagInclude 130 --verbose
bamCoverage -b Ro-WT-1_sorted.bam -o Ro-WT-1_rv.bw -of bigwig --filterRNAstrand reverse --binSize 1 --minMappingQuality 60 --samFlagInclude 130 --verbose

#ST dhd
bamCoverage -b St-dhd-1_sorted.bam -o St-dhd-1_fw.bw -of bigwig --filterRNAstrand forward --binSize 1 --minMappingQuality 60 --samFlagInclude 130 --verbose
bamCoverage -b St-dhd-1_sorted.bam -o St-dhd-1_rv.bw -of bigwig --filterRNAstrand reverse --binSize 1 --minMappingQuality 60 --samFlagInclude 130 --verbose

#ST WT
bamCoverage -b St-WT-1_sorted.bam -o St-WT-1_fw.bw -of bigwig --filterRNAstrand forward --binSize 1 --minMappingQuality 60 --samFlagInclude 130 --verbose
bamCoverage -b St-WT-1_sorted.bam -o St-WT-1_rv.bw -of bigwig --filterRNAstrand reverse --binSize 1 --minMappingQuality 60 --samFlagInclude 130 --verbose
