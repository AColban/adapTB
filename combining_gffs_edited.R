library(GenomicRanges)
library(rtracklayer)
library(baerhunter)
library(stringr)

# adapted from script comb_gff.R

#combining (filtered) gff3 files with predicted sRNA/UTR annotations to get one master list

# 1. Subset elements by ncRNAs (sRNA and UTR) 
# 2. make genomic ranges object for each treatment. filter for length
# 3. combine all ncRNAs together in one grange object
# 4. reduce to simplified set of ncRNA coordinates
# 5. map back to get names of ncRNAs? if combine sRNAs and UTRs, to identify which? 

# import each .gff and subset by ncRNAs
ref <- import.gff3(here("ref/NC_002945.4.gff3"))
g1 <- import.gff3(here("output_after_RO-dhd-1.gff3"))
g2 <- import.gff3(here("output_after_RO-dhd-2.gff3") )
g3 <- import.gff3(here("output_after_RO-dhd-3.gff3"))
g4 <- import.gff3(here("output_after_RO-WT-1.gff3"))
g5 <- import.gff3(here("output_after_RO-WT-2.gff3"))
g6 <- import.gff3(here("output_after_RO-WT-3.gff3"))
g7 <- import.gff3(here("output_after_St-dhd-1.gff3"))
g8 <- import.gff3(here("output_after_St-dhd-2.gff3"))
g9 <- import.gff3(here("output_after_St-dhd-3.gff3"))
g10 <- import.gff3(here("output_after_St-WT-1.gff3"))
g11 <- import.gff3(here("output_after_St-WT-2.gff3"))
g12 <- import.gff3(here("output_after_St-WT-3.gff3"))


# add all sRNAs and utrs to common list (do these separately)

srnas_gr1<-g1[elementMetadata(g1)[,"type"] %in% "putative_sRNA"]

# filter for sRNAs/UTRs > 1000 nt
srnas_gr1<-srnas_gr1[which(width(srnas_gr1)<=1000),]

#663
utrs_gr1<-g1[elementMetadata(g1)[,"type"] %in% "putative_UTR"]
utrs_gr1<-utrs_gr1[which(width(utrs_gr1)<=1000),]

#1958
srnas_gr2<-g2[elementMetadata(g2)[,"type"] %in% "putative_sRNA"]
srnas_gr2<-srnas_gr2[which(width(srnas_gr2)<=1000),]

utrs_gr2<-g2[elementMetadata(g2)[,"type"] %in% "putative_UTR"]
utrs_gr2<-utrs_gr2[which(width(utrs_gr2)<=1000),]

#3
srnas_gr3<-g3[elementMetadata(g3)[,"type"] %in% "putative_sRNA"]
srnas_gr3<-srnas_gr3[which(width(srnas_gr3)<=1000),]
utrs_gr3<-g3[elementMetadata(g3)[,"type"] %in% "putative_UTR"]
utrs_gr3<-utrs_gr3[which(width(utrs_gr3)<=1000),]

#4
srnas_gr4<-g4[elementMetadata(g4)[,"type"] %in% "putative_sRNA"]
srnas_gr4<-srnas_gr4[which(width(srnas_gr4)<=1000),]
utrs_gr4<-g4[elementMetadata(g4)[,"type"] %in% "putative_UTR"]
utrs_gr4<-utrs_gr4[which(width(utrs_gr4)<=1000),]

#5
srnas_gr5<-g5[elementMetadata(g5)[,"type"] %in% "putative_sRNA"]
srnas_gr5<-srnas_gr5[which(width(srnas_gr5)<=1000),]
utrs_gr5<-g5[elementMetadata(g5)[,"type"] %in% "putative_UTR"]
utrs_gr5<-utrs_gr5[which(width(utrs_gr5)<=1000),]

#6
srnas_gr6<-g6[elementMetadata(g6)[,"type"] %in% "putative_sRNA"]
srnas_gr6<-srnas_gr6[which(width(srnas_gr6)<=1000),]
utrs_gr6<-g6[elementMetadata(g6)[,"type"] %in% "putative_UTR"]
utrs_gr6<-utrs_gr6[which(width(utrs_gr6)<=1000),]

#7
srnas_gr7<-g7[elementMetadata(g7)[,"type"] %in% "putative_sRNA"]
srnas_gr7<-srnas_gr7[which(width(srnas_gr7)<=1000),]
utrs_gr7<-g7[elementMetadata(g7)[,"type"] %in% "putative_UTR"]
utrs_gr7<-utrs_gr7[which(width(utrs_gr7)<=1000),]

#8
srnas_gr8<-g8[elementMetadata(g8)[,"type"] %in% "putative_sRNA"]
srnas_gr8<-srnas_gr8[which(width(srnas_gr8)<=1000),]
utrs_gr8<-g8[elementMetadata(g8)[,"type"] %in% "putative_UTR"]
utrs_gr8<-utrs_gr8[which(width(utrs_gr8)<=1000),]

#9
srnas_gr9<-g9[elementMetadata(g9)[,"type"] %in% "putative_sRNA"]
srnas_gr9<-srnas_gr9[which(width(srnas_gr9)<=1000),]
utrs_gr9<-g9[elementMetadata(g9)[,"type"] %in% "putative_UTR"]
utrs_gr9<-utrs_gr9[which(width(utrs_gr9)<=1000),]

#10
srnas_gr10<-g10[elementMetadata(g10)[,"type"] %in% "putative_sRNA"]
srnas_gr10<-srnas_gr10[which(width(srnas_gr10)<=1000),]
utrs_gr10<-g10[elementMetadata(g10)[,"type"] %in% "putative_UTR"]
utrs_gr10<-utrs_gr10[which(width(utrs_gr10)<=1000),]

#11
srnas_gr11<-g11[elementMetadata(g11)[,"type"] %in% "putative_sRNA"]
srnas_gr11<-srnas_gr11[which(width(srnas_gr11)<=1000),]
utrs_gr11<-g11[elementMetadata(g11)[,"type"] %in% "putative_UTR"]
utrs_gr11<-utrs_gr11[which(width(utrs_gr11)<=1000),]

#12
srnas_gr12<-g12[elementMetadata(g12)[,"type"] %in% "putative_sRNA"]
srnas_gr12<-srnas_gr12[which(width(srnas_gr12)<=1000),]
utrs_gr12<-g12[elementMetadata(g12)[,"type"] %in% "putative_UTR"]
utrs_gr12<-utrs_gr12[which(width(utrs_gr12)<=1000),]

#totals
total_srnas_gr<-c(srnas_gr1, srnas_gr2, srnas_gr3, srnas_gr4, srnas_gr5, srnas_gr6, srnas_gr7, srnas_gr8, srnas_gr9, srnas_gr10, srnas_gr11, srnas_gr12)
length(total_srnas_gr)


#2305
# reduce to align ranges and merge overlapping ranges, those with specified gap between 
red_srnas_gr<-reduce(total_srnas_gr, min.gapwidth=5L)
length(red_srnas_gr)

#891
# do the same with utrs
total_utrs_gr<-c(utrs_gr1, utrs_gr2, utrs_gr3, utrs_gr4, utrs_gr5, utrs_gr6, utrs_gr7, utrs_gr8, utrs_gr9, utrs_gr10, utrs_gr11, utrs_gr12)
length(total_utrs_gr) #8601
red_utrs_gr<-reduce(total_utrs_gr, min.gapwidth=5L)
length(red_utrs_gr)  #2434

# merge overlapping srnas and utrs to find srnas that overlap utr ranges
##mergeByOverlaps(query, subject, ...)"
ov <- mergeByOverlaps(red_srnas_gr, red_utrs_gr)

# for each element in overlap, keep longer one
delete_utr <- GRanges()
delete_srna <- GRanges()
for (i in 1:nrow(ov)){
  if (width(ov$red_srnas_gr)[i] > width(ov$red_utrs_gr)[i]){
    delete_utr <- c(delete_utr, ov$red_utrs_gr[i])
  }else{
    delete_srna <- c(delete_srna, ov$red_srnas_gr[i])
  }#if
}#for

# remove ranges in red_srnas_gr that are in ov and smaller than utr
red_srnas_gr <- red_srnas_gr[!red_srnas_gr %in% delete_srna]
length(red_srnas_gr)
#813
#remove ranges in red_utrs_gr that overlap srnas and are smaller
red_utrs_gr <- red_utrs_gr[!red_utrs_gr %in% delete_utr]
length(red_utrs_gr)
#2429

#save object
#saveRDS(red_srnas_gr, here("R_Data/reduced_srna_granges.RData"))
#saveRDS(red_utrs_gr, here("R_Data/reduced_utr_granges.RData"))

# read objects
#red_srnas_gr <-readRDS(here("R_Data/reduced_srna_granges.RData"))
#red_utrs_gr <- readRDS(here("R_Data/reduced_utr_granges.RData"))


# read in annotated sRNAs (type=ncRNA_gene) from gff
gff <- import(here("ref/NC_002945.4.gff3"))
gff_df <- read.delim(here("ref/NC_002945.4.gff3"), header=F, comment.char = "#")
#unique(gff_df$type)
#nrow(gff_df[gff_df$type=="biological_region",])
# 138 biological region
#26 pseudogene
# 30 are 'ncRNA_gene'
nc_gr <- gff[(elementMetadata(gff)[, "type"]=="ncRNA_gene")]
#30

# filter out overlapping ranges with known annotated ncRNAs (utrs and srnas)
remove_srnas <- subsetByOverlaps(red_srnas_gr, nc_gr, ignore.strand=FALSE)
#9 ranges overlap annotated ncRNAs
remove_utrs  <- subsetByOverlaps(red_utrs_gr, nc_gr, ignore.strand=FALSE)
length(remove_utrs)
#13  (good since there are 30 ncRNA, covers 22 of them)

red_srnas_gr <- red_srnas_gr[!red_srnas_gr %in% remove_srnas]
red_utrs_gr  <- red_utrs_gr[!red_utrs_gr %in% remove_utrs]

#save object
#saveRDS(red_srnas_gr, here("R_Data/reduced_srna_granges.RData"))
#saveRDS(red_utrs_gr, here("R_Data/reduced_utr_granges.RData"))




#Now add these back to annotation file with all other features.


# subset by strand
pos_srnas_gr<-subset(red_srnas_gr, strand=="+")
neg_srnas_gr<-subset(red_srnas_gr, strand=="-")

# this uses code from BH srna_calc and utr_calc to re-name the new elements 
# (needed to add 'as.integer' to remove whitespace before coordinates)
names(pos_srnas_gr) <- apply(as.data.frame(pos_srnas_gr), 1, function(x) paste("ID=putative_sRNA:p", as.integer(x[2]), "_", as.integer(x[3]), ";", sep = ""))
names(neg_srnas_gr) <- apply(as.data.frame(neg_srnas_gr), 1, function(x) paste("ID=putative_sRNA:m", as.integer(x[2]), "_", as.integer(x[3]), ";", sep = ""))

pos_utrs_gr<-subset(red_utrs_gr, strand=="+")
neg_utrs_gr<-subset(red_utrs_gr, strand=="-")
names(pos_utrs_gr) <- apply(as.data.frame(pos_utrs_gr),1, function(x) paste("ID=putative_UTR:p", as.integer(x[2]), "_", as.integer(x[3]), ";", sep = ""))
names(neg_utrs_gr) <- apply(as.data.frame(neg_utrs_gr),1, function(x) paste("ID=putative_UTR:m", as.integer(x[2]), "_", as.integer(x[3]), ";", sep = ""))

# add to major features with strand feature editor (BH function)

# make 'major features file' for each strand (use major_features func from BH)
pos_features<-major_features(here("ref/NC_002945.4.gff3"), ".", "+", "ncRNA")
neg_features<-major_features(here("ref/NC_002945.4.gff3"), ".", "-", "ncRNA")

# strand_feature_editor(target_strand, sRNA_IRanges, UTR_IRanges, major_strand_features) 
# this should join utr and srna features together
pos_strand<-strand_feature_editor(target_strand = "+", pos_srnas_gr, pos_utrs_gr, pos_features)
neg_strand<-strand_feature_editor(target_strand = "-", neg_srnas_gr, neg_utrs_gr, neg_features)
# use last step of ffe to create new file
## Creating the final annotation dataframe by combining both strand dataframe and adding missing information like child features from the original GFF3 file.
gff <- read.delim(here("ref/NC_002945.4.gff3"), header = FALSE, comment.char = "#")
annotation_dataframe <- rbind(gff, pos_strand, neg_strand)
## Remove all the repeating information.
annotation_dataframe <- unique(annotation_dataframe)
## Order the dataframe by feature start coordinates.
annotation_dataframe <- annotation_dataframe[order(annotation_dataframe[,4]),]

## Restore the original header.
f <- readLines(here("ref/NC_002945.4.gff3"))
header <- c()
i <- 1
while (grepl("#",f[i])==TRUE) {
  f_line <- f[i]
  header <- c(header,f_line)
  i <- i+1
}
# add a line to indicate the origin of the file (single # commas should be ignored by programs)
header <- c(header, "# produced by baerhunter 23_02_26")

## Create the final GFF3 file. 
output_file<-"BH_output/combined_gffs_23_02_26.gff3"
write.table(header, output_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(annotation_dataframe, output_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE, append = TRUE)
