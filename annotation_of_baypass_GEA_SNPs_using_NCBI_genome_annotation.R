### Annotation of BayPass GEA SNPs using NCBI genome annotation
### 2025-03-12
### Jason A. Toy
### Last edited: 2026-12-01


############################################# Script for pulling candidate loci from BayPass runs #################################################

#assumes candidate loci have a BF > 20 for at least one env variable tested

#################################################################################################################################################

######## Set-up ############
remove(list = ls())

#set working directory
setwd("C:/Users/jason/OneDrive/Documents/ucsc/projects/landscape_genomics/kelp_perch/")
getwd()

#load libraries
library(tidyverse)
library(dplyr)

#read in BFs
#use read_table2 because uneven amount of white spaces between columns
sstmean <- read_table2("pipeline_outputs/bayepass/aux_model_GEA/all_pops_bp_aux_model_sstmean_summary_betai.out", col_names = TRUE) 
sstrange <- read_table2("pipeline_outputs/bayepass/aux_model_GEA/all_pops_bp_aux_model_sstrange_summary_betai.out", col_names = TRUE) 
sstmax <- read_table2("pipeline_outputs/bayepass/aux_model_GEA/all_pops_bp_aux_model_sstmax_summary_betai.out", col_names = TRUE) 
sstmin <- read_table2("pipeline_outputs/bayepass/aux_model_GEA/all_pops_bp_aux_model_sstmin_summary_betai.out", col_names = TRUE) 
dissox <- read_table2("pipeline_outputs/bayepass/aux_model_GEA/all_pops_bp_aux_model_dissox_summary_betai.out", col_names = TRUE) 
ph <- read_table2("pipeline_outputs/bayepass/aux_model_GEA/all_pops_bp_aux_model_ph_summary_betai.out", col_names = TRUE) 
#chlomean <- 
#chlorange <- 
#chlomax <- 
#chlomin <- 
#lat <- 

#read in loc names
locnames <- read.table("pipeline_outputs/bayepass/baypass_all_pops_snp_list.txt", h = F) %>% rename(snp = V1) #load baypass snp list
dim(locnames) #6,711,250 loci

################################################################################################################################################

######## Pull info out from BF dataframe ########

#pull BFs for each covariable
BFs_sstmean <- sstmean$'BF(dB)'
BFs_sstrange <- sstrange$'BF(dB)'
BFs_sstmax <- sstmax$'BF(dB)'
BFs_sstmin <- sstmin$'BF(dB)'
BFs_dissox <- dissox$'BF(dB)'
BFs_ph <- ph$'BF(dB)'

#pull marker numbers
#markers <- c(BFs[1:5729, 'MRK'])
markers <- sstmean$'MRK'

#Create data frame with markers & BFs for each covariable as rows
BFs_ALL <- data.frame(locnames, markers, BFs_sstmean, BFs_sstrange, BFs_sstmax, BFs_sstmin, BFs_dissox, BFs_ph) %>% 
  separate(snp, into = c("contig", "pos"), sep = "_(?=[^_]+$)", remove = TRUE) %>% #this says split at a "_" followed by anything except another "_" until the end of the line
  mutate(pos = as.numeric(pos))
names(BFs_ALL) <- c("contig", "pos", "baypass_locus_id", "SST_Mean", "SST_Range", "SST_Max", "SST_Min", "DO", "pH")


######## Pull out putative candidate loci by env variable ########

canloci_sstmean <- BFs_ALL %>% dplyr::select(contig, pos, baypass_locus_id, SST_Mean) %>% filter(SST_Mean > 20) %>% rename(BF = SST_Mean) %>% unite(col = location, contig, pos, remove = FALSE)
canloci_sstrange <- BFs_ALL %>% dplyr::select(contig, pos, baypass_locus_id, SST_Range) %>% filter(SST_Range > 20) %>% rename(BF = SST_Range) %>% unite(col = location, contig, pos, remove = FALSE)
canloci_sstmax <- BFs_ALL %>% dplyr::select(contig, pos, baypass_locus_id, SST_Max) %>% filter(SST_Max > 20) %>% rename(BF = SST_Max) %>% unite(col = location, contig, pos, remove = FALSE)
canloci_sstmin <- BFs_ALL %>% dplyr::select(contig, pos, baypass_locus_id, SST_Min) %>% filter(SST_Min > 20) %>% rename(BF = SST_Min) %>% unite(col = location, contig, pos, remove = FALSE)
canloci_dissox <- BFs_ALL %>% dplyr::select(contig, pos, baypass_locus_id, DO) %>% filter(DO > 20) %>% rename(BF = DO) %>% unite(col = location, contig, pos, remove = FALSE)
canloci_ph <- BFs_ALL %>% dplyr::select(contig, pos, baypass_locus_id, pH) %>% filter(pH > 20) %>% rename(BF = pH) %>% unite(col = location, contig, pos, remove = FALSE)

#make summary table
env_var <- c("SST_Mean", "SST_Range", "SST_Max", "SST_Min", "DO", "pH")

num_loci_BF_gt_20 <- c(nrow(canloci_sstmean), nrow(canloci_sstrange), nrow(canloci_sstmax), nrow(canloci_sstmin), nrow(canloci_dissox), nrow(canloci_ph))

avg_BF <- c(mean(canloci_sstmean$BF), mean(canloci_sstrange$BF), mean(canloci_sstmax$BF), mean(canloci_sstmin$BF), mean(canloci_dissox$BF), mean(canloci_ph$BF))

canloci_sum <- tibble(env_var, num_loci_BF_gt_20, avg_BF)
write_tsv(canloci_sum, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/candidate_loci_summary_by_var.tsv")


####### Map loci to annotated genes and thin to one locus per gene (keep locus with highest BF) ######

#### load annotations (gff filtered for only gene entries)
gff_genes <- read_tsv("reference_genome/NCBI_annotation/GCF_029030835.1_ASM2903083v1_genomic.gff/GCF_029030835.1_ASM2903083v1_genomic_genes.gff", col_names = FALSE)

# Ensure proper column names for the GFF file
colnames(gff_genes) <- c("seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes")

# Create function to split key-value pairs into a named list
parse_attributes <- function(attr_string) {
  attr_list <- str_split(attr_string, ";")[[1]]  # Split by semicolon
  attr_pairs <- str_split(attr_list, "=", n = 2, simplify = TRUE)  # Split by =
  set_names(attr_pairs[, 2], attr_pairs[, 1])  # Create named vector (key = column name, value = content)
}

# Apply function to each row and convert to a data frame
gff_genes_parsed <- gff_genes %>%
  mutate(parsed = map(attributes, parse_attributes)) %>%  # Parse each attributes column into a named list stored in a new column called "parsed". Must use map() because our custom function is not vectorized (expects only a single string, not a vector of strings)
  unnest_wider(parsed) %>%  # Expand "parsed" list column into separate columns
  separate(ID, into=c("feat_type", "gene_symbol"), sep = "-", extra = "merge", remove = TRUE)


# load NCBI sequence report for original contig names
contig_name_mapping <- read_tsv("reference_genome/NCBI_annotation/sequence_report_clean.tsv") %>% 
  dplyr::select(RefSeq_seq_accession, Sequence_name)

# add original contig names to gff
gff_genes_origcontnames <- gff_genes_parsed %>% 
  left_join(contig_name_mapping, by = c("seqid" = "RefSeq_seq_accession")) %>% # map original contig names to RefSeq names
  rename(contig = Sequence_name)



#### Joining genome annotation and candidate loci dataframes

## SST mean (14,461 genes, 1144 with BF >= 50, 1119 BF>= 50 & protein coding)
cangenes_sstmean_annot <- canloci_sstmean %>% 
  left_join(
    gff_genes_origcontnames,
    by = "contig"
    ) %>% 
  mutate(                                               # classify SNPs based on position and gene strand
    snp_type = case_when(
      pos >= start & pos <= end ~ "inside",
      strand == "+" &
        pos >= start - 200 & pos < start ~ "upstream",
      strand == "-" &
        pos > end & pos <= end + 200 ~ "upstream",
      TRUE ~ "not_in_gene"
    )
  ) %>% 
  filter(snp_type != "not_in_gene") %>%   # Retain only intragenic and upstream SNPs
  #filter(gene_biotype == "protein_coding") %>% #filter out non-coding RNAs
  group_by(Dbxref) %>% # group by gene to count snps per gene
  mutate(snp_count = n_distinct(baypass_locus_id)) %>%
  ungroup() %>% 
  #arrange(baypass_locus_id) %>% #arrange by baypass_locus_id, then BF
  #distinct(baypass_locus_id, .keep_all = TRUE) %>%  #removes duplicates where a SNP is simultaneously within one gene and also <200 upstream of another (keeps highest BF)
  arrange(Dbxref, desc(BF)) %>% #arrange by gene_id then BF to thin down to one snp per gene 
  distinct(Dbxref, .keep_all = TRUE) %>% #thin to one snp per gene (keeps SNP with highest BF) %>% 
  mutate(
    gene_length = end - start + 1,   #add new column for gene length
    snps_per_bp = snp_count/gene_length   #add new column for snps per bp (snp density)
  ) %>% 
  arrange(desc(BF), desc(snps_per_bp)) %>% #arrange by BF, then by snp density
  mutate(env_var = "sstmean") #add env var label for combining dataframes later

cangenes_sstmean_annot_BF50 <- cangenes_sstmean_annot %>% filter(BF >= 50) # filter for genes with a SNP with BF >= 50


# Count how many genes are represented by each SNP
sstmean_snp_mapping <- cangenes_sstmean_annot_BF50 %>%
  group_by(baypass_locus_id) %>%
  summarise(
    n_genes = n_distinct(Dbxref),
    .groups = "drop"
  )

# Summarize mapping redundancy
sstmean_snp_mapping %>%
  summarise(
    n_snps = n(),
    n_total_genes = sum(n_genes),
    n_multimapping_snps = sum(n_genes > 1),
    n_genes_from_multimapping_snps = sum(n_genes[n_genes > 1]),
    n_extra_gene_assignments = sum(n_genes - 1),
    pct_multimapping_snps = n_multimapping_snps/n_snps * 100
  )

# A tibble: 1 × 6
# n_snps n_total_genes n_multimapping_snps n_genes_from_multimapping_snps n_extra_gene_assignments pct_multimapping_snps
#  <int>         <int>               <int>                          <int>                    <dbl>                 <dbl>
#   1101          1144                  42                             85                       43                  3.81



# Summarize gene biotypes and SNP locations
sstmean_annotation_summary <- cangenes_sstmean_annot_BF50 %>%
  count(gene_biotype, snp_type, name = "n_associations") %>%
  mutate(
    pct_total = round(100 * n_associations / sum(n_associations), 2)
  ) %>%
  group_by(gene_biotype) %>%
  mutate(
    pct_within_biotype = round(100 * n_associations / sum(n_associations), 2)
  ) %>%
  ungroup() %>%
  arrange(desc(n_associations))

sstmean_annotation_summary

# A tibble: 4 × 5
# gene_biotype   snp_type n_associations pct_total pct_within_biotype
#   <chr>          <chr>             <int>     <dbl>              <dbl>
# 1 protein_coding inside             1092     95.4               97.6 
# 2 protein_coding upstream             27      2.36               2.41
# 3 lncRNA         inside               24      2.1               96   
# 4 lncRNA         upstream              1      0.09               4





## SST range (13,864 genes, 550 with BF >= 50, 537 with BF >= 50 & protein coding)
cangenes_sstrange_annot <- canloci_sstrange %>%  
  left_join(
    gff_genes_origcontnames,
    by = "contig"
  ) %>% 
  mutate(                                               # classify SNPs based on position and gene strand
    snp_type = case_when(
      pos >= start & pos <= end ~ "inside",
      strand == "+" &
        pos >= start - 200 & pos < start ~ "upstream",
      strand == "-" &
        pos > end & pos <= end + 200 ~ "upstream",
      TRUE ~ "not_in_gene"
    )
  ) %>% 
  filter(snp_type != "not_in_gene") %>%   # Retain only intragenic and upstream SNPs
  #filter(gene_biotype == "protein_coding") %>% #filter out non-coding RNAs
  group_by(Dbxref) %>% # group by gene to count snps per gene
  mutate(snp_count = n_distinct(baypass_locus_id)) %>%
  ungroup() %>% 
  #arrange(baypass_locus_id) %>% #arrange by baypass_locus_id, then BF
  #distinct(baypass_locus_id, .keep_all = TRUE) %>%  #removes duplicates where a SNP is simultaneously within one gene and also <200 upstream of another (keeps highest BF)
  arrange(Dbxref, desc(BF)) %>% #arrange by gene_id then BF to thin down to one snp per gene 
  distinct(Dbxref, .keep_all = TRUE) %>% #thin to one snp per gene (keeps SNP with highest BF) %>% 
  mutate(
    gene_length = end - start + 1,   #add new column for gene length
    snps_per_bp = snp_count/gene_length   #add new column for snps per bp (snp density)
  ) %>% 
  arrange(desc(BF), desc(snps_per_bp)) %>% #arrange by BF, then by snp density
  mutate(env_var = "sstrange") #add env var label for combining dataframes later

cangenes_sstrange_annot_BF50 <- cangenes_sstrange_annot %>% filter(BF >= 50) # filter for genes with a SNP with BF >= 50


# Count how many genes are represented by each SNP
sstrange_snp_mapping <- cangenes_sstrange_annot_BF50 %>%
  group_by(baypass_locus_id) %>%
  summarise(
    n_genes = n_distinct(Dbxref),
    .groups = "drop"
  )

# Summarize mapping redundancy
sstrange_snp_mapping %>%
  summarise(
    n_snps = n(),
    n_total_genes = sum(n_genes),
    n_multimapping_snps = sum(n_genes > 1),
    n_genes_from_multimapping_snps = sum(n_genes[n_genes > 1]),
    n_extra_gene_assignments = sum(n_genes - 1),
    pct_multimapping_snps = n_multimapping_snps/n_snps * 100
  )

# A tibble: 1 × 6
# n_snps n_total_genes n_multimapping_snps n_genes_from_multimapping_snps n_extra_gene_assignments pct_multimapping_snps
#  <int>         <int>               <int>                          <int>                    <dbl>                 <dbl>
#   530           550                  20                             40                       20                  3.77


# Summarize gene biotypes and SNP locations
sstrange_annotation_summary <- cangenes_sstrange_annot_BF50 %>%
  count(gene_biotype, snp_type, name = "n_associations") %>%
  mutate(
    pct_total = round(100 * n_associations / sum(n_associations), 2)
  ) %>%
  group_by(gene_biotype) %>%
  mutate(
    pct_within_biotype = round(100 * n_associations / sum(n_associations), 2)
  ) %>%
  ungroup() %>%
  arrange(desc(n_associations))

sstrange_annotation_summary

# A tibble: 4 × 5
# gene_biotype   snp_type n_associations pct_total pct_within_biotype
#   <chr>          <chr>             <int>     <dbl>              <dbl>
# 1 protein_coding inside              530     96.4               98.7 
# 2 lncRNA         inside               12      2.18              92.3 
# 3 protein_coding upstream              7      1.27               1.3 
# 4 lncRNA         upstream              1      0.18               7.69





## SST max (8267 genes, 766 with BF >= 50, 747 with BF >= 50 & protein coding)
cangenes_sstmax_annot <- canloci_sstmax %>%  
  left_join(
    gff_genes_origcontnames,
    by = "contig"
  ) %>% 
  mutate(                                               # classify SNPs based on position and gene strand
    snp_type = case_when(
      pos >= start & pos <= end ~ "inside",
      strand == "+" &
        pos >= start - 200 & pos < start ~ "upstream",
      strand == "-" &
        pos > end & pos <= end + 200 ~ "upstream",
      TRUE ~ "not_in_gene"
    )
  ) %>% 
  filter(snp_type != "not_in_gene") %>%   # Retain only intragenic and upstream SNPs
  #filter(gene_biotype == "protein_coding") %>% #filter out non-coding RNAs
  group_by(Dbxref) %>% # group by gene to count snps per gene
  mutate(snp_count = n_distinct(baypass_locus_id)) %>%
  ungroup() %>% 
  #arrange(baypass_locus_id) %>% #arrange by baypass_locus_id, then BF
  #distinct(baypass_locus_id, .keep_all = TRUE) %>%  #removes duplicates where a SNP is simultaneously within one gene and also <200 upstream of another (keeps highest BF)
  arrange(Dbxref, desc(BF)) %>% #arrange by gene_id then BF to thin down to one snp per gene 
  distinct(Dbxref, .keep_all = TRUE) %>% #thin to one snp per gene (keeps SNP with highest BF) %>% 
  mutate(
    gene_length = end - start + 1,   #add new column for gene length
    snps_per_bp = snp_count/gene_length   #add new column for snps per bp (snp density)
  ) %>% 
  arrange(desc(BF), desc(snps_per_bp)) %>% #arrange by BF, then by snp density
  mutate(env_var = "sstmax") #add env var label for combining dataframes later

cangenes_sstmax_annot_BF50 <- cangenes_sstmax_annot %>% filter(BF >= 50) # filter for genes with a SNP with BF >= 50


# Count how many genes are represented by each SNP
sstmax_snp_mapping <- cangenes_sstmax_annot_BF50 %>%
  group_by(baypass_locus_id) %>%
  summarise(
    n_genes = n_distinct(Dbxref),
    .groups = "drop"
  )

# Summarize mapping redundancy
sstmax_snp_mapping %>%
  summarise(
    n_snps = n(),
    n_total_genes = sum(n_genes),
    n_multimapping_snps = sum(n_genes > 1),
    n_genes_from_multimapping_snps = sum(n_genes[n_genes > 1]),
    n_extra_gene_assignments = sum(n_genes - 1),
    pct_multimapping_snps = n_multimapping_snps/n_snps * 100
  )

# A tibble: 1 × 6
# n_snps n_total_genes n_multimapping_snps n_genes_from_multimapping_snps n_extra_gene_assignments pct_multimapping_snps
#   <int>         <int>               <int>                          <int>                    <dbl>                 <dbl>
#    735           766                  30                             61                       31                  4.08



# Summarize gene biotypes and SNP locations
sstmax_annotation_summary <- cangenes_sstmax_annot_BF50 %>%
  count(gene_biotype, snp_type, name = "n_associations") %>%
  mutate(
    pct_total = round(100 * n_associations / sum(n_associations), 2)
  ) %>%
  group_by(gene_biotype) %>%
  mutate(
    pct_within_biotype = round(100 * n_associations / sum(n_associations), 2)
  ) %>%
  ungroup() %>%
  arrange(desc(n_associations))

sstmax_annotation_summary

# A tibble: 4 × 5
# gene_biotype   snp_type n_associations pct_total pct_within_biotype
#   <chr>          <chr>             <int>     <dbl>              <dbl>
# 1 protein_coding inside              724     94.5               96.9 
# 2 protein_coding upstream             23      3                  3.08
# 3 lncRNA         inside               18      2.35             100   
# 4 tRNA           upstream              1      0.13             100





## SST min (17,048 protein coding genes, 694 with BF >= 50, 683 with BF >= 50 & protein coding)
cangenes_sstmin_annot <- canloci_sstmin %>%  
  left_join(
    gff_genes_origcontnames,
    by = "contig"
  ) %>% 
  mutate(                                               # classify SNPs based on position and gene strand
    snp_type = case_when(
      pos >= start & pos <= end ~ "inside",
      strand == "+" &
        pos >= start - 200 & pos < start ~ "upstream",
      strand == "-" &
        pos > end & pos <= end + 200 ~ "upstream",
      TRUE ~ "not_in_gene"
    )
  ) %>% 
  filter(snp_type != "not_in_gene") %>%   # Retain only intragenic and upstream SNPs
  #filter(gene_biotype == "protein_coding") %>% #filter out non-coding RNAs
  group_by(Dbxref) %>% # group by gene to count snps per gene
  mutate(snp_count = n_distinct(baypass_locus_id)) %>%
  ungroup() %>% 
  #arrange(baypass_locus_id) %>% #arrange by baypass_locus_id, then BF
  #distinct(baypass_locus_id, .keep_all = TRUE) %>%  #removes duplicates where a SNP is simultaneously within one gene and also <200 upstream of another (keeps highest BF)
  arrange(Dbxref, desc(BF)) %>% #arrange by gene_id then BF to thin down to one snp per gene 
  distinct(Dbxref, .keep_all = TRUE) %>% #thin to one snp per gene (keeps SNP with highest BF) %>% 
  mutate(
    gene_length = end - start + 1,   #add new column for gene length
    snps_per_bp = snp_count/gene_length   #add new column for snps per bp (snp density)
  ) %>% 
  arrange(desc(BF), desc(snps_per_bp)) %>% #arrange by BF, then by snp density
  mutate(env_var = "sstmin") #add env var label for combining dataframes later

cangenes_sstmin_annot_BF50 <- cangenes_sstmin_annot %>% filter(BF >= 50) # filter for genes with a SNP with BF >= 50


# Count how many genes are represented by each SNP
sstmin_snp_mapping <- cangenes_sstmin_annot_BF50 %>%
  group_by(baypass_locus_id) %>%
  summarise(
    n_genes = n_distinct(Dbxref),
    .groups = "drop"
  )

# Summarize mapping redundancy
sstmin_snp_mapping %>%
  summarise(
    n_snps = n(),
    n_total_genes = sum(n_genes),
    n_multimapping_snps = sum(n_genes > 1),
    n_genes_from_multimapping_snps = sum(n_genes[n_genes > 1]),
    n_extra_gene_assignments = sum(n_genes - 1),
    pct_multimapping_snps = n_multimapping_snps/n_snps * 100
  )

# A tibble: 1 × 6
# n_snps n_total_genes n_multimapping_snps n_genes_from_multimapping_snps n_extra_gene_assignments pct_multimapping_snps
#   <int>         <int>               <int>                          <int>                    <dbl>                 <dbl>
#    670           694                  24                             48                       24                  3.58


# Summarize gene biotypes and SNP locations
sstmin_annotation_summary <- cangenes_sstmin_annot_BF50 %>%
  count(gene_biotype, snp_type, name = "n_associations") %>%
  mutate(
    pct_total = round(100 * n_associations / sum(n_associations), 2)
  ) %>%
  group_by(gene_biotype) %>%
  mutate(
    pct_within_biotype = round(100 * n_associations / sum(n_associations), 2)
  ) %>%
  ungroup() %>%
  arrange(desc(n_associations))

sstmin_annotation_summary
# A tibble: 3 × 5
# gene_biotype   snp_type n_associations pct_total pct_within_biotype
#   <chr>          <chr>             <int>     <dbl>              <dbl>
# 1 protein_coding inside              670     96.5                98.1
# 2 protein_coding upstream             13      1.87                1.9
# 3 lncRNA         inside               11      1.59              100 





## Dissolved Oxygen (12,747 protein coding genes, 1235 with BF >= 50, 1209 with BF >= 50 & protein coding)
cangenes_dissox_annot <- canloci_dissox %>%  
  left_join(
    gff_genes_origcontnames,
    by = "contig"
  ) %>% 
  mutate(                                               # classify SNPs based on position and gene strand
    snp_type = case_when(
      pos >= start & pos <= end ~ "inside",
      strand == "+" &
        pos >= start - 200 & pos < start ~ "upstream",
      strand == "-" &
        pos > end & pos <= end + 200 ~ "upstream",
      TRUE ~ "not_in_gene"
    )
  ) %>% 
  filter(snp_type != "not_in_gene") %>%   # Retain only intragenic and upstream SNPs
  #filter(gene_biotype == "protein_coding") %>% #filter out non-coding RNAs
  group_by(Dbxref) %>% # group by gene to count snps per gene
  mutate(snp_count = n_distinct(baypass_locus_id)) %>%
  ungroup() %>% 
  #arrange(baypass_locus_id) %>% #arrange by baypass_locus_id, then BF
  #distinct(baypass_locus_id, .keep_all = TRUE) %>%  #removes duplicates where a SNP is simultaneously within one gene and also <200 upstream of another (keeps highest BF)
  arrange(Dbxref, desc(BF)) %>% #arrange by gene_id then BF to thin down to one snp per gene 
  distinct(Dbxref, .keep_all = TRUE) %>% #thin to one snp per gene (keeps SNP with highest BF) %>% 
  mutate(
    gene_length = end - start + 1,   #add new column for gene length
    snps_per_bp = snp_count/gene_length   #add new column for snps per bp (snp density)
  ) %>% 
  arrange(desc(BF), desc(snps_per_bp)) %>% #arrange by BF, then by snp density
  mutate(env_var = "dissox") #add env var label for combining dataframes later

cangenes_dissox_annot_BF50 <- cangenes_dissox_annot %>% filter(BF >= 50) # filter for genes with a SNP with BF >= 50


# Count how many genes are represented by each SNP
dissox_snp_mapping <- cangenes_dissox_annot_BF50 %>%
  group_by(baypass_locus_id) %>%
  summarise(
    n_genes = n_distinct(Dbxref),
    .groups = "drop"
  )

# Summarize mapping redundancy
dissox_snp_mapping %>%
  summarise(
    n_snps = n(),
    n_total_genes = sum(n_genes),
    n_multimapping_snps = sum(n_genes > 1),
    n_genes_from_multimapping_snps = sum(n_genes[n_genes > 1]),
    n_extra_gene_assignments = sum(n_genes - 1),
    pct_multimapping_snps = n_multimapping_snps/n_snps * 100
  )

# A tibble: 1 × 6
# n_snps n_total_genes n_multimapping_snps n_genes_from_multimapping_snps n_extra_gene_assignments pct_multimapping_snps
#   <int>         <int>               <int>                          <int>                    <dbl>                 <dbl>
#   1192          1235                  43                             86                       43                  3.61


# Summarize gene biotypes and SNP locations
dissox_annotation_summary <- cangenes_dissox_annot_BF50 %>%
  count(gene_biotype, snp_type, name = "n_associations") %>%
  mutate(
    pct_total = round(100 * n_associations / sum(n_associations), 2)
  ) %>%
  group_by(gene_biotype) %>%
  mutate(
    pct_within_biotype = round(100 * n_associations / sum(n_associations), 2)
  ) %>%
  ungroup() %>%
  arrange(desc(n_associations))

dissox_annotation_summary

# A tibble: 4 × 5
# gene_biotype   snp_type n_associations pct_total pct_within_biotype
#   <chr>          <chr>             <int>     <dbl>              <dbl>
# 1 protein_coding inside             1188     96.2               98.3 
# 2 lncRNA         inside               23      1.86             100   
# 3 protein_coding upstream             21      1.7                1.74
# 4 tRNA           upstream              3      0.24             100  





## pH (15,571 protein coding genes, 1091 with BF >= 50, 1073 with BF >= 50 & protein coding)
cangenes_ph_annot <- canloci_ph %>%  
  left_join(
    gff_genes_origcontnames,
    by = "contig"
  ) %>% 
  mutate(                                               # classify SNPs based on position and gene strand
    snp_type = case_when(
      pos >= start & pos <= end ~ "inside",
      strand == "+" &
        pos >= start - 200 & pos < start ~ "upstream",
      strand == "-" &
        pos > end & pos <= end + 200 ~ "upstream",
      TRUE ~ "not_in_gene"
    )
  ) %>% 
  filter(snp_type != "not_in_gene") %>%   # Retain only intragenic and upstream SNPs
  #filter(gene_biotype == "protein_coding") %>% #filter out non-coding RNAs
  group_by(Dbxref) %>% # group by gene to count snps per gene
  mutate(snp_count = n_distinct(baypass_locus_id)) %>%
  ungroup() %>% 
  #arrange(baypass_locus_id) %>% #arrange by baypass_locus_id, then BF
  #distinct(baypass_locus_id, .keep_all = TRUE) %>%  #removes duplicates where a SNP is simultaneously within one gene and also <200 upstream of another (keeps highest BF)
  arrange(Dbxref, desc(BF)) %>% #arrange by gene_id then BF to thin down to one snp per gene 
  distinct(Dbxref, .keep_all = TRUE) %>% #thin to one snp per gene (keeps SNP with highest BF) %>% 
  mutate(
    gene_length = end - start + 1,   #add new column for gene length
    snps_per_bp = snp_count/gene_length   #add new column for snps per bp (snp density)
  ) %>% 
  arrange(desc(BF), desc(snps_per_bp)) %>% #arrange by BF, then by snp density
  mutate(env_var = "ph") #add env var label for combining dataframes later

cangenes_ph_annot_BF50 <- cangenes_ph_annot %>% filter(BF >= 50) # filter for genes with a SNP with BF >= 50


# Count how many genes are represented by each SNP
ph_snp_mapping <- cangenes_ph_annot_BF50 %>%
  group_by(baypass_locus_id) %>%
  summarise(
    n_genes = n_distinct(Dbxref),
    .groups = "drop"
  )

# Summarize mapping redundancy
ph_snp_mapping %>%
  summarise(
    n_snps = n(),
    n_total_genes = sum(n_genes),
    n_multimapping_snps = sum(n_genes > 1),
    n_genes_from_multimapping_snps = sum(n_genes[n_genes > 1]),
    n_extra_gene_assignments = sum(n_genes - 1),
    pct_multimapping_snps = n_multimapping_snps/n_snps * 100
  )

# A tibble: 1 × 6
# n_snps n_total_genes n_multimapping_snps n_genes_from_multimapping_snps n_extra_gene_assignments pct_multimapping_snps
#  <int>         <int>               <int>                          <int>                    <dbl>                 <dbl>
#   1057          1091                  33                             67                       34                  3.12


# Summarize gene biotypes and SNP locations
ph_annotation_summary <- cangenes_ph_annot_BF50 %>%
  count(gene_biotype, snp_type, name = "n_associations") %>%
  mutate(
    pct_total = round(100 * n_associations / sum(n_associations), 2)
  ) %>%
  group_by(gene_biotype) %>%
  mutate(
    pct_within_biotype = round(100 * n_associations / sum(n_associations), 2)
  ) %>%
  ungroup() %>%
  arrange(desc(n_associations))

ph_annotation_summary

# A tibble: 4 × 5
# gene_biotype   snp_type n_associations pct_total pct_within_biotype
#   <chr>          <chr>             <int>     <dbl>              <dbl>
# 1 protein_coding inside             1054     96.6               98.2 
# 2 protein_coding upstream             19      1.74               1.77
# 3 lncRNA         inside               17      1.56             100   
# 4 tRNA           upstream              1      0.09             100





#write lists of candidate genes to files
write_tsv(cangenes_sstmean_annot_BF50, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/sstmean_candidate_genes_annot_BF50.tsv")
write_tsv(cangenes_sstrange_annot_BF50, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/sstrange_candidate_genes_annot_BF50.tsv")
write_tsv(cangenes_sstmax_annot_BF50, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/sstmax_candidate_genes_annot_BF50.tsv")
write_tsv(cangenes_sstmin_annot_BF50, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/sstmin_candidate_genes_annot_BF50.tsv")
write_tsv(cangenes_dissox_annot_BF50, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/dissox_candidate_genes_annot_BF50.tsv")
write_tsv(cangenes_ph_annot_BF50, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/ph_candidate_genes_annot_BF50.tsv")



#make summary table for candidate genes
num_genes_w_candidate_loci_BF50 <- c(nrow(cangenes_sstmean_annot_BF50), nrow(cangenes_sstrange_annot_BF50), nrow(cangenes_sstmax_annot_BF50), nrow(cangenes_sstmin_annot_BF50), nrow(cangenes_dissox_annot_BF50), nrow(cangenes_ph_annot_BF50))
avg_BF <- c(mean(cangenes_sstmean_annot_BF50$BF), mean(cangenes_sstrange_annot_BF50$BF), mean(cangenes_sstmax_annot_BF50$BF), mean(cangenes_sstmin_annot_BF50$BF), mean(cangenes_dissox_annot_BF50$BF), mean(cangenes_ph_annot_BF50$BF))

cangenes_sum <- tibble(env_var, num_genes_w_candidate_loci_BF50, avg_BF)
write_tsv(cangenes_sum, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/candidate_genes_BF50_summary_by_var.tsv")


# Visualize overlap in genes among environmental variables
library(ggvenn)

# Temp variables only (ggvenn can only visualize 4 variables at a time)
gene_lists_temp <- list(
  SST_Mean = unique(cangenes_sstmean_annot_BF50$Dbxref),
  SST_Range = unique(cangenes_sstrange_annot_BF50$Dbxref),
  SST_Max = unique(cangenes_sstmax_annot_BF50$Dbxref),
  SST_Min = unique(cangenes_sstmin_annot_BF50$Dbxref)
#  DO = unique(cangenes_dissox_annot_BF50$Dbxref),
#  pH = unique(cangenes_ph_annot_BF50$Dbxref)
)

# Plot the Venn diagram
ggvenn(gene_lists_temp)


# SST Mean, DO, and pH
gene_lists_temp_do_ph <- list(
  SST_Mean = unique(cangenes_sstmean_annot_BF50$Dbxref),
  SST_Range = unique(cangenes_sstrange_annot_BF50$Dbxref),
  DO = unique(cangenes_dissox_annot_BF50$Dbxref),
  pH = unique(cangenes_ph_annot_BF50$Dbxref)
)

# Plot the Venn diagram
ggvenn(gene_lists_temp_do_ph)


# SST Min, SST Max, DO, and pH
gene_lists_max_min_do_ph <- list(
  SST_Min = unique(cangenes_sstmin_annot_BF50$Dbxref),
  SST_Max = unique(cangenes_sstmax_annot_BF50$Dbxref),
  DO = unique(cangenes_dissox_annot_BF50$Dbxref),
  pH = unique(cangenes_ph_annot_BF50$Dbxref)
)

# Plot the Venn diagram
ggvenn(gene_lists_max_min_do_ph)



### Filter gene lists for genes also identified as candidates in XtX and fastPCA analyses

# load annotated xtx/fpca candidate genes
#xtxfpca <- read_tsv("pipeline_outputs/xtx_fpca_snps_mapped_to_ncbi_annot_genes_uniq_XtXst_sorted.tsv")  # old snp/gene list
xtxfpca <- read_tsv("./manuscript_pop_gen/molecular_ecology_submission/2026_resubmission/xtx_fpca_common_outlier_snps_mapped_to_ncbi_annot_genes_uniq_XtXst_sorted.tsv")

# keep genes in each environmental gene list that are also in xtxfpca list
cangenes_sstmean_common <- cangenes_sstmean_annot %>% filter(Dbxref %in% xtxfpca$Dbxref)
cangenes_sstmean_common_BF50 <- cangenes_sstmean_annot_BF50 %>% filter(Dbxref %in% xtxfpca$Dbxref)

cangenes_sstrange_common <- cangenes_sstrange_annot %>% filter(Dbxref %in% xtxfpca$Dbxref)
cangenes_sstrange_common_BF50 <- cangenes_sstrange_annot_BF50 %>% filter(Dbxref %in% xtxfpca$Dbxref)

cangenes_sstmax_common <- cangenes_sstmax_annot %>% filter(Dbxref %in% xtxfpca$Dbxref)
cangenes_sstmax_common_BF50 <- cangenes_sstmax_annot_BF50 %>% filter(Dbxref %in% xtxfpca$Dbxref)

cangenes_sstmin_common <- cangenes_sstmin_annot %>% filter(Dbxref %in% xtxfpca$Dbxref)
cangenes_sstmin_common_BF50 <- cangenes_sstmin_annot_BF50 %>% filter(Dbxref %in% xtxfpca$Dbxref)

cangenes_dissox_common <- cangenes_dissox_annot %>% filter(Dbxref %in% xtxfpca$Dbxref)
cangenes_dissox_common_BF50 <- cangenes_dissox_annot_BF50 %>% filter(Dbxref %in% xtxfpca$Dbxref)

cangenes_ph_common <- cangenes_ph_annot %>% filter(Dbxref %in% xtxfpca$Dbxref)
cangenes_ph_common_BF50 <- cangenes_ph_annot_BF50 %>% filter(Dbxref %in% xtxfpca$Dbxref)

#write lists of candidate genes to files
write_tsv(cangenes_sstmean_common_BF50, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/sstmean_candidate_genes_common_BF50.tsv")
write_tsv(cangenes_sstrange_common_BF50, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/sstrange_candidate_genes_common_BF50.tsv")
write_tsv(cangenes_sstmax_common_BF50, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/sstmax_candidate_genes_common_BF50.tsv")
write_tsv(cangenes_sstmin_common_BF50, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/sstmin_candidate_genes_common_BF50.tsv")
write_tsv(cangenes_dissox_common_BF50, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/dissox_candidate_genes_common_BF50.tsv")
write_tsv(cangenes_ph_common_BF50, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/ph_candidate_genes_common_BF50.tsv")

# create combined dataset of associations for all envs and write to file
cangenes_ALLenvs_common_BF50 <- bind_rows(
  cangenes_sstmean_common_BF50,
  cangenes_sstrange_common_BF50,
  cangenes_sstmax_common_BF50,
  cangenes_sstmin_common_BF50,
  cangenes_dissox_common_BF50,
  cangenes_ph_common_BF50
)

write_tsv(cangenes_ALLenvs_common_BF50, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/ALLenvs_candidate_genes_common_BF50.tsv")

# count unique genes (genes associated with more than one env are only counted once)
cangenes_ALLenvs_common_BF50$Dbxref %>% unique() %>% length()
# 2222 unique genes


#make summary tables for candidate genes
num_common_candidate_genes <- c(nrow(cangenes_sstmean_common), nrow(cangenes_sstrange_common), nrow(cangenes_sstmax_common), nrow(cangenes_sstmin_common), nrow(cangenes_dissox_common), nrow(cangenes_ph_common))
avg_BF_common <- c(mean(cangenes_sstmean_common$BF), mean(cangenes_sstrange_common$BF), mean(cangenes_sstmax_common$BF), mean(cangenes_sstmin_common$BF), mean(cangenes_dissox_common$BF), mean(cangenes_ph_common$BF))
common_cangenes_sum <- tibble(env_var, num_common_candidate_genes, avg_BF_common)

write_tsv(common_cangenes_sum, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/common_candidate_genes_summary_by_var.tsv")


num_common_candidate_genes_BF50 <- c(nrow(cangenes_sstmean_common_BF50), nrow(cangenes_sstrange_common_BF50), nrow(cangenes_sstmax_common_BF50), nrow(cangenes_sstmin_common_BF50), nrow(cangenes_dissox_common_BF50), nrow(cangenes_ph_common_BF50))
avg_BF_common_BF50 <- c(mean(cangenes_sstmean_common_BF50$BF), mean(cangenes_sstrange_common_BF50$BF), mean(cangenes_sstmax_common_BF50$BF), mean(cangenes_sstmin_common_BF50$BF), mean(cangenes_dissox_common_BF50$BF), mean(cangenes_ph_common_BF50$BF))
common_cangenes_BF50_sum <- tibble(env_var, num_common_candidate_genes_BF50, avg_BF_common_BF50)

write_tsv(common_cangenes_BF50_sum, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/common_candidate_genes_BF50_summary_by_var.tsv")



# Visualize overlap in genes among environmental variables
library(ggvenn)

# Temp variables only (ggvenn can only visualize 4 variables at a time)
cgene_lists_temp <- list(
  SST_Mean = unique(cangenes_sstmean_common_BF50$Dbxref),
  SST_Range = unique(cangenes_sstrange_common_BF50$Dbxref),
  SST_Max = unique(cangenes_sstmax_common_BF50$Dbxref),
  SST_Min = unique(cangenes_sstmin_common_BF50$Dbxref)
  #  DO = unique(cangenes_dissox_common_BF50$Dbxref),
  #  pH = unique(cangenes_ph_common_BF50$Dbxref)
)

# Plot the Venn diagram
cgene_venn_temp <- ggvenn(cgene_lists_temp)

ggsave(filename = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/common_cangenes_BF50_venn_temp.png", plot = cgene_venn_temp, width = 10, height = 10, units = "in")


# SST Mean, DO, and pH
cgene_lists_temp_do_ph <- list(
  SST_Mean = unique(cangenes_sstmean_common_BF50$Dbxref),
#  SST_Range = unique(cangenes_sstrange_common_BF50$Dbxref),
  DO = unique(cangenes_dissox_common_BF50$Dbxref),
  pH = unique(cangenes_ph_common_BF50$Dbxref)
)

venn_colors <- c("yellow", "blue", "green")

# Plot the Venn diagram
cgene_venn1 <- ggvenn(cgene_lists_temp_do_ph, fill_color = venn_colors)

ggsave(filename = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/common_cangenes_BF50_venn_temp-do-ph.png", plot = cgene_venn1, width = 10, height = 10, units = "in")


# SST Min, SST Max, DO, and pH
cgene_lists_max_min_do_ph <- list(
  SST_Min = unique(cangenes_sstmin_common_BF50$Dbxref),
  SST_Max = unique(cangenes_sstmax_common_BF50$Dbxref),
  DO = unique(cangenes_dissox_common_BF50$Dbxref),
  pH = unique(cangenes_ph_common_BF50$Dbxref)
)

# Plot the Venn diagram
cgene_venn2 <- ggvenn(cgene_lists_max_min_do_ph)

ggsave(filename = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/common_cangenes_BF50_venn_max-min-do-ph.png", plot = cgene_venn2, width = 10, height = 10, units = "in")


# All variable simlutaneously

cgene_lists_all <- list(
  SST_Mean = unique(cangenes_sstmean_common_BF50$Dbxref),
  SST_Range = unique(cangenes_sstrange_common_BF50$Dbxref),
  SST_Max = unique(cangenes_sstmax_common_BF50$Dbxref),
  SST_Min = unique(cangenes_sstmin_common_BF50$Dbxref),
  DO = unique(cangenes_dissox_common_BF50$Dbxref),
  pH = unique(cangenes_ph_common_BF50$Dbxref)
)

# Convert gene lists into a binary presence-absence matrix
all_genes <- unique(sort(unlist(cgene_lists_all)))
gene_matrix <- data.frame(
  Dbxref = all_genes,
  sapply(cgene_lists_all, function(x) as.integer(all_genes %in% x))
)

library(UpSetR)

# Plot the UpSet diagram
png(filename = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/common_cangenes_BF50_overlap_plot_all.png", width = 10, height = 10, units = "in", res = 300)

upset(gene_matrix, sets = names(cgene_lists_all), order.by = "freq")

dev.off()



# Create new lists with only genes unique to each environmental variable

# create list object
cgene_lists_unique <- list()

# Loop over each variable and subtract genes that appear in any of the other sets
for (var in names(cgene_lists_all)) {
  # Get genes that are not in any other environmental variable
  other_genes <- unlist(cgene_lists_all[names(cgene_lists_all) != var])
  unique_genes <- setdiff(cgene_lists_all[[var]], other_genes)
  cgene_lists_unique[[var]] <- unique_genes
}


# save unique gene lists as table

max_length <- max(sapply(cgene_lists_unique, length)) # calculate max length of lists

# Create a data frame by padding shorter lists with NA
unique_gene_table <- data.frame(
  lapply(cgene_lists_unique, function(x) {
    length(x) <- max_length  # Pad each list with NA to match the longest column
    return(x)
  })
)

# Set column names to be the environmental variables
colnames(unique_gene_table) <- names(cgene_lists_unique)


# filter cangenes databases for only unique genes using the unique_gene_table just created
cangenes_sstmean_common_BF50_uniq <- cangenes_sstmean_common_BF50 %>%
  filter(Dbxref %in% unique_gene_table$SST_Mean)
cangenes_sstrange_common_BF50_uniq <- cangenes_sstrange_common_BF50 %>%
  filter(Dbxref %in% unique_gene_table$SST_Range)
cangenes_sstmax_common_BF50_uniq <- cangenes_sstmax_common_BF50 %>%
  filter(Dbxref %in% unique_gene_table$SST_Max)
cangenes_sstmin_common_BF50_uniq <- cangenes_sstmin_common_BF50 %>%
  filter(Dbxref %in% unique_gene_table$SST_Min)
cangenes_dissox_common_BF50_uniq <- cangenes_dissox_common_BF50 %>%
  filter(Dbxref %in% unique_gene_table$DO)
cangenes_ph_common_BF50_uniq <- cangenes_ph_common_BF50 %>%
  filter(Dbxref %in% unique_gene_table$pH)


#write lists of candidate genes to files
write_tsv(cangenes_sstmean_common_BF50_uniq, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/sstmean_candidate_genes_common_BF50_uniq.tsv")
write_tsv(cangenes_sstrange_common_BF50_uniq, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/sstrange_candidate_genes_common_BF50_uniq.tsv")
write_tsv(cangenes_sstmax_common_BF50_uniq, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/sstmax_candidate_genes_common_BF50_uniq.tsv")
write_tsv(cangenes_sstmin_common_BF50_uniq, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/sstmin_candidate_genes_common_BF50_uniq.tsv")
write_tsv(cangenes_dissox_common_BF50_uniq, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/dissox_candidate_genes_common_BF50_uniq.tsv")
write_tsv(cangenes_ph_common_BF50_uniq, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/ph_candidate_genes_common_BF50_uniq.tsv")



#make summary tables for candidate genes
num_common_candidate_genes_BF50_uniq <- c(nrow(cangenes_sstmean_common_BF50_uniq), nrow(cangenes_sstrange_common_BF50_uniq), nrow(cangenes_sstmax_common_BF50_uniq), nrow(cangenes_sstmin_common_BF50_uniq), nrow(cangenes_dissox_common_BF50_uniq), nrow(cangenes_ph_common_BF50_uniq))
avg_BF_common_BF50_uniq <- c(mean(cangenes_sstmean_common_BF50_uniq$BF), mean(cangenes_sstrange_common_BF50_uniq$BF), mean(cangenes_sstmax_common_BF50_uniq$BF), mean(cangenes_sstmin_common_BF50_uniq$BF), mean(cangenes_dissox_common_BF50_uniq$BF), mean(cangenes_ph_common_BF50_uniq$BF))
common_cangenes_BF50_uniq_sum <- tibble(env_var, num_common_candidate_genes_BF50_uniq, avg_BF_common_BF50_uniq) %>% arrange(desc(num_common_candidate_genes_BF50_uniq))

write_tsv(common_cangenes_BF50_uniq_sum, file = "pipeline_outputs/bayepass/aux_model_GEA/analysis_using_NCBI_annot/common_candidate_genes_BF50_uniq_summary_by_var.tsv")



### mtDNA checks ###

# Check how many mtDNA loci were included in the analysis:
BFs_ALL %>%
  filter(contig == "mtDNA")

# 6 mtDNA loci were included in the analysis: pos 13096, 13135, 13434, 13481, 13576, 16545



# Check how many mtDNA loci were identified as candidate loci:
bind_rows(
  dissox = canloci_dissox,
  ph = canloci_ph,
  sstmax = canloci_sstmax,
  sstmean = canloci_sstmean,
  sstmin = canloci_sstmin,
  sstrange = canloci_sstrange,
  .id = "environment"
) %>%
  filter(contig == "mtDNA", BF >= 50) %>%
  select(environment, contig, pos, BF)

# 1 mtDNA locus was identified as an outlier

# This mtDNA outlier SNP was dropped during mapping of candidate snps to genes because the annotation gff does not include the  mitochondrial genome.