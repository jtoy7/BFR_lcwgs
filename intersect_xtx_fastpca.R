### Recreating the intersection of the XTX and FastPCA results using the NCBI EGAP annotation for BFR
### Created 2026-12-01

library(tidyverse)
setwd("/hb/groups/bernardi_lab/jason/lcwgs/BFR")

# Load original XtX outliers
xtx <- read_tsv("./results/baypass/xtx_outlier_table.txt") %>%
  filter(contig != "mtDNA") %>%
  unite(contig, pos, col = location, remove = FALSE)

str(xtx)
# 120,337 XtX nuclear outliers


# Load and combine FastPCA outliers across PCs
fpca1 <- read_tsv("./results/pca/no_MIBC_04/fastpca_outlier_loci_pc1", col_names = TRUE) %>% mutate(pc = 1)
fpca2 <- read_tsv("./results/pca/no_MIBC_04/fastpca_outlier_loci_pc2", col_names = TRUE) %>% mutate(pc = 2)
fpca3 <- read_tsv("./results/pca/no_MIBC_04/fastpca_outlier_loci_pc3", col_names = TRUE) %>% mutate(pc = 3)
fpca4 <- read_tsv("./results/pca/no_MIBC_04/fastpca_outlier_loci_pc4", col_names = TRUE) %>% mutate(pc = 4)

# combine dataframes
fpca_all <- rbind(fpca1, fpca2, fpca3, fpca4) %>%
            select(chr, pos, major, minor, pc) %>%
            rename(contig = chr) %>% 
            filter(contig != "mtDNA") %>%
            arrange(contig, pos) %>% 
            unite(contig, pos, col = location, remove = FALSE)

str(fpca_all)

nrow(fpca_all)
# 34,572 entries

n_distinct(fpca_all$location)
# 34,565 unique loci


# Identify unique overlapping SNPs, independent of annotation
xtx_fpca_common <- xtx %>%
  semi_join(fpca_all, by = "location")

nrow(xtx_fpca_common)
# 24,191 entries

# write common snps to file
write_tsv(
  xtx_fpca_common,
  "./results/2026/xtx_fpca_common_outlier_snps_nuclear.tsv"
)

# Create additional list of common snps with XtXst >= 60
xtx_fpca_common_60 <- xtx_fpca_common %>% filter(XtXst >= 60)

nrow(xtx_fpca_common_60)
# 498 entries

# write common snps with XtXst >= 60 to file
write_tsv(
  xtx_fpca_common_60,
  "./results/2026/xtx_fpca_common_outlier_snps_nuclear_XtXst60.tsv"
)



# load gff file for NCBI EGAP annotation
gff_genes <- read_tsv("./reference/ncbi_annotation/GCF_029030835.1_ASM2903083v1_genomic_genes.gff", col_names = FALSE)

# Ensure proper column names for the GFF file
colnames(gff_genes) <- c("seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes")

head(gff_genes)
head(xtx_fpca_common)


# Load contig map (original contig names to RefSeq names)
contig_map <- read_tsv("./reference/ncbi_annotation/contig_map.txt", col_names = c("contig", "seqid"))

str(contig_map)


# Add RefSeq contig names to the SNP data for merging with GFF
xtx_fpca_common_refseq <- xtx_fpca_common %>%
  left_join(contig_map, by = "contig")

str(xtx_fpca_common_refseq)


# Merge SNPs with gene data, based on contig and position criteria and accounting for gene strand
# Simultaneously classify SNP types
snps_mapped <- xtx_fpca_common_refseq %>%
  left_join(gff_genes, by = c("seqid"), relationship = "many-to-many") %>%
  mutate(
    snp_type = case_when(
      pos >= start & pos <= end ~ "inside",
      strand == "+" &
        pos >= start - 200 & pos < start ~ "upstream",
      strand == "-" &
        pos > end & pos <= end + 200 ~ "upstream",
      TRUE ~ "not_in_gene"
    ),
    gene_length = end - start + 1
  ) %>%
  filter(snp_type != "not_in_gene")

str(snps_mapped)

# 16,592 candidate SNP to gene mappings

# Create function to split key-value pairs into a named list
parse_attributes <- function(attr_string) {
  attr_list <- str_split(attr_string, ";")[[1]]  # Split by semicolon
  attr_pairs <- str_split(attr_list, "=", n = 2, simplify = TRUE)  # Split by =
  set_names(attr_pairs[, 2], attr_pairs[, 1])  # Create named vector (key = column name, value = content)
}

# Apply function to each row and convert to a data frame
snps_mapped_parsed <- snps_mapped %>%
  mutate(parsed = map(attributes, parse_attributes)) %>%  # Parse each attributes column into a named list stored in a new column called "parsed". Must use map() because our custom function is not vectorized (expects only a single string, not a vector of strings)
  unnest_wider(parsed) %>%  # Expand "parsed" list column into separate columns
  dplyr::select(contig, seqid, pos, snp_type, Name, description, gene_length, everything())

# Count number of SNPs inside vs. upstream of genes
snps_mapped_parsed %>% count(snp_type)

# 16,592 SNP to gene mappings (16,368 inside & 224 upstream)


# Write the mapped SNP table to a file
write_tsv(snps_mapped_parsed, "./results/2026/xtx_fpca_common_outlier_snps_mapped_to_ncbi_annot_genes.tsv")


# Retain only the highest-XtX SNP for each gene to get list of unique candidate genes
snps_mapped_parsed_uniq <- snps_mapped_parsed %>%
  arrange(Dbxref, desc(XtXst)) %>%
  distinct(Dbxref, .keep_all = TRUE)

# Count number of genes with SNPs inside vs. upstream of genes
snps_mapped_parsed_uniq %>% 
  count(snp_type) %>% 
  mutate(percent = 100 * n / sum(n))

## 6,642 SNPs mapped to genes or 200 bp upstream of genes (6,477 inside & 165 upstream)


# Count genes with at least one intragenic SNP, irrespective of which SNP had the highest XtX
snps_mapped_parsed %>%
  group_by(Dbxref) %>%
  summarise(
    has_inside = any(snp_type == "inside"),
    has_upstream = any(snp_type == "upstream"),
    .groups = "drop"
  ) %>%
  summarise(
    total_genes = n(),
    genes_with_inside = sum(has_inside),
    genes_only_upstream = sum(!has_inside & has_upstream),
    genes_only_inside = sum(has_inside & !has_upstream),
    genes_with_both = sum(has_inside & has_upstream),
    pct_with_inside = 100 * mean(has_inside)
  )

# total_genes genes_with_inside genes_only_upstream genes_only_inside genes_with_both pct_with_inside
# <int>             <int>               <int>             <int>           <int>           <dbl>
#  6642              6513                 129              6422              91            98.1


# Write the deduplicated mapped SNP table to a file
write_tsv(snps_mapped_parsed_uniq, "./results/2026/xtx_fpca_common_outlier_snps_mapped_to_ncbi_annot_genes_uniq.tsv")

# Write a version of the deduplicated mapped SNP table that is sorted by XtXst to a file
snps_mapped_parsed_uniq_XtXst_sorted <- snps_mapped_parsed_uniq %>% arrange(desc(XtXst))
write_tsv(snps_mapped_parsed_uniq_XtXst_sorted, "./results/2026/xtx_fpca_common_outlier_snps_mapped_to_ncbi_annot_genes_uniq_XtXst_sorted.tsv")

# Write a list of unique candidate genes to a file
uniq_gene_list <- snps_mapped_parsed_uniq$Name
write(uniq_gene_list, file = "./results/2026/uniq_candidate_genes_ncbi_annot.txt", sep = "\n")

# Write two-column table of candidate gene lengths to a file
gene_len_table <- snps_mapped_parsed_uniq %>% dplyr::select(Name, gene_length)
write_tsv(gene_len_table, "./results/2026/uniq_candidate_genes_ncbi_annot_with_lengths.tsv")



# Write files filtered for Xtx >= 60
snps_mapped_parsed_uniq_XtXst_sorted_60 <- snps_mapped_parsed_uniq_XtXst_sorted %>%
  filter(XtXst >= 60)
write_tsv(snps_mapped_parsed_uniq_XtXst_sorted_60, "./results/2026/xtx_fpca_common_outlier_snps_mapped_to_ncbi_annot_genes_uniq_XtXst_sorted_XtXst60.tsv")

# Count number of SNPs inside vs. upstream of genes
snps_mapped_parsed_uniq_XtXst_sorted_60 %>% count(snp_type)
# 274 SNPs mapped to genes or 200 bp upstream of genes (270 inside & 4 upstream)

# Count genes with at least one intragenic SNP, irrespective of which SNP had the highest XtX
snps_mapped_parsed %>%
  filter(XtXst >= 60) %>%
  group_by(Dbxref) %>%
  summarise(
    has_inside = any(snp_type == "inside"),
    has_upstream = any(snp_type == "upstream"),
    .groups = "drop"
  ) %>%
  summarise(
    total_genes = n(),
    genes_with_inside = sum(has_inside),
    genes_only_upstream = sum(!has_inside & has_upstream),
    genes_only_inside = sum(has_inside & !has_upstream),
    genes_with_both = sum(has_inside & has_upstream),
    pct_with_inside = 100 * mean(has_inside)
  )

# A tibble: 1 × 6
#  total_genes genes_with_inside genes_only_upstream genes_only_inside genes_with_both pct_with_inside
#        <int>             <int>               <int>             <int>           <int>           <dbl>
#          274               270                   4               270               0            98.5


uniq_gene_list_60 <- snps_mapped_parsed_uniq_XtXst_sorted_60$Name
write(uniq_gene_list_60, file = "./results/2026/uniq_candidate_genes_ncbi_annot_XtXst60.txt", sep = "\n")

# write two-column table of gene symbols and NCBI GeneIDs for downstream KEGG analysis
gene_id_table <- snps_mapped_parsed_uniq_XtXst_sorted_60 %>% 
  select(Name, Dbxref) %>%
  mutate(Dbxref = str_remove(Dbxref, "GeneID:"))
write_tsv(gene_id_table, "./results/2026/top_candidate_genes_XtXst60_SYMBOL-GENEID.tsv", col_names = FALSE)



### A few additional investigations of candidate snp to gene mapping

# Check for SNPs mapping to more than one gene
# ...before thinning to one SNP per gene
snps_mapped_parsed %>%
  group_by(seqid, pos) %>%
  summarise(
    n_genes = n_distinct(Dbxref),
    .groups = "drop"
    ) %>%
  filter(n_genes > 1)

# A tibble: 680 × 3
   seqid               pos n_genes
   <chr>             <dbl>   <int>
 1 NW_027210600.1  9602954       2
 2 NW_027210600.1  9614722       2
 3 NW_027210600.1  9621431       2
 4 NW_027210600.1 10571634       2
 5 NW_027210600.1 12086062       2
 6 NW_027210601.1   868778       2
 7 NW_027210601.1   891223       2
 8 NW_027210601.1   907190       2
 9 NW_027210601.1   908672       2
10 NW_027210601.1   909889       2
# ℹ 670 more rows

# Before thinning to one SNP per gene, there are 680 SNPs that map to more than one gene

# ...after thinning to one SNP per gene
snps_mapped_parsed_uniq %>%
  group_by(seqid, pos) %>%
  summarise(
    n_genes = n_distinct(Dbxref),
    .groups = "drop"
    ) %>%
  filter(n_genes > 1)

# A tibble: 122 × 3
   seqid               pos n_genes
   <chr>             <dbl>   <int>
 1 NW_027210600.1  9614722       2
 2 NW_027210601.1  7177534       2
 3 NW_027210601.1  8011300       2
 4 NW_027210601.1 11740491       2
 5 NW_027210602.1  3343976       2
 6 NW_027210602.1  5159906       2
 7 NW_027210603.1  1987578       2
 8 NW_027210603.1  4568346       2
 9 NW_027210603.1  5776398       2
10 NW_027210604.1  3093384       2
# ℹ 112 more rows

# After thinning to one SNP per gene, there are 122 SNPs that map to more than one gene


# Check the position of these mulitply mapping SNPs in each associated gene
snps_mapped_parsed_uniq %>%
  group_by(seqid, pos) %>%
  filter(n_distinct(Dbxref) > 1) %>%
  summarise(
    n_genes = n_distinct(Dbxref),
    mapping_types = paste(
      sort(unique(snp_type)),
      collapse = " + "
      ),
    .groups = "drop"
    ) %>%
  count(n_genes, mapping_types)

# A tibble: 5 × 3
  n_genes mapping_types         n
    <int> <chr>             <int>
1       2 inside              106
2       2 inside + upstream    12
3       2 upstream              2
4       3 inside                1
5       3 inside + upstream     1

# After thinning to one SNP per gene, most of the 122 multiply mapping SNPs are intragenic in both genes


# Check how many of these overlap genes are protein coding
snps_mapped_parsed_uniq %>%
  group_by(seqid, pos) %>%
  filter(n_distinct(Dbxref) > 1) %>%
  summarise(
    n_genes = n_distinct(Dbxref),
    biotypes = paste(sort(gene_biotype), collapse = " + "),
    .groups = "drop"
    ) %>%
  count(n_genes, biotypes, sort = TRUE)

# A tibble: 7 × 3
  n_genes biotypes                                             n
    <int> <chr>                                            <int>
1       2 protein_coding + protein_coding                     83
2       2 lncRNA + protein_coding                             34
3       2 lncRNA + tRNA                                        1
4       2 protein_coding + snoRNA                              1
5       2 protein_coding + tRNA                                1
6       3 protein_coding + protein_coding + protein_coding     1
7       3 protein_coding + protein_coding + tRNA               1

# The vast majority are overlaps between two protein coding genes, and almost all the rest are overlaps between a protein coding gene and an lncRNA


# Check which multiply mapping SNPs, and how many, are represented in the list of top 50 candidate genes
snps_mapped_parsed_uniq %>%
  #filter(gene_biotype == "protein_coding") %>%
  arrange(desc(XtXst)) %>%
  slice_head(n = 51) %>% 
  group_by(seqid, pos) %>%
  filter(n_distinct(Dbxref) > 1) %>%
  arrange(desc(XtXst)) %>%
  select(Name, Dbxref, seqid, pos, XtXst, strand, start, end, snp_type)

# A tibble: 6 × 9
# Groups:   seqid, pos [3]
  Name         Dbxref           seqid              pos XtXst strand   start     end snp_type
  <chr>        <chr>            <chr>            <dbl> <dbl> <chr>    <dbl>   <dbl> <chr>   
1 tln1         GeneID:138637122 NW_027211032.1  101465  90.3 -        54753  147390 inside  
2 LOC138637126 GeneID:138637126 NW_027211032.1  101465  90.3 +         5610  127392 inside  
3 erbb2        GeneID:138616989 NW_027210610.1 4002572  76.3 +      3988176 4013651 inside  
4 LOC138617029 GeneID:138617029 NW_027210610.1 4002572  76.3 -      3951876 4198893 inside  
5 dock1        GeneID:138629424 NW_027210714.1  542736  75.2 +       461781  635134 inside  
6 LOC138629430 GeneID:138629430 NW_027210714.1  542736  75.2 -       536286  566191 inside 

# Three SNPs are represented by two genes each in the list of top 50 genes
# In all cases, there is one assigned gene symbol and one unassigned gene
# In all cases, the SNP maps inside both assigned genes and genes are on opposite strands


# Check which multiply mapping SNPs, and how many, are represented in the list of top 274 candidate genes (XtX >= 60)
snps_mapped_parsed_uniq %>%
  #filter(gene_biotype == "protein_coding") %>%
  arrange(desc(XtXst)) %>%
  filter(XtXst >= 60) %>% 
  group_by(seqid, pos) %>%
  filter(n_distinct(Dbxref) > 1) %>%
  arrange(desc(XtXst)) %>%
  select(Name, Dbxref, seqid, pos, XtXst, strand, start, end, snp_type) %>% 
  print(n = 30)

# A tibble: 26 × 9
# Groups:   seqid, pos [13]
   Name         Dbxref           seqid              pos XtXst strand   start     end snp_type
   <chr>        <chr>            <chr>            <dbl> <dbl> <chr>    <dbl>   <dbl> <chr>   
 1 tln1         GeneID:138637122 NW_027211032.1  101465  90.3 -        54753  147390 inside  
 2 LOC138637126 GeneID:138637126 NW_027211032.1  101465  90.3 +         5610  127392 inside  
 3 erbb2        GeneID:138616989 NW_027210610.1 4002572  76.3 +      3988176 4013651 inside  
 4 LOC138617029 GeneID:138617029 NW_027210610.1 4002572  76.3 -      3951876 4198893 inside  
 5 dock1        GeneID:138629424 NW_027210714.1  542736  75.2 +       461781  635134 inside  
 6 LOC138629430 GeneID:138629430 NW_027210714.1  542736  75.2 -       536286  566191 inside  
 7 syngap1b     GeneID:138630594 NW_027210736.1  315779  71.2 +       220744  349854 inside  
 8 LOC138630626 GeneID:138630626 NW_027210736.1  315779  71.2 -       146755  350162 inside  
 9 cog5         GeneID:138633807 NW_027210836.1   67639  70.7 -        10462   88808 inside  
10 gpr22a       GeneID:138633810 NW_027210836.1   67639  70.7 +        66575   72772 inside  
11 arel1        GeneID:138632737 NW_027210792.1  435914  68.4 +       436088  447912 upstream
12 fcf1         GeneID:138632739 NW_027210792.1  435914  68.4 -       434047  435958 inside  
13 sgo2         GeneID:138634244 NW_027210854.1   56568  64.9 +        51040   57180 inside  
14 LOC138634248 GeneID:138634248 NW_027210854.1   56568  64.9 +        44118   64100 inside  
15 upf2         GeneID:138636130 NW_027210954.1  229793  64.7 +       227425  243761 inside  
16 LOC138636131 GeneID:138636131 NW_027210954.1  229793  64.7 -       121023  251453 inside  
17 srrm4        GeneID:138631415 NW_027210755.1  412385  63.3 +       396638  656419 inside  
18 taok3a       GeneID:138631416 NW_027210755.1  412385  63.3 -       382436  458746 inside  
19 LOC138616752 GeneID:138616752 NW_027210610.1 3617604  62.9 +      3604356 3624867 inside  
20 vkorc1       GeneID:138616974 NW_027210610.1 3617604  62.9 +      3616385 3619559 inside  
21 tshz1        GeneID:138620556 NW_027210601.1 8011300  62.5 -      7982930 8013258 inside  
22 LOC138620573 GeneID:138620573 NW_027210601.1 8011300  62.5 +      7837525 8128533 inside  
23 pou6f2       GeneID:138619707 NW_027210620.1 1293057  61.5 +      1267281 1334128 inside  
24 LOC138619713 GeneID:138619713 NW_027210620.1 1293057  61.5 +      1228488 1387284 inside  
25 catip        GeneID:138636998 NW_027211021.1  134227  60.8 +       130338  134621 inside  
26 casp8        GeneID:138637007 NW_027211021.1  134227  60.8 +       126699  141256 inside 

# 13 SNPs map to two genes each, so the top 274 genes are represented by 261 unique SNPs
# Only one of these genes has a "upstream" mapping (arel1)
# Four SNPs map to two overlapping genes on the same strand. In each case but one, there is one gene with an assigned symbol and one unnamed gene.

