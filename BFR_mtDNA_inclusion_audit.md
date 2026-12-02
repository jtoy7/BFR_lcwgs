# Evaluation of mitochondrial DNA inclusion in the *Brachyistius frenatus* lcWGS population genomics pipeline

**Audit date:** 2026-11-30

## Background and objective

Reads were aligned to a combined nuclear and mitochondrial reference (`BFR_ref_nuc_mt_final_v2.fasta`). The mitochondrial scaffold is named `mtDNA` and is 16,545 bp long. Inspection of the original analysis notebooks revealed no explicit exclusion of this scaffold before SNP calling or SFS estimation. The maximum-depth filters nevertheless removed most mitochondrial positions.

The objective of this audit was to determine how many mitochondrial loci survived each stage, quantify their direct influence on genome-wide diversity and differentiation estimates, and establish whether mitochondrial loci entered the selection scan and GEA candidate sets.

Mitochondrial loci should be treated separately from diploid nuclear loci because their inheritance, effective ploidy and linkage differ. The original ANGSD and PCAngsd workflow used diploid genotype likelihoods, and BayPass allele counts were approximated using `round(knownEM * nInd * 2)`. These assumptions are inappropriate for interpreting the mitochondrial loci themselves as nuclear markers.

Keeping the mitochondrial sequence in the mapping reference is not the issue. In fact, inclusion of the mtDNA sequence helps with proper sequence alignment. But exclusion is recommended before downstream analyses. Remapping should not be necessary.


## Summary of findings

| Dataset or analysis | Original total loci | mtDNA loci retained | Fraction of original (%) | Direct result after exclusion / status |
| --- | --- | --- | --- | --- |
| Global SNP dataset | 9,020,431 | 10 | 0.00011086 | 9,020,421 nuclear SNPs |
| LD-pruned SNP dataset | 6,711,262 | 6 | 0.00008940 | 6,711,256 nuclear SNPs |
| Final PCAngsd (157 individuals, MAF 0.05) | 3,272,793 | 3 | 0.00009166 | 3,272,790 existing nuclear markers; model not refitted |
| BayPass core / AUX input | 6,711,250 | 6 | 0.00008940 | 6,711,244 existing nuclear markers; model not refitted |
| Population SFS / theta estimation | 565.5–573.6 million per population | 247–380 | 0.00004313–0.00006630 | Direct diversity contribution removed |
| Pairwise FST | Varies | 2–6 per comparison | Not calculated | Nuclear-only aggregation calculated |
| XtX outliers | Not recalculated here | 2 | — | Exclude from standalone candidate set |
| FastPCA outliers | 34,573 reported across PCs | 1 | — | Exclude from standalone candidate set |
| Raw XtX–FastPCA overlap | Not recalculated here | 1 by matching coordinates | — | Exclude from counts |
| Annotated overlapping SNPs / unique candidate genes | Not recalculated here | 0 explicit mtDNA matches | — | Excluded during SNP-to-gene mapping; no mtDNA sequence in annotation file|
| Standalone GEA candidates | Not assessed | None | — | Check BF ≥ 50 dB before annotation |

The mitochondrial contribution to the SNP-based datasets is approximately one marker per million. The results below establish negligible direct effects on the diversity and FST summaries. Effects on fitted genome-wide model parameters remain untested, and GEA candidate status remains to be checked. Nuclear-only marker counts above are arithmetic exclusions from existing lists, not outputs from refitted analyses.

## 1. SNP calling and LD pruning

Run from the `/hb/groups/bernardi_lab/jason/lcwgs/BFR/` directory on hummingbird/elkhorn.

The original ANGSD SNP call used `-minInd 79`, `-setMinDepth 316`, `-setMaxDepth 2294`, `-SNP_pval 1e-6`, and `-minMaf 0.01`, with a combined reference.

### Global SNP dataset

```bash
zcat results/gl_calling/ALL_maxd_1sd.mafs.gz | \
    awk '$1 == "mtDNA"' | wc -l
```

```
10
```

Only 10 of the 9,020,431 filtered SNPs were mitochondrial.

### LD-pruned SNP dataset

```bash
awk '$1 == "mtDNA"' \
    results/ngsld/ALL_maxd_1sd_LDpruned_snps.list | wc -l   # count number of mtDNA snps remaining

grep -x "mtDNA" results/ngsld/ALL_maxd_1sd_LDpruned_snps.chrs   # check chromosome list
```

```
6
mtDNA
```

Six mitochondrial SNPs remained after LD pruning and `mtDNA` was present in the scaffold list used for downstream analyses.

## 2. PCAngsd population structure and marker retention

The final PCAngsd analysis removed individual `MIBC_04` and retained 3,272,793 SNPs after filtering at MAF 0.05 (157 individuals). The saved `.sites` file identifies which of the original LD-pruned SNPs passed PCAngsd's internal filtering.

```bash
paste \
    results/ngsld/ALL_maxd_1sd_LDpruned_snps.list \
    results/pca/no_MIBC_04/PCAngsd_LDpruned_covmat_no_MIBC_04.sites | \
awk '$1 == "mtDNA" && $NF == 1'
```

```
mtDNA   13481   G   A   1
mtDNA   13576   C   T   1
mtDNA   16545   G   A   1
```

```bash
paste \
    results/ngsld/ALL_maxd_1sd_LDpruned_snps.list \
    results/pca/no_MIBC_04/PCAngsd_LDpruned_covmat_no_MIBC_04.sites | \
awk '$1 == "mtDNA" && $NF == 1' | wc -l
```

```
3
```

Note: the `paste` operation assumes identical row order in the SNP list and PCAngsd site mask, as in the original selection-scan workflow.

**Interpretation:** only three mitochondrial SNPs were included in the final PCAngsd analysis. Their direct representation is extremely small, and appreciable effects on the broad PCA, admixture and tree patterns are not expected. This is an inference based on marker representation, not an empirical comparison of refitted models. Effects on subtle PCs or weakly supported branches cannot be ruled out solely from the counts.

## 3. Population SFS and diversity statistics

### Mitochondrial sites retained in scaffold-level theta output

From the directory containing the `*.thetas_scaffold.pestPG` files:

```bash
grep "mtDNA" *.thetas_scaffold.pestPG
```

| #(indexStart,indexStop)(firstPos_withData,lastPos_withData)(WinStart,WinStop) | Chr   | WinCenter | tW       | tP       | tF       | tH       | tL       | Tajima   | fuf      | fud      | fayh     | zeng     | nSites |
|-------------------------------------------------------------------------------|-------|-----------|----------|----------|----------|----------|----------|----------|----------|----------|----------|----------|--------|
| SAAK.thetas_scaffold.pestPG:(0,374)(12978,16545)(0,16545)                     | mtDNA | 8272      | 0.262541 | 0.507666 | 0.026068 | 0.690705 | 0.599185 | 1.47947  | 0.914826 | 0.53317  | -0.36033 | 0.56264  | 374    |
| SIAK.thetas_scaffold.pestPG:(0,341)(12979,16545)(0,16545)                     | mtDNA | 8272      | 0.264294 | 0.52022  | 0.018964 | 0.591744 | 0.555982 | 1.538694 | 0.948777 | 0.551194 | -0.14017 | 0.485511 | 341    |
| MIBC.thetas_scaffold.pestPG:(0,301)(12970,16545)(0,16545)                     | mtDNA | 8272      | 0.836784 | 0.979195 | 0.313161 | 0.613545 | 0.79637  | 0.413268 | 0.658693 | 0.622759 | 0.303178 | -0.03085 | 301    |
| PSWA.thetas_scaffold.pestPG:(0,281)(12970,16545)(0,16545)                     | mtDNA | 8272      | 1.084799 | 1.494831 | 0.017764 | 3.571931 | 2.533381 | 0.990288 | 1.246863 | 1.088307 | -1.38794 | 0.907561 | 281    |
| BBCA.thetas_scaffold.pestPG:(0,309)(12970,16545)(0,16545)                     | mtDNA | 8272      | 1.113787 | 1.282173 | 0.309148 | 5.106339 | 3.194256 | 0.398976 | 0.808001 | 0.807733 | -2.49889 | 1.276969 | 309    |
| PGCA.thetas_scaffold.pestPG:(0,326)(12987,16545)(0,16545)                     | mtDNA | 8272      | 1.310159 | 1.529611 | 1.460715 | 0.654423 | 1.092017 | 0.461356 | 0.051634 | -0.13686 | 0.497611 | -0.11778 | 326    |
| CBCA.thetas_scaffold.pestPG:(0,333)(12978,16545)(0,16545)                     | mtDNA | 8272      | 0.963035 | 1.474712 | 0.624199 | 0.899664 | 1.187188 | 1.345725 | 0.772596 | 0.371057 | 0.424626 | 0.153905 | 333    |
| BSCA.thetas_scaffold.pestPG:(0,338)(12970,16545)(0,16545)                     | mtDNA | 8272      | 1.241164 | 1.817251 | 0.650331 | 1.011612 | 1.414431 | 1.26081  | 0.905213 | 0.555278 | 0.479942 | 0.097667 | 338    |
| SBCA.thetas_scaffold.pestPG:(0,247)(12970,16545)(0,16545)                     | mtDNA | 8272      | 0.696837 | 0.787256 | 0.594016 | 0.568161 | 0.677708 | 0.297226 | 0.212984 | 0.135892 | 0.210531 | -0.0167  | 247    |
| SDCA.thetas_scaffold.pestPG:(0,380)(12970,16545)(0,16545)                     | mtDNA | 8272      | 1.976472 | 1.717255 | 0.683936 | 2.329229 | 2.023242 | -0.3967  | 0.590029 | 0.903887 | -0.24192 | 0.017998 | 380    |

<br>

Between 247 and 380 mitochondrial SNPs were initially included in the SFS model.

The `mtDNA` scaffold appeared in all ten populations, so it passed the original common-scaffold filter. The following table extracts `tW`, `tP`, `Tajima` and `nSites` from the mitochondrial rows of the output. `tW` and `tP` are scaffold sums, not per-site means. Mitochondrial values were estimated under the original diploid model.

| Population | mtDNA nSites | mtDNA tW | mtDNA tP | mtDNA Tajima D |
| --- | --- | --- | --- | --- |
| SAAK | 374 | 0.262541 | 0.507666 | 1.479470 |
| SIAK | 341 | 0.264294 | 0.520220 | 1.538694 |
| MIBC | 301 | 0.836784 | 0.979195 | 0.413268 |
| PSWA | 281 | 1.084799 | 1.494831 | 0.990288 |
| BBCA | 309 | 1.113787 | 1.282173 | 0.398976 |
| PGCA | 326 | 1.310159 | 1.529611 | 0.461356 |
| CBCA | 333 | 0.963035 | 1.474712 | 1.345725 |
| BSCA | 338 | 1.241164 | 1.817251 | 1.260810 |
| SBCA | 247 | 0.696837 | 0.787256 | 0.297226 |
| SDCA | 380 | 1.976472 | 1.717255 | -0.396697 |


### Quantify the proportion of sites represented by mtDNA

```bash
for file in *.thetas_scaffold.pestPG
do
    awk 'NR > 1 {
        total += $NF
        if ($2 == "mtDNA") mt += $NF
    }
    END {
        printf "%s\tTotal: %.0f\tmtDNA: %d\tPercent mtDNA: %.8f%%\n",
        FILENAME, total, mt, 100*mt/total
    }' "$file"
done
```

| Population | Total analyzed sites (all scaffolds) | mtDNA sites | mtDNA (%) |
| --- | --- | --- | --- |
| SAAK | 565530200 | 374 | 0.00006613 |
| SIAK | 571436019 | 341 | 0.00005967 |
| MIBC | 572247929 | 301 | 0.00005260 |
| PSWA | 571423277 | 281 | 0.00004918 |
| BBCA | 572723939 | 309 | 0.00005395 |
| PGCA | 573619020 | 326 | 0.00005683 |
| CBCA | 573583846 | 333 | 0.00005806 |
| BSCA | 573625295 | 338 | 0.00005892 |
| SBCA | 572696467 | 247 | 0.00004313 |
| SDCA | 573174289 | 380 | 0.00006630 |

**Interpretation:** only 247–380 mitochondrial sites per population passed the filters, representing 0.00004313–0.00006630% of sites in the scaffold-level theta files. These totals provide a proxy for the representation of mitochondrial sites in the SFS. The SFS prior was estimated genome-wide and was not re-estimated after excluding mtDNA. Because ANGSD uses the SFS as an empirical prior for per-site theta estimation (Korneliussen et al., 2013), an indirect effect on nuclear theta estimates is possible but expected to be very small.


### Recalculate diversity excluding mtDNA

The original R workflow restricted the analysis to scaffolds present in all populations, then divided the sum of `tW` and `tP` by the sum of `nSites`. This is equivalent to weighting scaffold-level per-site theta estimates by the number of analyzed sites per scaffold.

```r
# Original summary, including mtDNA
original_theta_sum <- thetas_all_common %>%
  group_by(population) %>%
  summarise(
    avg_W = sum(tW) / sum(nSites),
    avg_pi = sum(tP) / sum(nSites)
  )

# Updated summary, excluding mtDNA
# thetas_all_common has already been restricted to common_scafs.
theta_sum <- thetas_all_common %>%
  filter(Chr != "mtDNA") %>%
  group_by(population) %>%
  summarise(
    avg_W = sum(tW) / sum(nSites),
    avg_pi = sum(tP) / sum(nSites),
    weighted_mean_D = weighted.mean(Tajima, nSites, na.rm = TRUE),
    total_sites = sum(nSites)
  )

write_tsv(theta_sum, "theta_summary_table_excluding_mtDNA.tsv")
```

The weighted mean of scaffold-level Tajima's D is a descriptive average, not equivalent to a pooled genome-wide Tajima's D calculated from summed theta estimates (Tajima, 1989). The common-scaffold filter does not require identical nucleotide positions across populations..

### Full-precision theta comparison

Difference = nuclear-only estimate minus original estimate. These values use the existing theta estimates and common-scaffold set; the difference therefore measures only the direct effect of removing mtDNA, not the effect of refitting the SFS prior.

#### Watterson’s theta (θW)

| Population | Original (with mtDNA) | Excluding mtDNA | Difference |
| --- | --- | --- | --- |
| SAAK | 0.0010075576138517236 | 0.0010075578159383495 | 2.020866E-10 |
| SIAK | 9.252992840091974e-4 | 9.252993736664197e-4 | 8.965722E-11 |
| MIBC | 0.0014106925351067663 | 0.0014106918148294764 | -7.202773E-10 |
| PSWA | 9.081052443390585e-4 | 9.081037924809965e-4 | -1.451858E-9 |
| BBCA | 0.0024292105556822222 | 0.0024292099215671766 | -6.341150E-10 |
| PGCA | 0.003222655579161214 | 0.003222655126627523 | -4.525337E-10 |
| CBCA | 0.0032699588701255145 | 0.003269959089561197 | 2.194357E-10 |
| BSCA | 0.003248148858871887 | 0.003248148609067652 | -2.498042E-10 |
| SBCA | 0.0032794456340411895 | 0.003279445831684235 | 1.976430E-10 |
| SDCA | 0.003361158681681969 | 0.0033611574617129192 | -1.219969E-9 |

#### Nucleotide diversity (θπ)

| Population | Original (with mtDNA) | Excluding mtDNA | Difference |
| --- | --- | --- | --- |
| SAAK | 0.0013502704949175893 | 0.001350270490205467 | -4.712122E-12 |
| SIAK | 0.0012531926293939196 | 0.001253192466852755 | -1.625412E-10 |
| MIBC | 0.001755726053929005 | 0.0017557252662735775 | -7.876554E-10 |
| PSWA | 0.0011360623879523117 | 0.0011360603306275986 | -2.057325E-9 |
| BBCA | 0.0023412885408524596 | 0.0023412875652808894 | -9.755716E-10 |
| PGCA | 0.002591828574479178 | 0.0025918273808337795 | -1.193645E-9 |
| CBCA | 0.0025957331982053677 | 0.0025957321341070296 | -1.064098E-9 |
| BSCA | 0.0025788437954753964 | 0.0025788421469594373 | -1.648516E-9 |
| SBCA | 0.002582124248500686 | 0.002582123987497148 | -2.610035E-10 |
| SDCA | 0.002601144917763082 | 0.002601143646170622 | -1.271592E-9 |

No estimates change at the reported six decimal places. The largest absolute change in θW is approximately 1.45 × 10⁻⁹, and in θπ is approximately 2.06 × 10⁻⁹ (both PSWA). The largest relative changes are approximately 0.000160% and 0.000181%, respectively.


### Updated diversity summary for the manuscript

Theta values below are multiplied by 1,000. D values are as printed in the updated HTML notebook.

| population | avg_W   | avg_pi  | weighted_mean_D |  total_sites             |
|------------|---------|---------|-----------------|--------------------------|
| SAAK       | 0.00101 | 0.00135 | 1.323           |             565,527,516  |
| SIAK       | 0.00093 | 0.00125 | 1.379           |             571,432,558  |
| MIBC       | 0.00141 | 0.00176 | 0.941           |             572,231,768  |
| PSWA       | 0.00091 | 0.00114 | 0.958           |             571,420,477  |
| BBCA       | 0.00243 | 0.00234 | -0.160          |             572,705,128  |
| PGCA       | 0.00322 | 0.00259 | -0.772          |             573,599,903  |
| CBCA       | 0.00327 | 0.00260 | -0.811          |             573,568,084  |
| BSCA       | 0.00325 | 0.00258 | -0.811          |             573,607,912  |
| SBCA       | 0.00328 | 0.00258 | -0.843          |             572,679,251  |
| SDCA       | 0.00336 | 0.00260 | -0.890          |             573,155,279  |

**Interpretation:** the direct influence on genome-wide diversity is demonstrably negligible. The site totals in this table differ from the preceding all-scaffold totals because the diversity summary is restricted to the intersection of scaffold names across all populations as well as excluding `mtDNA`.

Average number of loci included for each site:  571,992,788
Standard Deviation:  2,415,259.31


## 4. Pairwise FST

The original analysis used LD-pruned SNPs and population-specific depth filters (`-minInd 10`, `-setMinDepth 10`, `-setMaxDepth 218`). To determine how many mitochondrial SNPs were retained in each pairwise comparison:

```bash
for file in results/fst/*.alpha_beta.fst.txt
do
    awk '$1 == "mtDNA" {n++}
    END {print FILENAME, n+0}' "$file"
done
```

All 45 comparisons retained between two and six mitochondrial SNPs. The per-comparison counts are included alongside the sensitivity analysis below.

### Compare weighted FST with and without mitochondrial SNPs

Weighted FST was recalculated as the sum of the per-locus numerator components divided by the sum of the denominator components (Fumagalli et al., 2013). The same existing per-site estimates were used for both calculations (model not rerun).

```bash
for file in results/fst/*.alpha_beta.fst.txt
do
    awk 'NF >= 4 && $3 ~ /^[-+0-9.]/ && $4 ~ /^[-+0-9.]/ {
        a += $3
        b += $4

        if ($1 != "mtDNA") {
            a_nuc += $3
            b_nuc += $4
        }
    }
    END {
        if (b != 0 && b_nuc != 0)
            printf "%s\t%.10f\t%.10f\t%.3e\n",
                   FILENAME, a/b, a_nuc/b_nuc,
                   a_nuc/b_nuc - a/b
    }' "$file"
done
```

### Results (all 45 population pairs)

Difference = FST excluding mtDNA minus original FST. Values are transcribed from the terminal output.

| Population pair | mtDNA SNPs | Original weighted FST | Excluding mtDNA | Difference |
| --- | --- | --- | --- | --- |
| BBCA–BSCA | 5 | 0.0601983807 | 0.0601981961 | -1.846e-07 |
| BBCA–CBCA | 4 | 0.0599710601 | 0.0599709255 | -1.345e-07 |
| BBCA–MIBC | 4 | 0.1685351024 | 0.1685346146 | -4.878e-07 |
| BBCA–PGCA | 5 | 0.0584555508 | 0.0584553915 | -1.593e-07 |
| BBCA–PSWA | 4 | 0.2766290383 | 0.2766285722 | -4.662e-07 |
| BBCA–SAAK | 5 | 0.2463169275 | 0.2463165290 | -3.985e-07 |
| BBCA–SBCA | 3 | 0.0665728280 | 0.0665724714 | -3.566e-07 |
| BBCA–SDCA | 5 | 0.0850374966 | 0.0850375564 | 5.983e-08 |
| BBCA–SIAK | 4 | 0.2474989454 | 0.2474990843 | 1.390e-07 |
| BSCA–CBCA | 4 | 0.0166706791 | 0.0166706987 | 1.956e-08 |
| BSCA–MIBC | 4 | 0.1597882641 | 0.1597883078 | 4.371e-08 |
| BSCA–PGCA | 5 | 0.0166968037 | 0.0166968280 | 2.429e-08 |
| BSCA–PSWA | 4 | 0.2628820523 | 0.2628812861 | -7.662e-07 |
| BSCA–SAAK | 5 | 0.2315670745 | 0.2315671772 | 1.027e-07 |
| BSCA–SBCA | 3 | 0.0230994455 | 0.0230994475 | 1.941e-09 |
| BSCA–SDCA | 5 | 0.0399106167 | 0.0399103926 | -2.241e-07 |
| BSCA–SIAK | 4 | 0.2326151509 | 0.2326152742 | 1.233e-07 |
| CBCA–MIBC | 3 | 0.1594922206 | 0.1594922385 | 1.792e-08 |
| CBCA–PGCA | 4 | 0.0165101144 | 0.0165101377 | 2.328e-08 |
| CBCA–PSWA | 3 | 0.2625533348 | 0.2625526368 | -6.980e-07 |
| CBCA–SAAK | 5 | 0.2313701806 | 0.2313702625 | 8.185e-08 |
| CBCA–SBCA | 3 | 0.0236892686 | 0.0236892587 | -9.926e-09 |
| CBCA–SDCA | 5 | 0.0404882556 | 0.0404880807 | -1.749e-07 |
| CBCA–SIAK | 4 | 0.2325327929 | 0.2325329269 | 1.340e-07 |
| MIBC–PGCA | 4 | 0.1587391435 | 0.1587391747 | 3.128e-08 |
| MIBC–PSWA | 4 | 0.3148817918 | 0.3148804782 | -1.314e-06 |
| MIBC–SAAK | 4 | 0.2246895759 | 0.2246897262 | 1.503e-07 |
| MIBC–SBCA | 2 | 0.1630256094 | 0.1630256956 | 8.619e-08 |
| MIBC–SDCA | 4 | 0.1817532624 | 0.1817527778 | -4.846e-07 |
| MIBC–SIAK | 3 | 0.2263652954 | 0.2263654535 | 1.582e-07 |
| PGCA–PSWA | 4 | 0.2617665091 | 0.2617657874 | -7.217e-07 |
| PGCA–SAAK | 5 | 0.2305839004 | 0.2305839910 | 9.058e-08 |
| PGCA–SBCA | 3 | 0.0235585084 | 0.0235585042 | -4.224e-09 |
| PGCA–SDCA | 5 | 0.0406124043 | 0.0406122048 | -1.995e-07 |
| PGCA–SIAK | 4 | 0.2315743908 | 0.2315745164 | 1.256e-07 |
| PSWA–SAAK | 4 | 0.3976333149 | 0.3976321576 | -1.157e-06 |
| PSWA–SBCA | 2 | 0.2646767049 | 0.2646763520 | -3.528e-07 |
| PSWA–SDCA | 4 | 0.2826716410 | 0.2826711935 | -4.475e-07 |
| PSWA–SIAK | 3 | 0.4023099685 | 0.4023095746 | -3.939e-07 |
| SAAK–SBCA | 3 | 0.2347314113 | 0.2347315415 | 1.302e-07 |
| SAAK–SDCA | 6 | 0.2519651669 | 0.2519647931 | -3.738e-07 |
| SAAK–SIAK | 5 | 0.0156346104 | 0.0156346286 | 1.820e-08 |
| SBCA–SDCA | 3 | 0.0331063328 | 0.0331059133 | -4.195e-07 |
| SBCA–SIAK | 2 | 0.2354998619 | 0.2354999852 | 1.233e-07 |
| SDCA–SIAK | 5 | 0.2531959662 | 0.2531961243 | 1.581e-07 |

**Interpretation:** the largest absolute difference was 1.314 × 10⁻⁶ (MIBC–PSWA). All 45 comparisons are unchanged at four decimal places. Removing mtDNA from the aggregation therefore has no meaningful effect on the reported pairwise FST patterns. This comparison does not refit the pairwise 2D SFS priors used to derive the per-site FST components, so the indirect effect of mtDNA on those priors is untested.

## 5. BayPass input and XtX selection scan

### Mitochondrial markers retained in the BayPass input

```bash
grep -n '^mtDNA_' results/baypass/baypass_all_pops_snp_list.txt
```

```
6547248:mtDNA_13096
6547249:mtDNA_13135
6547250:mtDNA_13434
6547251:mtDNA_13481
6547252:mtDNA_13576
6547253:mtDNA_16545
```

Six of the 6,711,250 loci in the BayPass input were mitochondrial. These six are also the mitochondrial SNPs in the LD-pruned dataset. The marker IDs above correspond to the XtX result rows below.

### Inspect all mitochondrial XtX statistics and outliers

```bash
head -n 1 results/baypass/xtx_table_with_snp_ids.txt
awk '$1 == "mtDNA"' results/baypass/xtx_table_with_snp_ids.txt
awk '$1 == "mtDNA"' results/baypass/xtx_outlier_table.txt
```

The last command returned two rows (`mtDNA_13481`, `mtDNA_13576`). The full results for all six markers are:

| contig | pos   | MRK     | M_P        | SD_P       | M_XtX       | SD_XtX     | XtXst       | log10.1.pval. | In XtX outlier file |
|--------|-------|---------|------------|------------|-------------|------------|-------------|---------------|---------------------|
| mtDNA  | 13096 | 6547248 | 0.96665912 | 0.0219174  | 11.94867677 | 4.75047852 | 12.41007121 | 0.28642758    | No                  |
| mtDNA  | 13135 | 6547249 | 0.90435787 | 0.04523146 | 9.12149461  | 4.05467583 | 6.63687089  | 0.31735675    | No                  |
| mtDNA  | 13434 | 6547250 | 0.97269985 | 0.02009636 | 10.98468502 | 4.43812048 | 11.46059776 | 0.19006879    | No                  |
| mtDNA  | 13481 | 6547251 | 0.91087367 | 0.02725736 | 25.84884076 | 5.21642587 | 53.9164673  | 6.99746946    | Yes                 |
| mtDNA  | 13576 | 6547252 | 0.59130964 | 0.05048043 | 32.64272959 | 7.01076892 | 74.81556613 | 10.98566808   | Yes                 |
| mtDNA  | 16545 | 6547253 | 0.56822075 | 0.0601292  | 5.93781064  | 3.15496097 | 1.81375286  | 2.31489259    | No                  |

**Interpretation:** two mitochondrial loci were detected as XtX outliers under the original analysis. Their locus-specific statistics should not be interpreted as nuclear selection signals. They should be excluded from standalone nuclear XtX candidate tables and counts. The BayPass core model estimates population covariance (Ω) across loci; six mitochondrial SNPs out of more than 6.7 million are expected to have little influence, but the nuclear-only Ω and calibration have not been refitted (Gautier, 2015).

## 6. FastPCA selection scan and overlap with XtX

### Check the FastPCA outlier files

From `results/pca/no_MIBC_04/`:

```bash
grep 'mtDNA' fastpca_outlier_loci_pc{1,2,3,4}
```

```
fastpca_outlier_loci_pc2:3272791        mtDNA   13481   G       A       1       0.2997812390693586      2.228875846443934e-6    0.17520583966767733     0.8028385753662964      0.8537438712699222      0.007826876897114574    0.9999852587400333      0.9999975576589176
```

Only `mtDNA_13481` occurred in the FastPCA outlier files (PC2; original per-PC FDR threshold < 0.05). The notebook defines the columns in the order of the four raw p-values followed by the four FDR-adjusted p-values.

| PC | Raw p-value | FDR-adjusted p-value |
| --- | --- | --- |
| PC1 | 0.2997812390693586 | 0.8537438712699222 |
| PC2 | 2.228875846443934e-6 | 0.007826876897114574 |
| PC3 | 0.17520583966767733 | 0.9999852587400333 |
| PC4 | 0.8028385753662964 | 0.9999975576589176 |

### Cross-reference XtX and FastPCA

| mtDNA position | XtX outlier | FastPCA outlier | Outlier in both |
| --- | --- | --- | --- |
| 13096 | No | Not tested | No |
| 13135 | No | Not tested | No |
| 13434 | No | Not tested | No |
| 13481 | Yes | Yes (PC2) | Yes |
| 13576 | Yes | No | No |
| 16545 | No | No | No |

One mitochondrial SNP meets both selection scan criteria, based on matching its coordinates across the independent result files. It should be excluded from the raw nuclear-only intersection. The presence of this single overlapping outlier does not establish that the nuclear candidate statistics were meaningfully influenced; that would require a sensitivity refit.

### Check annotated overlapping SNPs and candidate genes

From the local `Documents/ucsc/projects/landscape_genomics/kelp_perch/pipeline_outputs/` directory:

```bash
grep 'mtDNA' xtx_fpca_snps_mapped_to_ncbi_annot_genes_uniq_XtXst_sorted.tsv
```

```text
(no matching lines in file)
```

**Interpretation:** the overlapping mitochondrial outlier (`mtDNA_13481`) is not explicitly present under the original `mtDNA` name in either annotated output. Investigation of the annotation gff file confirmed that the mitochondrial sequence was not included in the RefSeq annotation. The single mitochondrial outlier SNP therefore could not map to a gene and was dropped either during annotation joining or identifier conversion (there is no corresponding RefSeq identifier for the mtDNA sequence). Do not subtract an additional locus from a reported count if that count was derived after the marker had already been excluded. No change to the annotated nuclear gene list is currently indicated by these checks.

## 7. Genotype–environment associations (GEA)

The same six mitochondrial loci were retained in the BayPass input used for the environmental AUX models, and the original core-model Ω was used in those models. The six environmental variables tested were dissolved oxygen (`dissox`), pH (`ph`), maximum SST (`sstmax`), mean SST (`sstmean`), minimum SST (`sstmin`), and SST range (`sstrange`).

**Pending check:** determine whether any mitochondrial markers passed the current candidate threshold (BF ≥ 50 dB) before gene annotation and before restricting to the XtX–FastPCA intersection. No GEA results for mitochondrial markers were included in the supplied terminal outputs.

If the existing `canloci_*` objects contain the standalone candidate lists and use `contig`, `pos`, and `BF` columns:

```r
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
```
```
environment contig   pos       BF
         ph  mtDNA 13481 52.96448
```

Alternatively, inspect the complete `BFs_ALL` table constructed in the GEA notebook using the original marker IDs; confirm that it includes all six markers before applying any thresholds.

```r
BFs_ALL %>%
  filter(contig == "mtDNA")
```

```
  contig   pos baypass_locus_id   SST_Mean SST_Range    SST_Max   SST_Min         DO        pH
1  mtDNA 13096          6547248 -0.4619595  5.006731 -13.051776  3.054391 -4.0056415 14.408849
2  mtDNA 13135          6547249  1.4788632  2.067601  -5.259387 11.662067 -0.9778649  7.348302
3  mtDNA 13434          6547250  0.4183159 -1.562160 -13.051776  1.478863 -7.0246535 16.602662
4  mtDNA 13481          6547251  4.0457059 12.285302 -13.051776 13.429533 -1.5621601 52.964480
5  mtDNA 13576          6547252 19.2425062  3.477190  12.882728 13.252207 16.3384504  9.045547
6  mtDNA 16545          6547253  3.8639662  6.266004  -5.259387  8.448323  2.0676008  8.982559
```
The GEA notebook restricts the gene sets used for enrichment to loci in `xtx_fpca_common_outlier_snps_annotated.tsv`. No explicit `mtDNA` matches were found in that overlap file, but the standalone GEA results still require checking, and any renamed mitochondrial identifiers should be verified. Do not treat this proposed check as a completed result.

## 8. Recommended corrections and remaining uncertainty

| Analysis | Status / recommended action |
| --- | --- |
| Read mapping and BAM processing | Retain existing combined reference and alignments. |
| Genotype likelihoods and LD pruning | Retain existing nuclear loci; exclude `mtDNA` from future nuclear-only inputs. |
| PCA, admixture, tree | Three mtDNA SNPs retained; negligible influence expected but not tested. Nuclear-only sensitivity refit if feasible. |
| Population SFS | 247–380 mtDNA sites per population; indirect prior effect not tested. |
| θW and θπ | Nuclear-only aggregation completed; no meaningful numerical change. |
| Tajima's D | Nuclear-only site-weighted scaffold mean calculated; direct difference from original not measured. |
| Pairwise FST | Nuclear-only aggregation completed for 45 pairs; no change at four decimal places. |
| FastPCA outliers | Exclude one mitochondrial outlier on PC2; update counts as appropriate. |
| XtX outliers | Exclude two mitochondrial outliers; update counts as appropriate. |
| XtX–FastPCA overlap | One raw overlap by coordinate; verify where it was removed in annotation. |
| Candidate genes | No explicit `mtDNA` matches in annotated overlap or final gene list; verify renamed identifiers. |
| BayPass GEA | Six input loci; check standalone BF results, exclude mitochondrial candidates. |
| Model refits | Not performed; nuclear-only SFS, 2D SFS, PCAngsd and BayPass refits are the rigorous way to quantify indirect effects. |

### Overall interpretation

The inadvertent retention of a small number of mitochondrial markers appears to be a minor, correctable methodological issue rather than evidence of a substantive bias in the nuclear results. This is supported directly by the diversity and pairwise FST sensitivity calculations, and indirectly by the extremely small mitochondrial representation in PCAngsd and BayPass. Two mitochondrial XtX outliers and one FastPCA outlier were identified, including one shared outlier; their exclusion is necessary from nuclear candidate lists. The absence of explicit `mtDNA` matches from annotated overlap and gene outputs is reassuring, subject to checking any identifier conversion.

The above conclusions do not establish that fitted nuclear model parameters or individual nuclear candidate statistics are identical after refitting. If no refits are undertaken, describe the procedure transparently: mitochondrial loci were retained in the original model-fitting inputs in very small numbers and were excluded from the final nuclear summaries and candidate sets where verified. Do not state that mitochondrial DNA was excluded prior to all analyses unless the models are actually rerun with nuclear-only inputs.

### Optional nuclear-only input preparation (not executed)

For PCAngsd, a nuclear-only Beagle input can be generated from the existing file without remapping reads. Preserve marker order and use the original corresponding nuclear-only SNP list when linking new `.sites` masks and selection results.

```bash
zcat results/ngsld/ALL_maxd_1sd_LDpruned_no_MIBC_04.beagle.gz | \
    awk '$1 !~ /^mtDNA_/' | \
    gzip > results/ngsld/ALL_maxd_1sd_LDpruned_no_MIBC_04_nuclear.beagle.gz

awk '$1 != "mtDNA"' results/ngsld/ALL_maxd_1sd_LDpruned_snps.list \
    > results/ngsld/ALL_maxd_1sd_LDpruned_snps_nuclear.list
```

Check the marker naming convention in the Beagle header and records and verify row counts and alignment before using these files. For BayPass, synchronize filtering of the SNP ID and allele-count files and regenerate all locus-index mappings; refit Ω and repeat calibration and AUX analyses if performing a strictly nuclear-only reanalysis. These are optional sensitivity steps, not actions already taken.

## Relevant references

- Watterson, G. A. (1975). On the number of segregating sites in genetical models without recombination. *Theoretical Population Biology*, 7, 256–276. https://doi.org/10.1016/0040-5809(75)90020-9
- Tajima, F. (1989). Statistical method for testing the neutral mutation hypothesis by DNA polymorphism. *Genetics*, 123, 585–595. https://doi.org/10.1093/genetics/123.3.585
- Korneliussen, T. S., Moltke, I., Albrechtsen, A., & Nielsen, R. (2013). Calculation of Tajima’s D and other neutrality test statistics from low depth next-generation sequencing data. *BMC Bioinformatics*, 14, 289. https://doi.org/10.1186/1471-2105-14-289
- Fumagalli, M., Vieira, F. G., Korneliussen, T. S., et al. (2013). Quantifying population genetic differentiation from next-generation sequencing data. *Genetics*, 195, 979–992. https://doi.org/10.1534/genetics.113.154740
- Korneliussen, T. S., Albrechtsen, A., & Nielsen, R. (2014). ANGSD: Analysis of Next Generation Sequencing Data. *BMC Bioinformatics*, 15, 356. https://doi.org/10.1186/s12859-014-0356-4
- Gautier, M. (2015). Genome-wide scan for adaptive divergence and association with population-specific covariates. *Genetics*, 201, 1555–1579. https://doi.org/10.1534/genetics.115.181453
- Meisner, J., & Albrechtsen, A. (2018). Inferring population structure and admixture proportions in low-depth NGS data. *Genetics*, 210, 719–731. https://doi.org/10.1534/genetics.118.301336
- Meisner, J., Albrechtsen, A., & Hanghøj, K. (2021). Detecting selection in low-coverage high-throughput sequencing data using principal component analysis. *BMC Bioinformatics*, 22, 470. https://doi.org/10.1186/s12859-021-04375-2

## Analysis source documents

This audit consolidates the terminal checks and diversity summaries provided on 2026-11-30 and uses the original and updated pipeline notebooks for context:

- `BFR_lcwgs_01_data_processing.html`
- `BFR_lcwgs_02_gl_and_snp_calling_and_ld_pruning.html`
- `BFR_lcwgs_03_pop_structure.html`
- `BFR_lcwgs_04_sfs_sumstats.html` and updated `BFR_lcwgs_04_sfs_sumstats(1).html`
- `BFR_lcwgs_05_gea_with_baypass.html`
