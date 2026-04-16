
Option	Description
--beqtl-summary	reads summary-level data from a eQTL study in binary format.
--besd-flist	reads a file to get the full paths of the BESD files.
--bfile	reads individual-level SNP genotype data in PLINK binary format.
--bolt-assoc-format	reads eQTL summary data in BOLT_LMM output format.
--cis-wind	defines a window centred around the probe to select cis-eQTLs.
--eqtl-flist	reads a file to get probe information and locations of the eQTL summary data files.
--exclude-exposure-probe	excludes a subset of exposure probes from analysis.
--exclude-outcome-probe	excludes a subset of outcome probes from analysis.
--exclude-probe	excludes a subset of probes from analysis.
--exclude-single-exposure-probe	excludes a single exposure probe from analysis.
--exclude-single-outcome-probe	excludes a single outcome probe from analysis.
--exclude-snp	excludes a subset of SNPs from analysis.
--extract-cis	extracts the cis-eQTLs.
--extract-exposure-probe	extracts a subset of exposure probes for analysis.
--extract-outcome-probe	extracts a subset of outcome probes for analysis.
--extract-probe	extracts a subset of probes for analysis.
--extract-single-exposure-probe	extracts a single exposure probe for analysis.
--extract-single-outcome-probe	extracts a single outcome probe for analysis.
--extract-snp	extracts a subset of SNPs for analysis.
--from-probe	specifies the start probe.
--from-probe-kb	specifies the start physical position of the probes.
--from-snp	specifies the start SNP.
--from-snp-kb	specifies the start physical position of the region.
--gemma-fomat	reads eQTL summary data in GEMMA association output format.
--gene	specifies a single gene to select probes.
--genes	extracts a subset of probes which tag the genes in the list.
--gene-list	specifies a gene annotation file.
--geno-uni	indicates all the input .esd files are identical.
--gwas-summary	reads summary-level data from GWAS in GCTA-COJO format.
--max_num_ld	Specifies the number of top SNPs (ranked by their eQTL z-scores) used for linkage disequilibrium (LD) pruning.
--heidi-m	minimum requirement of the number of eQTLs used in the HEIDI test.
--heidi-mtd	specify a method for HEIDI test.
--heidi-off	turns off the HEIDI test.
--keep	includes a subset of individuals in the reference sample for analysis.
--ld-pruning	LD r-squared threshold for pruning SNPs (eQTLs) in HEIDI test, removing SNPs in high LD with the top associated eQTL.
--maf	removes SNPs based on a minor allele frequency (MAF) threshold in the reference sample.
--make-besd	saves summary data in BESD format. By default, the data will be stored in sparse BESD format.
--make-besd-dense	saves summary data of all SNPs for all probes.
--out	specifies filename prefix for output files.
--p-technical	reads a p-value threshold to select technical eQTLs.
--peqtl-heidi	threshold of eQTL p-value to select eQTLs for the HEIDI test.
--peqtl-other	threshold of eQTL p-value to select eQTLs apart from the cis and trans regions.
--peqtl-smr	threshold of eQTL p-value to select the top associated eQTL for the SMR test.
--peqtl-trans	threshold of eQTL p-value for trans-SNPs.
--plink-qassoc-fomat	reads eQTL summary data in PLINK-qassoc format.
--plot	saves in text format the data for plot.
--probe	specifies a single probe.
--probe-chr	specifies a chromosome to select probes.
--probe-wind	defines a window centred on a specified probe.
--qfile	reads eQTL summary data in SMR query output format.
--query	saves in text format a subset of the eQTL summary dataset based on the specified eQTL p-value threshold.
--remove	excludes a subset of individuals in the reference sample from the analysis.
--rm-technical	specifies the probe hybridization region and excludes the technical eQTLs.
--set-wind	defines a window width (Kb) centred around the top associated cis-eQTL to select SNPs in the cis-region.
--smr-multi	turns on set-based SMR test in the cis-region.
--snp	specifies a single SNP.
--snp-chr	specifies a chromosome to select SNPs.
--to-probe	specifies the end probe.
--to-snp	specifies the end SNP.
--snp-wind	defines a window centred on a specified SNP.
--to-probe-kb	specifies the end physical position of the probes.
--to-snp-kb	specifies the end physical position of the region.
--trans	turns on SMR and HEIDI tests in trans regions.
--trans-wind	defines a window centred around the top associated trans-eQTL to select SNPs .
--target-snp	specifies a SNP as the target for the SMR and HEIDI tests as described above.
--thread-num	specifies the number of OpenMP threads for parallel computing.
--update-freq	reads allele frequency file.


We provide eight different ways of converting cis-eQTL data in other formats to BESD format.

1. Make a BESD file from eQTL summary data in ESD format
To compile data in sparse BESD format

smr --eqtl-flist my.flist --make-besd --out mybesd
          
--eqtl-flist reads a file to get probe information and file paths of the eQTL summary data.

--make-besd saves summary data in BESD format. By default, the data will be stored in sparse BESD format (See below for the option --make-besd-dense to store the data in dense BESD format). By default, the data will be stored in sparse BESD format if the sparsity given the parameters (by default, ±2Mb of the cis-region, ±1Mb of any trans-eQTL and all SNP at p < 1e-5) is lower than 0.4. It will also output a text file (.summary) to summarise the genomic regions stored in the .besd file (sparse format) for each probe.

my.flist

Chr    ProbeID GeneticDistance ProbeBp Gene    Orientation PathOfEsd
9    cg00000658  0   139997924   MAN1B1  -   path/my01.esd
20    cg26036652  0   33735834    NA  NA  path/my02.esd
1    cg00489772  0   3775078 NA  NA  path/my03.esd
......
          
This is a text file with headers. The first 6 columns are the same as in .epi. The last column is the full path of an eQTL summary data file (.esd file, see below for the format of a .esd file).

my01.esd

Chr    SNP Bp  A1  A2  Freq    Beta    se  p
9    rs12349815  150048  T   A   0.968   0.019   0.016   0.2434
20    rs141129176 62955484    G   A   0.89    0.012   0.009   0.2156
......
          
This is a text file with headers. Columns are chromosome, SNP, the effect (coded) allele, the other allele, basepair position, frequency of the effect allele, effect size, standard error and p-value.

HINT : if the SNPs in all of the .esd files are identical, the efficiency of the analysis can be largely improved by adding the --geno-uni option. This option call be used in all the commands of this section.

smr --eqtl-flist my.flist --make-besd --geno-uni --out mybesd
          
--geno-uni indicates all the input .esd files are identical.

To compile eQTL summary data in sparse BESD format with user-specified parameters

smr --eqtl-flist my.flist --make-besd  --cis-wind 2000 --trans-wind 1000 --peqtl-trans 5.0e-8 --peqtl-other 1.0e-5 --out mybesd
          
--cis-wind specifies a window (in Kb unit) to store all the SNPs within the window of the probe in either direction. The default value is 2000Kb.

--trans-wind specifies a window (in Kb unit) to store all the SNPs in a trans-region. If there is a trans-eQTL with p-value < the specified threshold (--peqtl-trans), it will store all the SNPs within the window of the top associated trans-eQTL in either direction. The default value is 1000Kb.

--peqtl-trans p-value threshold for trans-eQTLs. The default value is 5.0e-8.

--peqtl-other Apart from the cis and trans regions, it will also store all SNPs with eQTL p-values < this threshold. The default value is 1.0e-5 .

To compile the eQTL summary data in dense BESD format

smr --eqtl-flist my.flist --make-besd-dense --out mybesd
          
--make-besd-dense saves summary data of all SNPs for all probes.

WARNING : This will generate a huge file.

NOTE : the --make-besd-dense option can be used in all the commands above and below.

2. Make a BESD file from Matrix eQTL output
smr --eqtl-summary mateQTL.txt --matrix-eqtl-format --make-besd --out mybesd
          
--eqtl-summary reads eQTL summary statistics in text format or compressed text format (e.g. *.tar.gz file).

--matrix-eqtl-format indicates eQTL summary data in Matrix eQTL output format.

mateQTL.txt

SNP    gene    beta    t-stat  p-value FDR
rs13258200    ENSG00000071894.10  -1.00783189089702   -16.641554315712    2.3556801409867e-24 1.12905157909337e-18
rs6599528    ENSG00000071894.10  -1.06253739134798   -15.8412867110849   2.73027622294589e-23    5.51886367106636e-18
rs2272666    ENSG00000071894.10  -1.04810713295621   -15.6736668186937   4.6058755123246e-23 5.51886367106636e-18
rs4313195    ENSG00000071894.10  -1.04810713295621   -15.6736668186937   4.6058755123246e-23 5.51886367106636e-18
rs2280836    ENSG00000071894.10  -1.00773805984667   -15.2332537951202   1.84980830591084e-22    1.77318554626341e-17
...
          
This file has headers. The six columns are SNP, gene, beta (i.e. SNP effect on gene expression), t-statistic, p-value and q-value ([http://www.bios.unc.edu/research/genomic_software/Matrix_eQTL/]).

NOTE : 1) The program is able to read *.tar.gz file. 2) The SNP and probe information in the SMR eQTL output files (.esi and .epi) converted from Matrix eQTL output are not complete and need to be updated using the options in Update a BESD file.

3. Make a BESD file from FastQTL output
smr --eqtl-summary fastqtlnomi.txt --fastqtl-nominal-format --make-besd --out mybesd
          
--fastqtl-nominal-format indicates eQTL summary data in FastQTL "nominal pass" output format.

fastqtlnomi.txt

ENSG00000237438.1 indel:4D_22_16518157 -999303 0.542909 -0.0510761
ENSG00000237438.1 snp_22_16519289 -998171 0.432764 0.124424
ENSG00000237438.1 snp_22_16520141 -997319 0.0945196 -0.251906
ENSG00000237438.1 snp_22_16520948 -996512 0.102846 -0.274157
ENSG00000237438.1 snp_22_16523696 -993764 0.0676318 -0.324492
ENSG00000237438.1 snp_22_16523730 -993730 0.0674215 -0.206578
...
          
This file has no header. the five columns are gene, SNP, distance in bp between the SNP and the gene, p-value and beta (i.e. SNP effect on gene expression) ([http://fastqtl.sourceforge.net/pages/cis_nominal.html]).

NOTE : 1) The FastQTL output file should be generated by a FastQTL version higher than v2.184. 2) The program is able to read *.tar.gz file. 3) The SNP and probe information in the SMR output files (.esi and .epi) converted from FastQTL output are not complete and need to be updated using the options in Update a BESD file.

4. Make a BESD file from eQTL summary data in PLINK-qassoc output format
The output file from a PLINK --assoc analysis does not contain allele information. We therefore need to read the alleles from a PLINK .bim file. The file path of the PLINK .bim file needs to be added as the last column of the .flist file (see the example below).

smr --eqtl-flist my.flist  --plink-qassoc-format --make-besd --out mybesd
          
--plink-qassoc-format reads eQTL summary data in PLINK-qassoc output format (output file from a PLINK --assoc analysis for a quantitative trait).

my.flist

Chr    ProbeID GeneticDistance ProbeBp Gene    Orientation PathOfEsd   PathOfBim
9    cg00000658  0   139997924   MAN1B1  -   path_assoc/my01.qassoc  path_genotype/chr9
20    cg26036652  0   33735834    NA  NA  path_assoc/my02.qassoc  path_genotype/chr20
1    cg00489772  0   3775078 NA  NA  path_assoc/my03.qassoc  path_genotype/chr19
......
          
NOTE : The program is able to read *.tar.gz file, e.g. path_assoc/my03.qassoc.tar.gz

5. Make a BESD file from eQTL summary data in GEMMA output format
smr --eqtl-flist my.flist --gemma-format --make-besd --out mybesd
          
--gemma-format reads eQTL summary data in GEMMA association output format

chr    rs  ps  n_miss  allel1  allel0  af  beta    se  l_remle p_wald
1    rs3683945   3197400 0   A   G   0.443   -7.788665e-02   6.193502e-02    4.317993e+00    2.087616e-01
1    rs3707673   3407393 0   G   A   0.443   -6.654282e-02   6.210234e-02    4.316144e+00    2.841271e-01
1    rs6269442   3492195 0   A   G   0.365   -5.344241e-02   5.377464e-02    4.323611e+00    3.204804e-01
......
          
The 11 columns are: chromosome, SNP ID, basepair position, number of missing values for a given SNP, the effect (coded) allele, the other allele, frequency of the effect allele, effect size, standard error, lambda and p-value ([http://www.xzlab.org/software.html]).

6. Make a BESD file from eQTL summary data in BOLT-LMM output format
smr --eqtl-flist my.flist  --bolt-assoc-format --make-besd --out mybesd
          
--bolt-assoc-format reads eQTL summary data in BOLT_LMM output format

SNP    CHR BP  GENPOS  ALLELE1 ALLELE0 A1FREQ  F_MISS  BETA    SE  P_BOLT_LMM_INF  P_BOLT_LMM
rs58108140    1   10583   0.000000    A   G   0.109810    0.011935    0.074942    0.045043    9.6E-02 9.7E-02
rs180734498    1   13302   0.000000    T   C   0.061042    0.007595    0.084552    0.058078    1.5E-01 1.4E-01
rs151118460    1   91581   0.000000    A   G   0.399377    0.013382    0.024344    0.034394    4.8E-01 4.8E-01
......
          
The 12 columns are: SNP ID, chromosome, basepair position, genetic position, the effect (coded) allele, the other allele, frequency of the effect allele, fraction of individuals with missing genotype at the SNP, effect size, standard error, infinitesimal model (mixture model) association test p-value, and non-infinitesimal model association test p-value ([https://data.broadinstitute.org/alkesgroup/BOLT-LMM/#x1-440008.1]).

7. Make a BESD file from SMR query output
smr --qfile myquery.txt --make-besd --out mybesd
          
--qfile reads eQTL summary data in SMR query output format (see Query eQTL Results for the format of a query output file).

8. Make a BESD file from BESD file(s)
To make a sparse BESD file from a single dense BESD file

smr --beqtl-summary my_beqtl --make-besd --out my_sparse
          
smr --beqtl-summary my_beqtl --cis-wind 2000 --trans-wind 1000 --peqtl-trans 5.0e-8 --peqtl-other 1.0e-5 --make-besd --out my_sparse
          
To make a sparse BESD file from multiple sparse or dense BESD files (can be a mixture of both types)

smr --besd-flist my_file.list --make-besd --out my_sparse
          
--besd-flist reads a file to get the full paths of the BESD files.

my_file.list

path1/my_besd1
path2/my_besd2
path3/my_besd3
...
          
NOTE : this command can be used to merge multiple BESD files.

HINT : if the SNPs in all the .esi files are identical, you can speed up the analysis using the --geno-uni option.

9. Make a BESD file from QTLtools output
smr --eqtl-summary qtltoolsnomi.txt --qtltools-nominal-format --make-besd --out mybesd
          
--qtltools-nominal-format indicates eQTL summary data in QTLtools "nominal pass" output format.

qtltoolsnomi.txt

ENSG00000237438.2 chr22 17517460 17517460 + 5803 -165953 rs5748687 chr22 17351507 17351507 0.00227542 -0.225077 0
ENSG00000237438.2 chr22 17517460 17517460 + 5803 -165363 rs4006343 chr22 17352097 17352097 0.0022876 -0.226253 0
ENSG00000237438.2 chr22 17517460 17517460 + 5803 -164231 rs3875996 chr22 17353229 17353229 0.00181073 -0.233649 0
ENSG00000099954.14 chr22 17840837 17840837 + 6200 469530 rs5992121 chr22 18310367 18310367 0.00653855 -0.00519037 0
ENSG00000099954.14 chr22 17840837 17840837 + 6200 473554 rs367922 chr22 18314391 18314391 0.00125305 -0.00612444 0
ENSG00000099954.14 chr22 17840837 17840837 + 6200 476586 rs11705197 chr22 18317423 18317423 0.00961104 -0.00498535 0
...
          
This file has no header. the 14 columns are The columns are: 1. The phenotype ID 2. The chromosome ID of the phenotype 3. The start position of the phenotype 4. The end position of the phenotype 5. The strand orientation of the phenotype 6. The total number of variants tested in cis 7. The distance between the phenotype and the tested variant (accounting for strand orientation) 8. The ID of the tested variant 9. The chromosome ID of the variant 10. The start position of the variant 11. The end position of the variant 12. The nominal P-value of association between the variant and the phenotype 13. The corresponding regression slope 14. A binary flag equal to 1 is the variant is the top variant in cis. ([https://qtltools.github.io/qtltools/pages/modecisnominal.html]).

smr --eqtl-summary qtltoolspermu.txt --qtltools-permu-format --make-besd --out mybesd
          
--qtltools-permu-format indicates eQTL summary data in QTLtools "permutaion pass" output format.

qtltoolspermu.txt

ENSG00000273442.1 chr22 17561591 17561591 + 5911 -8065 rs73149812 chr22 17553526 17553526 356 308.754 1.08518 661.618 0.000244522 0.134045 0.318681 0.304744
ENSG00000177663.9 chr22 17565844 17565844 + 5919 -52141 rs2908526 chr22 17513703 17513703 356 333.628 0.998034 982.885 8.03358e-14 -0.209617 0.000999001 4.92276e-10
ENSG00000183307.3 chr22 17602257 17602257 - 5967 14282 rs6518661 chr22 17587975 17587975 356 335.297 0.983505 921.283 1.56789e-07 -0.00776053 0.000999001 0.00038022
ENSG00000069998.8 chr22 17646177 17646177 - 6044 3400 rs71200232 chr22 17642776 17642777 356 332.081 1.03052 958.093 8.87771e-17 -1.49798 0.000999001 3.8205e-13
ENSG00000093072.11 chr22 17702879 17702879 - 6048 3249 rs5747027 chr22 17699630 17699630 356 287.216 1.02518 511.292 0.000578649 0.640374 0.628372 0.629492
...
          
This file has no header. the 19 columns are The columns are: 1. The phenotype ID 2. The chromosome ID of the phenotype 3. The start position of the phenotype 4. The end position of the phenotype 5. The strand orientation of the phenotype 6. The total number of variants tested in cis 7. The distance between the phenotype and the tested variant (accounting for strand orientation) 8. The ID of the top variant 9. The chromosome ID of the top variant 10. The start position of the top variant 11. The end position of the top variant 12. The number of degrees of freedom used to compute the P-values 13. Dummy 14. The first parameter value of the fitted beta distribution 15. The second parameter value of the fitted beta distribution (it also gives the effective number of independent tests in the region) 16. The nominal P-value of association between the phenotype and the top variant in cis 17. The corresponding regression slope 18. The P-value of association adjusted for the number of variants tested in cis given by the direct method (i.e. empirircal P-value) 19. The P-value of association adjusted for the number of variants tested in cis given by the fitted beta distribution. We strongly recommend to use this adjusted P-value in any downstream analysis ([https://qtltools.github.io/qtltools/pages/modecispermutation.html]).

NOTE : 1) The program is able to read *.tar.gz file. 2) The SNP and probe information in the SMR eQTL output files (.esi and .epi) converted from QTLtools output are not complete and need to be updated using the options in Update a BESD file.