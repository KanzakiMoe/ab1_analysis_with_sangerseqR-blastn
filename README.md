# ab1_analysis_with_sangerseqR-blastn
Sanger (.ab1 + optional .seq) QC &amp; BLAST pipeline.

R is required

Input folder: /raw_data

Output folder: /result

Tools & DB: /.tools (R-library, NCBI BLAST+, 16S DB)

# Quick start (R console or RStudio):
source("path/to/sanger_blast.R")
# Quick start (terminal / PowerShell / CMD):
Rscript sanger_blast.R

# References (APA 7th Edition)

Below are the APA 7th edition references for the software, R packages, algorithms, and reference database used in `sanger_blast.R`. If you cite this workflow in a manuscript, you can fill in the exact software versions and database download date recorded in `result/run_info.txt`.

## Reference List

Camacho, C., Coulouris, G., Avagyan, V., Ma, N., Papadopoulos, J., Bealer, K., & Madden, T. L. (2009). BLAST+: Architecture and applications. *BMC Bioinformatics*, *10*, Article 421. https://doi.org/10.1186/1471-2105-10-421

Chang, W., Cheng, J., Allaire, J., Sievert, C., Schloerke, B., Aden-Buie, G., Xie, Y., Allen, J., McPherson, J., Dipert, A., & Borges, B. (2026). *shiny: Web application framework for R* [R package]. Comprehensive R Archive Network (CRAN). https://doi.org/10.32614/CRAN.package.shiny

Hill, J. T., Demarest, B. L., Bisgrove, B. W., Su, Y.-C., Smith, M., & Yost, H. J. (2014). Poly peak parser: Method and software for identification of unknown indels using Sanger sequencing of polymerase chain reaction products. *Developmental Dynamics*, *243*(12), 1632–1636. https://doi.org/10.1002/dvdy.24183

Morgan, M., & Ramos, M. (2025). *BiocManager: Access the Bioconductor project package repository* [R package]. Comprehensive R Archive Network (CRAN). https://doi.org/10.32614/CRAN.package.BiocManager

National Center for Biotechnology Information. (2026). *16S ribosomal RNA sequences (Bacteria and Archaea)* [Database]. U.S. National Library of Medicine. https://ftp.ncbi.nlm.nih.gov/blast/db/16S_ribosomal_RNA.tar.gz

O'Leary, N. A., Wright, M. W., Brister, J. R., Ciufo, S., Haddad, D., McVeigh, R., Rajput, B., Robbertse, B., Smith-White, B., Ako-Adjei, D., Astashyn, A., Badretdin, A., Bao, Y., Blinkova, O., Brover, V., Chetvernin, V., Choi, J., Cox, E., Ermolaeva, O., ... Pruitt, K. D. (2016). Reference sequence (RefSeq) database at NCBI: Current status, taxonomic expansion, and functional annotation. *Nucleic Acids Research*, *44*(D1), D733–D745. https://doi.org/10.1093/nar/gkv1189

R Core Team. (2026). *R: A language and environment for statistical computing* [Computer software]. R Foundation for Statistical Computing. https://www.R-project.org/

Zhang, Z., Schwartz, S., Wagner, L., & Miller, W. (2000). A greedy algorithm for aligning DNA sequences. *Journal of Computational Biology*, *7*(1–2), 203–214. https://doi.org/10.1089/10665270050081478

## Component Mapping

| Pipeline Component | Corresponding Citation |
| --- | --- |
| R runtime environment | R Core Team (2026) |
| AB1 chromatogram parsing (`sangerseqR`) | Hill et al. (2014) |
| Bioconductor package installation (`BiocManager`) | Morgan & Ramos (2025) |
| `sangerseqR` package dependency (`shiny`) | Chang et al. (2026) |
| Command-line BLAST engine (`blastn`, BLAST+) | Camacho et al. (2009) |
| Megablast alignment algorithm (`-task megablast`) | Zhang et al. (2000) |
| Bacterial & archaeal 16S reference database | National Center for Biotechnology Information (2026); O'Leary et al. (2016) |
