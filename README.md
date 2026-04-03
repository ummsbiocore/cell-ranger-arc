# Cell Ranger ARC

Cell Ranger ARC is an advanced analytical suite designed for the Chromium Single Cell Multiome ATAC + Gene Expression sequencing. It provides in-depth analysis of gene expression and chromatin accessibility at a single cell level.

See <a href="https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/getting-started/what-is-cell-ranger-arc" target="_blank"><span style="color:blue">documentation</span></a> for detailed instructions.

##### **Pipeline Input:**

1) Fastq files **Requirements:**
  *  If cell barcode information is contained within R1/R2, then only R1 and R2 fastq files are required. In this case, 'pair' should be selected as 'mate'
  *  If cell barcode information is not contained within R1/R2, then I2 is also required. In this case, 'triple' should be selected as 'mate'. The collection should include fastq files for R1, R2, and I2 in this order.

2)  A library configuration file which contains sample information. **Requirements:** 
  * Tab-delimited
  * **input_name**, **file1** , **file2** , **file3** , **group**, and **library_type** columns are required in this order.
  * For every sample, there should be two entries: One with a library type of "Gene Expression" and another with a library type of "Chromatin Accessibility".