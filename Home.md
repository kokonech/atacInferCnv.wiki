***
The wiki contains documenation about the usage of atacInferCNV. The main test dataset based on medulloblastoma Group 3/4 MYCN tumor from the following [manuscript](https://www.nature.com/articles/s41586-025-08973-5). In case of any questions/problems/comments, please create a github issue or contact the repo owners directly. 

Note 02.2026: the package was submitted to Bioconductor and [currently under review](https://github.com/Bioconductor/Contributions/issues/4114).


## Test input data

To demonstrate how to apply atacInferCNV  on 10X single nuclei multi-omics data we prepared example test data set from a medulloblastoma Group 3/4 MYCN tumor case snMultiomics-seq data. All the materials for test run are available [in this folder](https://drive.google.com/drive/folders/1okTZxc4yeuv1U2BsSEEccn1tng-sLqu7?usp=drive_link). In particular, it contains the raw input data as well as cells annotation for the test. 


Also, we share the test results as well as details about R environment [in the same folder](https://drive.google.com/drive/folders/1okTZxc4yeuv1U2BsSEEccn1tng-sLqu7?usp=drive_link). This might be useful resource to check R packages versions and expected results.

## Overview and test run

atacInferCNV analysis is based on two main steps: 1) process the input data, adjust it for CNV calling and 2) launch inferCNV on this custom generated input.

The default input data for the package is the the standard output of the 10X CellRanger-multi pipeline: full signal matrix in HDF5 format (filtered_feature_bc_matrix.h5) and the ATAC fragments coordinates (atac_fragments.tsv). Separate single cell ATAC data is supported as well (output from CellRanger-atac pipeline). Moreover, it could be a simple tab-delimited text file with matrix where the rows are peak regions and columns are cell IDs.   
Also, the annotation of cells is required to distinguish tumor vs normal cells, that are applied as reference control. Typical format of annotation is a tab-delimited table with row names (cell IDs) and only with column names in the first line. Here's example:
```
cnvBlock
AAACCGAAGGACAATG-1      cl0
AAACCGGCATGAATCT-1      cl0
AAACGTACAACAACAA-1      cl1
AAAGGCTCACTCAACA-1      cl1
AAAGGTTAGCATGACT-1      Normal
```

Path to the target input should be provided accordingly. Here's the initial R code to start the analysis on test dataset:

```
# load library
library(atacInferCnv)
# provide path to downloaded test dataset directory, it will be used for results as well
mainDir="PATH/TO/TEST/DATASET"
# path to ATAC data
inDir=paste0(mainDir,"/MB183_ATAC_data")
# path to annotation
sAnn=paste0(mainDir,"/MB183_ATAC.CNV_blocks_annotation.txt") 
# name of the result folder
sId="MB183_ATAC_sub"
# name of the normal cell
ctrlId = "Normal"
```

The initial step is launhced via command the prepareAtacInferCnvInput():

```
resPath=paste0(mainDir,"/",sId,"_result")
prepareAtacInferCnvInput(inDir,sAnn,resPath,targColumn = "cnvBlock",ctrlGrp = ctrlId)
```

This command performs  initial processing for the data to based on custom Signac pipeline and prepares the input for InferCnv. The required parameters are the input data as well as annotation for the cell types.  It has also a set of custom options described further. The results are saved in a specific format. Main generated output is the full signal matrix per cell and  peaks genomic regions annotation as well as confirugation for InferCnv. Additional output includes Signac/Seurat RDS object and UMAP visualization of the input data based on the annotation.  Typical output example is located [here](https://drive.google.com/drive/folders/1Pnqtz8uDOeB5-zbhVspkZafPmlaU9ZyK?usp=drive_link). 

The generated config file contains main required input and params for CNV calling. 
```
  default:
    resName: 'sample_infercnv'
    countsFile: 'sample_raw_counts.txt.gz'
    annFile: 'sample_cnv_ann.txt'
    customRef: 'sample_cnv_ref.txt'
    refGroups: 'Normal'
    cutOff: 0.1
    numClusters: 1
```

Finally the following command is used to call InferCnv:
```
runAtacInferCnv(resPath)
```

It has specific critical parameters that require adjustment for ATAC-data such as for example number of clusters (numClusters). Moreover, it supports all options of the original inferCnv functions. These details could be checked from InferCnv [documentation](https://github.com/broadinstitute/inferCNV/wiki). 

The full generated result will include main plot [infercnv.pdf](https://drive.google.com/file/d/1JzAMbMA3JrJ_YXvaEnbSolaQhCacsmVD/view?usp=drive_link). Visual inspection demonstrates the presence of 2 subclones, with only one clone having  MYCN amplifcation on chromosome2. 


## Custom settings 

The tool also provides various options to control the analysis with various properties that are described futher.

### Options to control input and output

If general scATAC anlaysis was already done by Signac, then input object can be re-used without performing analysis once again. This could be especially useful for merged cases. atacInferCnv has corresponding argmuent. Below is example to use the RDS file from previously generated result:

```
inObj = paste0(mainDir,"/",sId,"_result/sample_RDS")
resPath=paste0(mainDir,"/",sId,"_with_ext_obj_result")
prepareAtacInferCnvInput(resDir =resPath, inObj = resObj, targColumn = "cnvBlock",ctrlGrp = ctrlId)
```
As noted above various custom options can be used for InferCNV but some are formatted. For example, default numClusters = 1 deactivates clustering, below is example with such option change to n=3 in order to activate the clustering. Another parameter is to control type of clustering via the switching the analysis mode, it's original InferCNV parameter.  

```
runAtacInferCnv(resPath,numClusters = 3, analysis_mode="samples")
```


### Meta-cells usage
Since the scATAC-seq has quite sparse distribution the CNV calling might have low specificity. This issue could be solved by merging the cells  into meta-cells to improve the quality. atacInferCnv has a specific custom option to perform this. In particular it merges the cells into blocks of n=5 cells as meta-cells. N=5 is default size of a meta-cell selected based on our previous experience, but it can be customized.  Afterwards the meta-cells signal expression counts table will be used for the CNV calling. The provided annotation distinguishing the cell types (Tumor/Normal, etc) is main source used to merge cells into meta-cells within provided cell types and can be also controlled via corresponding option. Below is example how to  prepare input with this option active:


```
resPath=paste0(mainDir,"/",sId,"_meta_result")
prepareAtacInferCnvInput(inDir,sAnn,resPath,targColumn = "cnvBlock",ctrlGrp = ctrlId, metaCells = TRUE)
runAtacInferCnv(resPath)
```
### Genomic bins usage

By default atacInferCnv includes all genomic regions for CNV analysis, reflecting strategy of InferCnv to use all genes. However, typical strategy for genome CNV calling is to split it into bins. atacInferCnv also has this option. Below is an example command to assign bin size. Recommend standard sizes are 100 or 500 Kbp. However, for this option also chromosome sizes are required, so this should be provided using corresponding reference. Note that large bin size could have negative impact since some small CNVs e.g. single gene amplification/deletion could be lost.

```
# for sizes of chromosomes
require(BSgenome.Hsapiens.UCSC.hg38)
hg38_seqlengths <- seqlengths(BSgenome.Hsapiens.UCSC.hg38)
# main code
resPath=paste0(mainDir,"/",sId,"_bin100K_result")
prepareAtacInferCnvInput(inDir,sAnn,resPath,targColumn = "cnvBlock",ctrlGrp = ctrlId, 
                         binSize = 100000,chromLength = hg38_seqlengths)
runAtacInferCnv(resPath)
```


### External reference usage

From snATAC profile it could be hard to distinguish non-tumor cells. In this case, using external reference is a possible alternative solution. atacInferCnv includes an option to use external Signac object as reference non-tumor cells control. The size of the reference should not overcome amount of tumor cells, therefore if it has larger amount of cells then 30% it is subsampled. We provide prepared [reference data](https://drive.google.com/drive/folders/1QlvwRQhCfWh7NcrzGD8TIDpC_7x4Tddg?usp=sharing) collected from corresponding cerebellum non-tumor cells from medulloblastoma cases described in our [manuscript](https://www.nature.com/articles/s41586-025-08973-5) as well as simply normal [hindbrain](https://www.biorxiv.org/content/10.64898/2026.02.08.704646v1). Below is example command how to use external reference:

```
# assuming ctrlObj is Signac object composed only from normal cells
ctrlObj <- readRDS("MB_G34_refControl_nonTumor_object.Rdata")
resPath <- paste0(mainDir,"/",sId,"_with_control_result")
prepareAtacInferCnvInput(inDir,sAnn, resPath,targColumn = "cnvBlock",ctrlObj = ctrlObj)
runAtacInferCnv(resPath)
```


## Additional custom plots

atacInferCnv can generate pseudo-bulk CNV images from the assigned in annotation (if numClusters = 1 assigned in runAtacInferCnv()) or identified subclones (if numClusters > 1 in the same function). For this purpose use the corresponding function after performing the analysis. 
```
plotCnvBlocks(resPath)
```
In result the file subclone_CNV_plot.pdf will be created within InferCNV result folder. It contains the following figures to demonstrate the signals with full combined profile as well as assigned / identified subclones. Examples for subclones without (C1) and with (C1) MYCN amplification  in chr2 are shown below.

![CNV subclone without MYCN amp](https://www.dropbox.com/scl/fi/fb9ncyk75wq0a1rk2q9m9/subclone_CNV_plot-2.png?rlkey=koq55ywb6s92ecv9un93s2ms1&st=7bchxddc&raw=1)

![CNV subclone with MYCN amp](https://www.dropbox.com/scl/fi/cl1lbug03o8191myclsc2/subclone_CNV_plot-3.png?rlkey=aopt8gipkart697lotumtji47&st=lfd71kmv&raw=1)













