# sc-eQTLGen Consortium WG3 Cookbook

This is the cookbook for performing the single-cell eQTL analysis within the single-cell eQTLGen consortium. 
This section of the pipeline describes the use of linear (mixed) models to map expression quantitative traits mapping.
Followed by a meta-analysis of such data through weighted Z-score analysis. 

## Questions or suggestions?
You can contact the authors of this manual and software for questions or suggestions regarding the software or the manual 

> Marc Jan Bonder,  
> Robert,
> Maryna,
> Monique,
> Harmjan Westra,
> Lude Franke,

## Manual contents

1. [Before you start](#before-you-start)
2. [Downloading the software and reference data](#downloading-the-software-and-reference-data)
3. [Step-by-step eQTL analysis](#step-by-step-sc-eqtl-analysis)
4. [Meta-Analysis]

## Before you start
This is the third step of the three step analysis guide in the sc-eQTLGen analysis.
Please make sure you have performed the QC (WP1) and cell annotations (WP2) before starting here.

Like in the other steps we assume that you have basic knowledge on how to work with the command line, singularity and snakemake. If you are not sure about working with the command line, please have a look at our [introduction page](https://github.com/molgenis/systemsgenetics/wiki/CommandlineBasics) and/or check the information about [snakemake](https://snakemake.readthedocs.io/en/stable/tutorial/basics.html), and [Singularity](https://singularity-tutorial.github.io/)

## Downloading the software and reference data
To run the steps required for the eQTL mapping you need: 

- The [PLINK](http://zzz.bwh.harvard.edu/plink/download.shtml) toolcase (v 1.07), to calculate MDS components.
- The software to process and convert the genotype data, please download [Genotype Harmonizer](https://github.com/molgenis/systemsgenetics/wiki/Genotype%20Harmonizer%20Download) version **1.4.23**. #To update
- The actual QTL mapping software. For this we will use [limix_QTL](https://github.com/single-cell-genetics/limix_qtl/), installation instructions (both conda & singularity) can be found [here](https://github.com/single-cell-genetics/limix_qtl/wiki/Installation).
- Snakemake....

Additionally you will need the following (reference) files (which are also used in the previous steps):

- The annotation files for the gene expression data [provided here] #Add link
- Chunking information for the QTL mapping phase [provided here] #Add link
- The imputed genotypes (created during step 1).
- The quality controlled single cell data (created during step 1).
- The cell to donor mapping (created during step 1).
- The cell annotation lables (created during step 2).

> ## Uploading the results [Where do we do this too?]
> We use an FTP server to collect all the results and log files. You can obtain an account via patrickdeelen&nbsp;@&nbsp;gmail.com. If you need any advice on how to work with a FTP server feel free to ask for help. Please also make sure to upload the log files of the steps where asked.

## Definitions
Throughout the manual, references to different full paths will be made. Here is an overview of these paths:

* The expression file will be referred to as `phenotypeFile`
* The bgen genotype file will be referred to as `genotypeFile`
* The file containing covariates will be defined as `covariatefile`
* The probe/trait/gene annotation file will be referred to as `annotationFile`
* The file containing a chromosome chunks localisation will be defined as `chunkFile`
* The file describing a relationship between participants will be referred to as `kinshipFile` 
* The file describing a number or reads or nUMI per participant will be referred to as `randomeff_file` [optional]


## Step-by-step sc-eQTL analysis
This is a step-by-step guide which will guide you through the eQTL mapping process using our software. Our general method consists of seven steps described below:

* [Step 1 - Preparation of genotype data](#step-1---preparation-of-genotype-data)
* [Step 2 - Preparation and formatting of the expression data](#step-2---preparation-and-formatting-of-expression-data)
* [Step 3 - Running the QTL mapping](#step-3---running-sc-eqtl-mapping)

Descriptions of each of these files and their usage is detailed below, and their formats are described in the data formats section which can be found in the general QTL mapping documentation.

## Step 1 - Preparation of genotype data
Our software is able to use both unimputed called genotypes, as well as imputed genotypes and their dosage values or probabilites. The software, however, requires these files to be in [BGEN](https://www.well.ox.ac.uk/~gav/bgen_format/) format or Binary Plink [BED](https://zzz.bwh.harvard.edu/plink/data.shtml#bed) format. We provide [Genotype Harmonizer](https://github.com/molgenis/systemsgenetics/wiki/Genotype-Harmonizer) to harmonize and convert your genotype files. However, we will first calculate a kinship-matrix to account for correct the expression data for population stratification.

### Step 1A - Calculating kinship matrix.
First we need to get our data into the PLINK format. It is recommend to use the binary PLINK format and you should therefore have these files: mydata.bed, mydata.fam and mydata.bim. 

:pushpin: Note: this step should be performed using the **nonimputed** **autosomal** SNPs. If you run into problems feel free to contact bonder.m.j&nbsp;@&nbsp;gmail.com for advice. It is also recommended to use high frequency variants and prune the variants

1) Remove SNPs with a low MAF frequency and remove variants not in  Hardy-Weinberg equilibrium (HWE).
`plink --bfile {input} --maf 0.05 --hwe 1e-6 --hwe-all --make-bed --out {output1}`
2) Prune variants (250 variants, window shift 50, indep at R2 0.2) 
`plink --bfile {output2} --indep-pairwise 250 50 0.2 --out {output3}`
3) calculate the kinship-matrix
`plink --make-rel square --bfile {output3}`

This final command gives the kinship file. To use it in the software we need to convert this into a flat file with column and row IDs, to do this in R please do the following:

``

You can find more information on [PLINK website](http://zzz.bwh.harvard.edu/plink/strat.shtml)

:white_check_mark: Please upload your log file to the central server.

### Step 1B - Convert data to the BGEN fileformat.
For the eQTL mapping the data needs to be in BGEN format. Using [GenotypeHarmonizer](https://github.com/molgenis/systemsgenetics/wiki/Genotype%20Harmonizer%20Download) one can harmonize and convert genotype formats. Given that we used an syncornized imputation panel no further genotype harmonization is needed at this stage, if you havent used the standardized imputation please contact bonder.m.j&nbsp;@&nbsp;gmail.com about the necessary steps.

:pushpin: Note: please make sure to use version 1.4.25 or higher of the Genotype Harmoinzer.

`java -Xmx10g -Xms10g -jar ./GenotypeHarmonizer.jar -i {locationOfInputData} -I {InputType} -o {Outputlocation} -O BGEN -cf 0.99 -hf 0.0001 -mf 0.001 -mrf 0.3 -ip 0`

Input arguments: `-i` location of the input data (without extension), `-I` [input type](https://github.com/molgenis/systemsgenetics/wiki/Genotype-Harmonizer#--inputetype---reftype-options), `-o` output location, `-O` output type BGEN, `-r` location of the reference data, `--refType` type of reference data. See the Genotype Harmonization manual for further [details](https://github.com/molgenis/systemsgenetics/wiki/Genotype-Harmonizer#arguments-overview) on the input flags. 

Note: it is not recommended to exclude samples at this step. This can easily be done at a later stage using the genotype to expression coupling file. Having all samples will help resolve possible sample mixups in step 4 more accurately.

:white_check_mark: Please upload your log files to the FTP server.

If you ran the GenotypeHarmonizer per chromosome, you now need to merge all TriTyper folders per chromosome to one TriTyper folder containig data from all chromosomes. By using the following command you merge the individual TriTyper folders.

`java -Xmx2g -Xms2g -jar ./eqtl-mapping-pipeline.jar --imputationtool --mode concat --in {folder1;folder2;folder3;ETC} --out {OutputFolder} `
 
Input arguments:`--in` is a semicolon-separated list of input TriTyper folders with information per chromosome, `--out` is the output location of the merged TriTyper data. Note: in case of problems try putting quotes (`"`) around your list of input folders

<!---

## Step 2 - Preparation and formatting of expression data
> Because our software uses a nonparametric test by default, you can use virtually any continuous data as trait values to map a variety of QTL effects. However, currently the normalization tools provided with this package are focused on array-based expression data, array-based (Illumina) expression data, and preprocessed RNA-seq data (e.g. gene or transcript level quantified data) or (GC)-RMA processed Affymetrix data. 

> Please format your expression data in a simple tab separated text file. The format of this file is described here: [Phenotype file, covariate file] (https://github.com/molgenis/systemsgenetics/wiki/File%20descriptions#phenotype-file-covariate-file).

eQTL mapping will require an annotation of the probes/traits/genes in your `traitfile`. We store this annotation in a separate file. The format of this file is described here: [Probe annotation file](https://github.com/molgenis/systemsgenetics/tree/master/eqtl-mapping-pipeline#probe-annotation-file). 

????? 
Example (which to use)





Great! You now have your genotype and expression data ready to go!

### Step 2C - Prepare annotation files

Annotation file is attached to this repository and contains information about gene, number of chromosome, start and end of the chromosome. 

Example:

annot_file.Ensembl    annot_file.Chr        annot_file.ChrStart   annot_file.ChrEnd
ENSG00000223116       13      23551994        23552136
ENSG00000233440       13      23708313        23708703
ENSG00000207157       13      23726725        23726825


### Step 2D - Prepare chunk file

Chunk file contain information about different chromosome regions, which will be used for eQTL-mapping.
To prepare chunk file please use `annotation-stripped` and apply code:

```
library(matrixStats)

geneAnnot <- readr::read_tsv('~/singleCell-annotation-stripped.tsv')

colnames(geneAnnot) <- c("Platform", "Ensembl" , "Symbol" ,  "Chr"    ,  "Start" ,"End" ,  "Probe" ,"Seq")
testCombinations = NULL

nGenes = 50
startPos = 0
endOffset = 500000
sink("/Users/mkorshe/Documents/GRN/eQTL/v2_UT/Chunks_files2.txt")
for(chr in unique(geneAnnot$Chr)){
  #print(chr)
  annotationRel = geneAnnot[which(geneAnnot$Chr==chr),]
  annotationRel = annotationRel[order(annotationRel$Start,annotationRel$End),]
  ##First go through the list to fix genes to they all touch.
  annotationRel$Start[1] = startPos
  for(i in 2:nrow(annotationRel)){
    if(i == nrow(annotationRel)){
      annotationRel$End[i] = annotationRel$End[i]+endOffset
    }
    #If "overlapping" than we don't need to do anything.
    if((annotationRel$Start[i]>annotationRel$End[i-1])){
      #print(i)
      distance = (annotationRel$Start[i]-annotationRel$End[i-1])/2
      annotationRel$Start[i] = ceiling(annotationRel$Start[i]-distance)
      annotationRel$End[i-1] = floor(annotationRel$End[i-1]+distance)
    }
  }
  chunks = seq(1, nrow(annotationRel),nGenes)
  #Need to add the last one as a seperate entry.
  if(chunks[length(chunks)] < nrow(annotationRel)){
    chunks = c(chunks,(nrow(annotationRel)+1))
  }
  for(i in 1:(length(chunks))-1){
    print(paste(chr,":",annotationRel$Start[chunks[i]],"-",annotationRel$End[(chunks[i+1]-1)],sep=""))
  }
}
sink()
```


## File Checklist
Before continuing, now is a good time to check whether your files are in the correct format and whether you have all the required files ready. Please check the following:

* All required [TriTyper files](https://github.com/molgenis/systemsgenetics/wiki/File%20descriptions#trityper-genotype-data) are in your `genotypedir`.
* The expression files are formatted properly.
* You have prepared `chunkfiles` according to desired size of chunks
* 
* You have an `annotationFile` (you should have downloaded this from the FTP at the start).
> * The identifiers of samples are identicial in your expression and genotype files. If not, you should make a file to link the proper samples. This file is called a `genotypeexpressioncoupling` file,  the format is described here: [Genotype - phenotype coupling](https://github.com/molgenis/systemsgenetics/wiki/File%20descriptions#genotype---phenotype-coupling). This file is not necessary if the names are already matched.

## Step 3 - Running sc-eQTL mapping 

/// explanation about snakemake file each variable and rule


## Step 4 - Result observation and postprocessing

// post-processing results explanation 

## Step 3 - Data upload  

-->
We are currently working on step 2 and will update this page as soon as we have finalized these steps.

