# sc-eQTLGen Consortium WG3 Cookbook

This is the cookbook for performing the single-cell eQTL analysis. This software allows for eQTL mapping using linear models and linear mixed models direct meta-analysis of such data through weighted Z-score analysis. 
> This cookbook illustrates only a part of the capabilities of our software. See for other options the other parts of the [wiki](/).


## Questions or suggestions?
You can contact the authors of this manual and software for questions or suggestions regarding the software or the manual 

> MJ,  Robert,
> Maryna,
> Monique,
> westra.harmjan&nbsp;@&nbsp;gmail.com,
> lude&nbsp;@&nbsp;ludesign.nl,

## Manual contents

1. [Downloading the software and reference data](#downloading-the-software-and-reference-data)
2. [Before you start](#before-you-start)
3. [Step-by-step eQTL analysis](#step-by-step-sc-eqtl-analysis)
4. 

## Downloading the software and reference data
You will need three programs to perform the QTL analysis. 

- The [PLINK](http://zzz.bwh.harvard.edu/plink/download.shtml) toolcase (v 1.07), to calculate MDS components.
- The software to process and convert the genotype data, please download [Genotype Harmonizer](https://github.com/molgenis/systemsgenetics/wiki/Genotype%20Harmonizer%20Download) version **1.4.9**.
- The actual QTL mapping software. The latest version for using is eQTLGen for both cis- and trans/PRS-eQTL phase is version **1.2.4F**. This adds additional functionality for PRS-eQTL analysis and is available under the eQTLGen shared account: ([Step 7 - Getting the account to the sharing server](#step-7---getting-the-account-to-the-sharing-server)) `/pipeline/eqtl-mapping-pipeline-1.2.4F-SNAPSHOT-dist.tar.gz`.
<!---You can download version **1.2.4E** of the software from the FTP, or you can find it here: [eqtl-mapping-pipeline-1.2.4E-SNAPSHOT-dist.zip](https://molgenis26.target.rug.nl/downloads/eqtl-mapping-pipeline-1.2.4E-SNAPSHOT-dist.zip) or 
[eqtl-mapping-pipeline-1.2.4E-SNAPSHOT-dist.tar.gz](https://molgenis26.target.rug.nl/downloads/eqtl-mapping-pipeline-1.2.4E-SNAPSHOT-dist.tar.gz)--->

Additionally you will need the following reference files:

- Giant genotype reference file, which can be downloaded [here](ftp://share.sph.umich.edu/1000genomes/fullProject/2012.03.14/GIANT.phase1_release_v3.20101123.snps_indels_svs.genotypes.refpanel.ALL.vcf.gz.tgz).
- The annotation files for the expression probes, which can be downloaded from the FTP. Please contact us if the annotation file for your platform is missing.

## Before you start

In this manual we assume that you have basic knowledge on how to work with the snakemake and the command line. If you are not sure about working with the command line, please have a look at our [introduction page](https://github.com/molgenis/systemsgenetics/wiki/CommandlineBasics) and/or check the information about the SNAKEMAKE (including the snakemake memory options). At each snakemake rule we supply the recomended settings and explanation.
Snakemake installation is described at []. 

> ## Uploading the results
> We use an FTP server to collect all the results and log files. You can obtain an account via patrickdeelen&nbsp;@&nbsp;gmail.com. If you need any advice on how to work with a FTP server feel free to ask for help. Please also make sure to upload the log files of the steps where asked.


## Step-by-step sc-eQTL analysis
This is a step-by-step guide which will guide you through the eQTL mapping process using our software. Our general method consists of seven steps described below:

* [Step 1 - Preparation of expression data](#step-1---preparation-of-expression-data)
* [Step 2 - Preparation of genotype data](#step-2---preparation-of-genotype-data)
* [Step 3 - Formatting expression data](#step-3---formatting-expression-data)

## Definitions
Throughout the manual, references to different full paths will be made. Here is an overview of these paths:

* The expression file will be referred to as `phenotypeFile`
* The probe/trait/gene annotation file will be referred to as `annotationFile`
* The full path of your genotype data will be referred to as `genotypedir`
* The file containing covariates will be defined as `covariatefile`
* The file containing a chromosome chunks localisation will be defined as `chunkFile`
* The file describing a kinship between participants will be referred to as `kinshipFile` 
* The file describing a number or reads or nUMI per participant will be referred to as `randomeff_files`


Descriptions of each of these files and their usage is detailed below, and their formats are described in the data formats section which can be found in the general QTL mapping documentation.

## Step 1 - Preparation of expression data
> Because our software uses a nonparametric test by default, you can use virtually any continuous data as trait values to map a variety of QTL effects. However, currently the normalization tools provided with this package are focused on array-based expression data, array-based (Illumina) expression data, and preprocessed RNA-seq data (e.g. gene or transcript level quantified data) or (GC)-RMA processed Affymetrix data. 

> Please format your expression data in a simple tab separated text file. The format of this file is described here: [Phenotype file, covariate file] (https://github.com/molgenis/systemsgenetics/wiki/File%20descriptions#phenotype-file-covariate-file).

eQTL mapping will require an annotation of the probes/traits/genes in your `traitfile`. We store this annotation in a separate file. The format of this file is described here: [Probe annotation file](https://github.com/molgenis/systemsgenetics/tree/master/eqtl-mapping-pipeline#probe-annotation-file). 

????? 
Example (which to use)



## Step 2 - Preparation of genotype data ///PROBABLY NOT USE IN SC-EQTLGen ///
Our software is able to use both unimputed called genotypes, as well as imputed genotypes and their dosage values. The software, however, requires these files to be in [TriTyper](https://github.com/molgenis/systemsgenetics/wiki/File%20descriptions#trityper-genotype-data) format. We provide [Genotype Harmonizer](https://github.com/molgenis/systemsgenetics/wiki/Genotype-Harmonizer) to harmonize and convert your genotype files. However, we first need to calculate MDS components to correct the expression data for population stratification.

### Step 2A - Correction for population stratification.

You will need to correct the expression data for 4 MDS components during the gene expression normalization step. First we need to get our data into the PLINK format. It is recommend to use the binary PLINK format and you should therefore have these files: mydata.bed, mydata.fam and mydata.bim. 

:pushpin: Note: this step should be performed using the **nonimputed** **autosomal** SNPs. If you run into problems feel free to contact patrickdeelen&nbsp;@&nbsp;gmail.com for advice. It is also recommended to use pruned results. Please have a look at the PLINK manual (http://zzz.bwh.harvard.edu/plink/summary.shtml#prune) on how to obtain this.

Because PLINK uses complete linkage agglomerative clustering based on pairwise identity-by-state (IBS) distance, we first need to execute this command:

`plink --bfile mydata --genome` which creates the file plink.genome. 

This file will have as many rows as there are unique pairs of individuals in the sample. For large samples with thousands of individuals, this file will take a considerable time to generate. 

To obtain these MDS components, you can use a simple command using the PLINK tool to create a multidimensional scaling matrix. The command line will look like this:

`plink --bfile mydata --read-genome plink.genome --cluster --mds-plot 4`

This command creates the file plink.mds which contains one row per individual with the following fields:

* FID - Family ID;
* IID - Individual ID;
* SOL - Assigned solution code;
* C1 - Position on first dimension;
* C2 - Position on second dimension;
* C3 - Position on third dimension;
* C4 - Position on fourth dimension;

You can find more information on [PLINK website](http://zzz.bwh.harvard.edu/plink/strat.shtml)

:white_check_mark: Please upload your log file to the central server.

### Step 2B - Convert data to the TriTyper fileformat.
For the eQTL mapping the data needs to be in TriTyper format. Using [GenotypeHarmonizer](https://github.com/molgenis/systemsgenetics/wiki/Genotype%20Harmonizer%20Download) one can harmonize and convert genotype formats. In this step we will directly harmonize, filter and convert the genotype data. The data is harmonized to be matched to the [GIANT release of 1000G](ftp://share.sph.umich.edu/1000genomes/fullProject/2012.03.14/GIANT.phase1_release_v3.20101123.snps_indels_svs.genotypes.refpanel.ALL.vcf.gz.tgz). You can either run this step per each chromosome separately or for all chromosomes at once.

:exclamation: **Important:** If you are using imputed genotypes, make sure to use as an input format a file that contains the probabilities or dosages and not just genotype calls. In case of doubt please contact patrickdeelen&nbsp;@&nbsp;gmail.com

:pushpin: Note: please make sure to use verion 1.4.6, 1.4.7 or 1.4.9 of the Genotype Harmoinzer.

`java -Xmx10g -Xms10g -jar ./GenotypeHarmonizer.jar -i {locationOfInputData} -I {InputType} -o {Outputlocation} -O TRITYPER -r {locationOf1000G-GiantVcfs} --refType VCF_FOLDER --update-id -cf 0.95 -hf 0.0001 -mf 0.01 -mrf 0.5 -ip 0`

Input arguments: `-i` location of the input data (without extension), `-I` [input type](https://github.com/molgenis/systemsgenetics/wiki/Genotype-Harmonizer#--inputetype---reftype-options), `-o` output location, `-O` output type TRITYPER, `-r` location of the reference data, `--refType` type of reference data. See the Genotype Harmonization manual for further [details](https://github.com/molgenis/systemsgenetics/wiki/Genotype-Harmonizer#arguments-overview) on the input flags. 

Note: it is not recommended to exclude samples at this step. This can easily be done at a later stage using the genotype to expression coupling file. Having all samples will help resolve possible sample mixups in step 4 more accurately.

:white_check_mark: Please upload your log files to the FTP server.

If you ran the GenotypeHarmonizer per chromosome, you now need to merge all TriTyper folders per chromosome to one TriTyper folder containig data from all chromosomes. By using the following command you merge the individual TriTyper folders.

`java -Xmx2g -Xms2g -jar ./eqtl-mapping-pipeline.jar --imputationtool --mode concat --in {folder1;folder2;folder3;ETC} --out {OutputFolder} `
 
Input arguments:`--in` is a semicolon-separated list of input TriTyper folders with information per chromosome, `--out` is the output location of the merged TriTyper data. Note: in case of problems try putting quotes (`"`) around your list of input folders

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

## Step 3 - Running sc-eQTL mapping pipeline 

/// explanation about snakemake file each variable and rule


## Step 4 - Result observation and postprocessing

// post-processing results explanation 

## Step 3 - Data upload  



