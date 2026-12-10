# ANI-Benchmarking

## Introduction
This code is being developed to benchmark three genome comparison tools against one another. The selected tools are currently FastANI, skani, and MASH. FastANI and skani produce percent identities, while MASH produces a value between 0-1. MASH results can be converted into a comparable percentage with simple math. 


## About the Pipeline
This pipeline was originally written for the Loyola Bioinformatics Program Advanced Bioinformatics Class. 
The pipeline begins with a config. zone. Here you can set various parameters. The seed can be adjusted for replicated results. 
There are three types of genome comparison tools included in the pipeline, FastANI, skani, and MASH. All of these tools are easily accessible by conda, making the pipeline relatively simple to set up. The pipeline operated on subsampling, in which selected genomes are subsampled, trimmed and assembled. This is due to the ever-shifting classifications of bacteria. Rather than comparing genomes to a reference, where both are liable to be reclassified, this relies on the subsamples always being reliably compared to its parent genome as intra-genome comparisons. Additionally, inter-genomes comparisons are conducted between subsamples and the subsamples of all other genomes. The system that pulls tsvs from NCBI genome finder is hopefully pulling the most accurate classifications as possible.  

## Clone This Repository

First, check that git is installed in your environment
```Bash
git --version
```
Next, navigate to the directory you plan to work in
```Bash
cd /path/to/directory/or/folder
```
Finally, clone this repository in your working directory
```Bash
git clone git@github.com:msteiling10/ANI-Benchmarking.git
```

## Begin Install of Necessary Tools
To install necessary tools, the conda_maker.yml can be uploaded to the working directory. Then the text file, conda_maker_code.txt can be opened and the text copied and pasted into the terminal to install all tools. Additionally, you might need to install python pandas and python biopython. This can be done with the following code run in the terminal:

```bash
pip install pandas
pip install biopython
```

You can check versions via these examples pasted in the terminal:

```bash
fastani --version
mash --version
skani --version 
```

Ensure the conda envrionment is activated, this code is available in the <ins>conda_maker_code.txt</ins> and can be copied and pasted into the terminal. This should allow necessary tools to be downloaded in an easy and streamlined manner. You should see a change in your terminal when activated. 

## Basics to Run Code:

A TSV must be downloaded from the NCBI Genome Website -- https://www.ncbi.nlm.nih.gov/datasets/genome/
Start by searching for the organism needed. There should be an option to select columns to the right of the data. The download button to the top left should allow you to select tsv. 

Ensure the following headers are included in the tsv:
Assembly\
BioSample\
GenBank\
Level\
RefSeq\
Release date\
Sequencing technology\
Submitter\
Annotation\
CheckM completeness (%)\
CheckM contamination (%)\
Scaffolds\
Size (Mb)


### Upload the TSV to the working directory.
In CONFIGURATION ZONE of the ANI Pipeline add the path of the tsv and the name of the organism for outfiles. 

Running the code can be done with the following command:
```Bash
python ANI_Benchmarker.py
```
Depending on you computing power, this pipeline might take a significant portion of time to assemble the genomes. I would recommend running this pipeline in screen or with nohup.
```Bash
nohup python ANI_Benchmarker.py
```

### Run the Statistics Pipeline
To analyze the data produced by the ANI benchmarking pipeline, the outfile path can be added to the stats code in the configuration zone. Additionally, other configuration options are available as the top of the stats pipeline. Several graphs will be produced, such as a graph of average time by tool, and kernel density estimates of ANI values for intra, inter, and all-against-all genome comparisons. To run, see snippet below:
```Bash
nohup python ANI_Statistics_Runner.py
```
