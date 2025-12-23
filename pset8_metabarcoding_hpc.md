

# Problem Set 8: DNA metabarcoding with dada2

 For this problem set, we're going to build off the publicly available tutorial for [dada2](https://benjjneb.github.io/dada2/tutorial.html) and a tutorial created by [Mike Lee](https://astrobiomike.github.io/amplicon/dada2_workflow_ex#dada2).


## The dataset
We are going to use a subset of amplicon data published [here](https://www.frontiersin.org/articles/10.3389/fmicb.2015.01470/full).


These are samples from an underwater mountain ~3 km down at the bottom of the Pacific Ocean that serves as a low-temperature (~5-10°C) hydrothermal venting site. This amplicon dataset was generated from DNA extracted from crushed basalts collected from the mountain with the goal of broadly characterizing the microbial communities of these deep-sea hydrothermal rocks for the first time.  

The sequencing was done on an Illumina MiSeq platform with 2x300 paired-end sequencing using primers targeting the V4 region of the 16S rRNA gene. 

Due to the large size of NGS data, we're going to work with only ~10% of the full dataset!

There are 20 samples total:   
- 4 extraction “blanks” (nothing added to DNA extraction kit)
- 2 bottom-water samples
- 13 rocks
- 1 biofilm scraped off a rock


In the figure below, overlain on the map are the rock sample collection locations. The panes on the right show examples of the 3 distinct types of rocks collected: 
1) basalts with highly altered, thick outer rinds (>1 cm)  
2) basalts that were smooth, glassy, thin exteriors (~1-2 mm)  
3) one calcified carbonate.  

![Field Site](dorado.png)

#

## Workflow
Here is an overview of the main processing steps we’ll be performing with cutadapt and DADA2:
![Workflow](edna_workflow.png)


Finally, we’ll use R to generate regular flat files for the standard desired outputs of amplicon/marker-gene processing:  
1) a fasta file of our ASVs  
2) a count table  
3) a taxonomy table


#


## Step 1: Processing on Chinook
dada2 is a program run in R, but before we can transition to R, we have to do some preliminary data processing in Chinook.

#

## Step 1
> **Using the 'curl' command, download the required dataset and files to /center1/FISH694/username with the output "dada2_amplicon_ex_workflow.tar.gz"** 
```bash
curl -L -o dada2_amplicon_ex_workflow.tar.gz https://ndownloader.figshare.com/files/28773936
```
> **What do the -o and -L flags tell you?**
```bash

The -o flag allowed us to specify the name that the file would be saved under the file name dada2_amplicon_ex_workflow.tar.gz. The -L allows curl to follow redirects on a website. If the location of the file requires redirecting to download the file, curl will follow the redirect instead of stopping. 
```

> **Next, unzip the tar.gz file and navigate into the new directory (dada2_amplicon_ex_workflow).**
```bash
tar -xzvf dada2_amplicon_ex_workflow.tar.gz

#remove the .gz file

```

>**Are these samples demultiplexed? How can you tell?**
```bash
These samples are demultiplexed. There are two files for each sample, instead of one large file. The files are named with the sample name and then R1 or R2, which indicates that there are separate files for each foward read and each revearse read of each sample.
```

Navigate to the directory you just unzipped.

#
 
Now let's install the program we'll need for adapter trimming, [cutadapt](https://cutadapt.readthedocs.io/en/stable/).

## Step 2
> **Create a mamba environment called 'cutadapt' and install cutadapt**
> **Activate your environment. Which version of cutadapt you are using?**   
```bash

mamba create --name trimtime cutadapt
mamba activate trimtime
cutadapt --version

I am using version 5.2 of cutadapt.

```
> **Finally, take a look at the help page. What is the basic input for paired-end reads?**  
```bash

The basic imput for paired-end reads is as follows:

cutadapt -a ADAPTER_FWD -A ADAPTER_REV -o out.1.fastq -p out.2.fastq reads.1.fastq reads.2.fastq

-o indicates the output for the first read, and -p indicates the output for the second, paired read. The names for the output files to be written to are listed after -o and -p, and the paired reads are listed last. 

The options for trimming single-end reads are used for the foward reads only (-a (trims 3' adapter), -g (trims 5' adapter), -b (trims adapters found anywhere in the read), and -u (removes a specified number of bases from the begining or end of each read)). The reverse reads are modified using the same options but with uppercase letters (-A, -G, -B, AND -U). 

```

#

In your dada2_amplicon_ex_workflow directory there are 20 samples with forward (R1) and reverse (R2) reads with per-base-call quality information, so 40 fastq files (.fq).


It is often helpful to have a file with all the sample names to use for various downstream analyses. Run the code below to make a text file based on the way these sample names are formatted:
```bash
ls *_R1.fq | cut -f1 -d "_" > samples.txt

#Make sure the document was created 
ls

#now view the contents
cat samples.txt
```


## Step 3: Removing primers using [cutadapt](https://cutadapt.readthedocs.io/en/stable/_).
We need to remove the primers from our samples! The primers used for this run are in the “primers.fa” file in our working directory. 


> **Using awk, take a look at the primers.fa file. How many base pairs are your F and R primres?**
```bash
I used https://www.gnu.org/software/gawk/manual/gawk.html to help me with awk.

awk 'NF > 0' primers.fa

# Output:
# forward_primer
# GTGCCAGCMGCCGCGGTAA
# reverse_primer
# GGACTACHVGGGTWTCTAAT
# to count the primer lengths with awk instead of 
# manually I used the following:

awk 'NR==2 {print length($0)}' primers.fa
awk 'NR==4 {print length($0)}' primers.fa


The foward primer is 19bp long and the reverse is 20bp.

```

Cutadapt only operates on one sample at at time, so we’re going to use a bash loop to run it on all of our samples and save a lot of time! If you want to read more, cutadapt has helpful documentation on this [step](https://cutadapt.readthedocs.io/en/stable/recipes.html#trimming-amplicon-primers-from-paired-end-reads).

#

## Step 4
> **First look at a couple of your sequences before trimming off the primers:**  
> **Write the commmand to display only the *first two lines* of the files B4_sub_R1.fq and B4_sub_R2.fq**
> Write the commmand to display only the first two lines of the files B4_sub_R1.fq, B1_sub_R1.fq, B4_sub_R2.fq, and B1_sub_R2.fq
>You should notice that the first 19 base pairs are the same in some of the samples. In which samples are they the same and why?

```bash
awk 'NR<=2' B4_sub_R1.fq
awk 'NR<=2' B1_sub_R1.fq
awk 'NR<=2' B4_sub_R2.fq
awk 'NR<=2' B1_sub_R2.fq
```

>**You should notice that the first 19 base pairs are the same. Why?**
```
The first 19 base pairs of B4_sub_R1.fq and B1_sub_R1.fq match the foward primer, GTGCCAGCMGCCGCGGTAA. The first 19 base pairs of B4_sub_R2.fq and B1_sub_R2.fq match the reverse primer, GGACTACHVGGGTWTCTAAT.
```

>**In Cutadapt, what is the difference between the -a and -A flags?**
```bash
the -a and -A flags both are used to trim primers from the 3' end. However, the lowercase flags are used only for the foward reads and the capitalized flags are applied to the reverse reads.
```

>**Now run cutadapt with the following flags.**
```bash
cutadapt -a ^GTGCCAGCMGCCGCGGTAA...ATTAGAWACCCBDGTAGTCC \
         -A ^GGACTACHVGGGTWTCTAAT...TTACCGCGGCKGCTGGCAC \
         -m 215 -M 285 --discard-untrimmed \
         -o B4_sub_R1_trimmed.fq -p B4_sub_R2_trimmed.fq \
         B4_sub_R1.fq B4_sub_R2.fq

#-m and -M: The minimum read length (-m) and max ( -M) were based roughly on 10% smaller and bigger than would be expected after trimming the primers. Note that these types of settings will be different for data generated with different sequencing, i.e. not 2x300bp reads, and different primers.
```
>**Do you notice anything odd about the basepairs making up the primers? These are purposeful ambiguous base pairs used in primer design. Check out the [IUPAC ambiguity codes](https://www.bioinformatics.org/sms/iupac.html) and explain what bases the following letters code for. Why do you think these codes are used? Provide your answer below.**
```bash
-H: A or C or T
-V: A or C or G
-K: G or T
-B: C or G or T
-W: A or T
-M: A or C

These codes mean that the primers used have a mixture of sequences included, which will have different basepairs at the sites where ambiguity codes are listed. This is likely to provide a greater liklihood that the primers will anneal to the correct site before the barcoding region. Since the samples are eDNA and not for a specific species, the primer mixture needs to have various sequences to increase the liklihood that it will anneal to any species found in the environment.
```

>**What do the other flags mean?**
```bash
 -o is indicating that the output for the first read will be written to the file name B4_sub_R1_trimmed.fq and -p is the flag for the second read to be written to B4_sub_R2_trimmed.fq.
```
# 

Type 'ls' and you should see two new files appear: B4_sub_R1_trimmed.fq and B4_sub_R2_trimmed.fq


>**Type the same command as above to view the first two lines of the trimmed files.** 
> **What do you observe now?**
```bash
awk 'NR<=2' B4_sub_R1_trimmed.fq 
awk 'NR<=2' B4_sub_R2_trimmed.fq 

Cutadapt trimmed 19 basepairs from the read to remove the primer from the first read, and it trimmed 20 basepairs from the second read. This appears to be correct because the reverse primer was 20bp and the foward primer was 19.

```

Note that you only ran 1 sample just now (B4). We are going to use a 'for loop' to run through all of the samples in your directory. Instead of printing everything off onto the terminal window, we are going to redirect the output into a file.

```bash
for sample in $(cat samples.txt)
do

    echo "On sample: $sample"
    
    cutadapt -a ^GTGCCAGCMGCCGCGGTAA...ATTAGAWACCCBDGTAGTCC \
             -A ^GGACTACHVGGGTWTCTAAT...TTACCGCGGCKGCTGGCAC \
             -m 215 -M 285 --discard-untrimmed \
             -o ${sample}_sub_R1_trimmed.fq.gz -p ${sample}_sub_R2_trimmed.fq.gz \
             ${sample}_sub_R1.fq ${sample}_sub_R2.fq \
             >> cutadapt_primer_trimming_stats.txt 2>&1

done
```

Now, type 'ls' and check out your output:
```bash
nano cutadapt_primer_trimming_stats.txt

```

*NB: Not only is the forward primer (GTGCCAGCAGCCGCGGTAA) trimmed off of the forward read at the start, but the reverse complement of the reverse primer (ATTAGATACCCGGGTAGTCC) is trimmed off of the end.*

You can also get a sense of the fraction of reads retained in each sample (column 2) and what fraction of base pairs were retained in each sample (column 3).
```bash
paste samples.txt <(grep "passing" cutadapt_primer_trimming_stats.txt | cut -f3 -d "(" | tr -d ")") <(grep "filtered" cutadapt_primer_trimming_stats.txt | cut -f3 -d "(" | tr -d ")")
```

## Our primers are removed! Now we're ready to switch to R!

>**Download the following from Chinook to a folder on your PC that you can easily call into R or RStudio:**
> 1) all trimmed .fq.gz files  
> 2) the samples.txt file
> 3) the sample_info.tsv file
> 4) the tax-info.RData file

```bash
scp megulbranson@chinook04.alaska.edu:/center1/FISH694/megulbranson/dada2_amplicon_ex_workflow/samples.txt .
scp "megulbranson@chinook04.alaska.edu:/center1/FISH694/megulbranson/dada2_amplicon_ex_workflow/*_trimmed.fq.gz" \
    .
scp "megulbranson@chinook04.alaska.edu:/center1/FISH694/megulbranson/dada2_amplicon_ex_workflow/*_trimmed.fq.gz" \
    .
scp megulbranson@chinook04.alaska.edu:/center1/FISH694/megulbranson/dada2_amplicon_ex_workflow/sample_info.tsv .

scp megulbranson@chinook04.alaska.edu:/center1/FISH694/megulbranson/dada2_amplicon_ex_workflow/tax-info.RData .
```
#

**Continue on with this exercise using the file 'pset8_metabarcoding.Rmd'**
