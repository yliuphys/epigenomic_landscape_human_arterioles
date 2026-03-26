#!/bin/bash

#SBATCH --job-name=CHiCAGO_step1_samtools_view_sort_forChicago_compatible_bam

#SBATCH --ntasks=1

#SBATCH --nodes=1

#SBATCH --cpus-per-task=17            

#SBATCH --mem=50gb                    

#SBATCH --time=50:00:00   

#SBATCH --partition=standard

#SBATCH --account=???
#SBATCH --mail-user=???   

# this is to run samtools view and sort for the PT.bam file

#https://dovetail-capture.readthedocs.io/en/latest/fastq_to_bam.html



module load samtools

#samtools view -@ 16 -Shu -F huEVRVCMCA_mapped.PT.bam

mkdir ./temp

#samtools sort -n -T ./temp/temp.bam --threads 16 -o huEVRVCMCA.bam


samtools view -@ 16 -Shu -F 2048 NVCMC_combined_mapped.PT.bam | samtools sort -n -T ./temp/temp.bam --threads 16 -o NVCMC_combined_chicago.bam - 
