#!/bin/bash

#SBATCH --job-name=CHiCAGO_step2_samtools_view_on_target_read_pair

#SBATCH --ntasks=1

#SBATCH --nodes=1

#SBATCH --cpus-per-task=1            

#SBATCH --mem=50gb                    

#SBATCH --time=5:00:00   

#SBATCH --partition=standard

#SBATCH --account=???
#SBATCH --mail-user=???   

# this is to check reads pair that is on target of the probe

#https://dovetail-capture.readthedocs.io/en/latest/library_qc.html



module load samtools


samtools view NVCMC_combined_mapped.PT.bam -L h_probes_v1.0.bed -@ 16|awk -F "\t" '{print "@"$1}'|sort -u|wc -l > on_target_rate.txt


