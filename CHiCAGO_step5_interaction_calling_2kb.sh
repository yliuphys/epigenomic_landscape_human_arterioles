#!/bin/bash

#SBATCH --job-name=CHiCAGO_step5_interaction_calling

#SBATCH --ntasks=1

#SBATCH --nodes=1

#SBATCH --cpus-per-task=1            

#SBATCH --mem=50gb                    

#SBATCH --time=5:00:00   

#SBATCH --partition=standard

#SBATCH --account=???
#SBATCH --mail-user=???   


#https://dovetail-capture.readthedocs.io/en/latest/interactions.html#chiout
#mind we install the CHicago pacakge on home directory

module load bedtools2/2.29.2

module load R

Rscript /home/u27/yongliu/chicago/chicagoTools/runChicago.R --design-dir ./h_2kDesingFiles --cutoff 5 --export-format interBed,washU_text,seqMonk,washU_track ./2kb_chinput_NVCMC_combined/2kb_chinput_NVCMC_combined.chinput NVCMC_combined_2kb_chicago_calls

