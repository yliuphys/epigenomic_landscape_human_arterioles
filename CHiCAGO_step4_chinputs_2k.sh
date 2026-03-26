#!/bin/bash

#SBATCH --job-name=CHiCAGO_step4_chinputs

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

bam2chicago.sh ./NVCMC_combined_chicago.bam ./h_2kDesingFiles/pooled_2kb_120bp.baitmap ./h_2kDesingFiles/digest2kb_pooled120bp.rmap 2kb_chinput_NVCMC_combined

