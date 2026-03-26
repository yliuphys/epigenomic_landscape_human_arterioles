#!/bin/bash

#SBATCH --job-name=CHiCAGO_step3_mosdepth

#SBATCH --ntasks=1

#SBATCH --nodes=1

#SBATCH --cpus-per-task=17            

#SBATCH --mem=50gb                    

#SBATCH --time=5:00:00   

#SBATCH --partition=standard

#SBATCH --account=???
#SBATCH --mail-user=???   

# this is to get coverage depth for the probe target region
#mind mosdepth is a python package. I have already install a python env on HPC server with name of py37_mosdepth 


#https://dovetail-capture.readthedocs.io/en/latest/library_qc.html

###mind we have to run the following code line by line in interactive mode

#mind you need both of the .PT.bam and its index file .PT.bam.bai in the folder

interactive -a mliang1

module load python

conda activate py37_mosdepth

mosdepth -t 16 -b h_probes_v1.0.bed -x huEVRVCMCA_probes -n huEVRVCMCA_mapped.PT.bam


#once finish, run like

#head -1 NSC_rep1_probes.mosdepth.summary.txt;tail -2 NSC_rep1_probes.mosdepth.summary.txt 

#to get the 4th column to calculate the enrichment fold
