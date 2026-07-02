#!/bin/bash
#SBATCH --job-name=nexrad_process
#SBATCH --output=nexrad_process_%j.out
#SBATCH --error=nexrad_process_%j.err
#SBATCH --account=pi-jtwootto
#SBATCH --partition=caslake
#SBATCH --time=36:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=5
#SBATCH --mem=100G
#SBATCH --mail-type=ALL  
#SBATCH --mail-user=bkhowell@rcc.uchicago.edu


cd $SLURM_SUBMIT_DIR

# old R package directory and module load commands for traditional R installation
# module restore stopover_mods 
# export R_LIBS_USER="/project2/jtwootto/mfidino/pkgs_stopover/"

module load apptainer/1.4.1
export APPTAINER_BIND="/project2/jtwootto/mfidino/,${TMPDIR}:/tmp"
apptainer exec ../../../nexrad_process.sif Rscript 2_nexrad_process.R

