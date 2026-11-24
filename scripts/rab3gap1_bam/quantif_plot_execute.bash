#!/bin/bash
#SBATCH -p workq
#SBATCH -t 02-00:00:00 #Acceptable time formats include "minutes", "minutes:seconds", "hours:minutes:seconds", "days-hours", "days-hours:minutes" and "days-hours:minutes:seconds". 
#SBATCH --cpus-per-task 4
#SBATCH --mem=60G
#SBATCH --output=/home/adufour/work/logs/quantif.log

#Load modules
#Need Miniconda3
module load bioinfo/Bcftools/1.21
module load bioinfo/samtools/1.23
module load bioinfo/bedtools/2.31.1

source /home/adufour/.bashrc
source activate pyscenic

cd ~/work/

/home/adufour/work/scripts/emma/quantif_plot.bash /home/adufour/work/table/emma/samplesheet_bam_files.tsv /work/project/fragencode/workspace/plus4pigs/data/genomes_and_annotations/Homo_sapiens/Homo_sapiens.GRCh38.dna.toplevel.fa /work/project/fragencode/workspace/umr_1141/Emma/genome/sgdb_only_chr_Homo_sapiens_ens105.gtf