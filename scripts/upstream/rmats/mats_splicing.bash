#!/bin/bash
#SBATCH -p workq
#SBATCH -t 02-00:00:00 #Acceptable time formats include "minutes", "minutes:seconds", "hours:minutes:seconds", "days-hours", "days-hours:minutes" and "days-hours:minutes:seconds". 
#SBATCH --cpus-per-task 4
#SBATCH --mem=60G
#SBATCH --output=/home/adufour/work/logs/rmats.log

#Load modules
#Need Miniconda3
module load devel/Miniconda/Miniconda3

module load bioinfo/rMATS_turbo/4.2.0

cd ~/work/

run_rmats --b1 /home/adufour/work/table/emma/mats_control_line_1.txt \
            --b2 /home/adufour/work/table/emma/mats_patient_line.txt \
            --gtf /work/project/fragencode/workspace/umr_1141/Emma/genome/sgdb_only_chr_Homo_sapiens_ens105.gtf \
            -t single \
            --readLength 68 \
            --anchorLength 1 \
            --tstat 4 \
            --nthread 4 \
            --od /work/project/fragencode/workspace/umr_1141/Emma/rmast/ctr_1_vs_patient \
            --tmp /work/project/fragencode/workspace/umr_1141/Juliette/results/tmp

rm -rf /work/project/fragencode/workspace/umr_1141/Juliette/results/tmp

run_rmats --b1 /home/adufour/work/table/emma/mats_control_line_1.txt \
            --b2 /home/adufour/work/table/emma/mats_control_line_2.txt \
            --gtf /work/project/fragencode/workspace/umr_1141/Emma/genome/sgdb_only_chr_Homo_sapiens_ens105.gtf \
            -t single \
            --readLength 68 \
            --anchorLength 1 \
            --tstat 4 \
            --nthread 4 \
            --od /work/project/fragencode/workspace/umr_1141/Emma/rmast/ctr_1_vs_ctr_2 \
            --tmp /work/project/fragencode/workspace/umr_1141/Juliette/results/tmp

rm -rf /work/project/fragencode/workspace/umr_1141/Juliette/results/tmp

run_rmats --b1 /home/adufour/work/table/emma/mats_control_line_2.txt \
            --b2 /home/adufour/work/table/emma/mats_patient_line.txt \
            --gtf /work/project/fragencode/workspace/umr_1141/Emma/genome/sgdb_only_chr_Homo_sapiens_ens105.gtf \
            -t single \
            --readLength 68 \
            --anchorLength 1 \
            --tstat 4 \
            --nthread 4 \
            --od /work/project/fragencode/workspace/umr_1141/Emma/rmast/ctr_2_vs_patient \
            --tmp /work/project/fragencode/workspace/umr_1141/Juliette/results/tmp

rm -rf /work/project/fragencode/workspace/umr_1141/Juliette/results/tmp