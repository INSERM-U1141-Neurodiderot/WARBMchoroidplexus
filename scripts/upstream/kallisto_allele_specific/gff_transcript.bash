module load bioinfo/gffread/0.12.6
module load bioinfo/kallisto/0.50.1

python3 /home/adufour/work/scripts/duplicate_transcripts_ensg_00000115839.py /work/project/fragencode/workspace/umr_1141/Emma/sgdb_only_chr_Homo_sapiens_ens105.gtf /work/project/fragencode/workspace/umr_1141/Emma/sgdb_only_chr_Homo_sapiens_ens105_with_PA_MA.gtf

gffread -F -w transcriptome.fa -g /work/project/fragencode/workspace/plus4pigs/data/genomes_and_annotations/Homo_sapiens/Homo_sapiens.GRCh38.dna.toplevel.fa /work/project/fragencode/workspace/umr_1141/Emma/sgdb_only_chr_Homo_sapiens_ens105_with_PA_MA.gtf

python3 /home/adufour/work/scripts/apply_coding_mutation_v2.py \
  --gtf /work/project/fragencode/workspace/umr_1141/Emma/sgdb_only_chr_Homo_sapiens_ens105_with_PA_MA.gtf \
  --fasta transcriptome.fa \
  --gene ENSG00000115839 \
  --suffix _PA \
  --cpos 68 \
  --from G --to A \
  --outfa transcriptome_mutated.fa \
  --report mutation_report.tsv

kallisto index -i transcriptome.idx transcriptome_mutated.fa

kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_patient-cells-3-a.fastq.gz
kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_patient-cells-3-b.fastq.gz
kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_patient-cells-4-a.fastq.gz
kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_patient-cells-4-b.fastq.gz
kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_patient-cells-5-a.fastq.gz
kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_patient-cells-5-b.fastq.gz
kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_control-cell-line1-1-a.fastq.gz
kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_control-cell-line1-1-b.fastq.gz
kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_control-cell-line1-4-a.fastq.gz
kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_control-cell-line1-4-b.fastq.gz
kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_control-cell-line1-5-a.fastq.gz
kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_control-cell-line1-5-b.fastq.gz
kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_control-cell-line2-1-a.fastq.gz
kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_control-cell-line2-1-b.fastq.gz
kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_control-cell-line2-4-a.fastq.gz
kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_control-cell-line2-4-b.fastq.gz
kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_control-cell-line2-5-a.fastq.gz
kallisto quant -i transcriptome.idx -o patient_cells_3a -b 100 --single -l 90 -s 20 /work/project/fragencode/workspace/umr_1141/Emma/reads_control-cell-line2-5-b.fastq.gz