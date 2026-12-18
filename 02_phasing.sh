#!/bin/bash
cd ~/trab1/indigenas_saude/dataset/analise
PC=$HOME/miniforge3/envs/shapeit5/bin/SHAPEIT5_phase_common
for f in 04_filtrado/filt.chr*.vcf.gz; do
  c=$(basename $f .vcf.gz | sed 's/filt.chr//')
  M=$HOME/mapas_hg38/chr$c.gmap.gz
  [ -f $f.tbi ] || [ -f $f.csi ] || bcftools index -f $f
  ( $PC --input $f --region chr$c --map $M --thread 4 \
      --output 05_fase/fase.chr$c.bcf > log/shapeit.chr$c.log 2>&1
    bcftools index -f 05_fase/fase.chr$c.bcf ) &
  while [ $(jobs -r | wc -l) -ge 4 ]; do sleep 30; done
done; wait
ls 05_fase/fase.chr*.bcf | sort -V > 05_fase/lista.txt
echo "prontos: $(wc -l < 05_fase/lista.txt)/23"
bcftools concat -f 05_fase/lista.txt -Oz -o 06_plink/all_fase.vcf.gz --threads 16
bcftools index -f 06_plink/all_fase.vcf.gz
echo FIM
