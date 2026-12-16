#!/bin/bash
#===============================================================
# Projeto : indigenas_saude
# Objetivo: unir o WGS (PSI + pops_397) com o painel IAGDP,
#           fasear e gerar os arquivos PLINK para analise
# Entrada : ame.hg38.1315.filtered.chr*.vcf.gz  (WGS)
#           nat.163wgs.1000G.sgdp.hgdp.hg38.{bed,bim,fam}  (IAGDP)
#           samples_merged.txt  (538 individuos de interesse)
# Saida   : analise/06_plink/nat_psi_merged.{bed,bim,fam}
#===============================================================
BASE=/home/lucassintectrs/trab1/indigenas_saude/dataset
FA=/home/lucassintectrs/trab1/dnabr/DNAant/imputado/imputado_filtrado/hg38.fa
WGS=$BASE/ame_psi                 # ame.hg38.1315.filtered.chr*.vcf.gz
IAGDP=$BASE/IAGDP/nat.163wgs.1000G.sgdp.hgdp.hg38
LISTA=$BASE/ame_psi/samples_merged.txt
OUT=$BASE/analise
CHRS="$(seq 1 22)"
NPROC=16
mkdir -p $OUT/{00_wgs,01_iagdp_vcf,02_norm,03_merged,04_filtrado,05_fase,06_plink,meta,log}
cd $OUT || exit 1

# 34 amostras PSI presentes nos dois conjuntos + 35 marcadas Exclude no metadado IAGDP
cat > meta/drop_iagdp.txt <<'FIMLISTA'
LP6005441-DNA_A10
LP6005441-DNA_B10
LP6005442-DNA_A10
LP6005442-DNA_A11
LP6005442-DNA_A12
LP6005442-DNA_B10
LP6005442-DNA_B11
LP6005442-DNA_B12
LP6005442-DNA_C10
LP6005442-DNA_C11
LP6005442-DNA_D10
LP6005442-DNA_D11
LP6005442-DNA_E10
LP6005442-DNA_F10
LP6005442-DNA_F11
LP6005442-DNA_G09
LP6005442-DNA_G10
LP6005442-DNA_G11
LP6005442-DNA_H09
LP6005442-DNA_H10
LP6005442-DNA_H11
LP6005443-DNA_A08
LP6005443-DNA_B08
LP6005443-DNA_C01
LP6005443-DNA_C07
LP6005443-DNA_C08
LP6005443-DNA_D07
LP6005443-DNA_E07
LP6005443-DNA_F08
LP6005443-DNA_G07
LP6005592-DNA_A02
LP6005592-DNA_A04
LP6005592-DNA_B04
LP6005592-DNA_C02
PSI0001
PSI0004
PSI0039
PSI0044
PSI0077
PSI0078
PSI0081
PSI0083
PSI0084
PSI0094
PSI0105
PSI0115
PSI0122
PSI0140
PSI0143
PSI0144
PSI0239
PSI0297
PSI0306
PSI0331
PSI0346
PSI0368
PSI0369
PSI0374
PSI0376
PSI0403
PSI0420
PSI0422
PSI0435
PSI0460
PSI0473
PSI0483
PSI0486
PSI0506
SS6004472
FIMLISTA

echo "=== checando dependencias ==="
for p in plink2 bcftools tabix bgzip; do command -v $p >/dev/null || echo "FALTA: $p"; done
[ -s "$FA" ]     || { echo "FALTA o genoma: $FA"; exit 1; }
[ -s "$FA.fai" ] || { echo "FALTA o indice: $FA.fai"; exit 1; }
[ -s "$LISTA" ]  || { echo "FALTA a lista: $LISTA"; exit 1; }

echo "=== [0/7] extraindo as $(wc -l < $LISTA) amostras do WGS ==="
for c in $CHRS; do
  if [ -s $WGS/psi_sel.chr$c.vcf.gz ]; then
    ln -sf $WGS/psi_sel.chr$c.vcf.gz     00_wgs/psi.chr$c.vcf.gz
    ln -sf $WGS/psi_sel.chr$c.vcf.gz.tbi 00_wgs/psi.chr$c.vcf.gz.tbi
  else
    ( bcftools view -S $LISTA --force-samples -a $WGS/ame.hg38.1315.filtered.chr$c.vcf.gz -Ou \
      | bcftools view -c1 -Oz -o 00_wgs/psi.chr$c.vcf.gz 2>> log/wgs.chr$c.log
      tabix -f 00_wgs/psi.chr$c.vcf.gz ) &
  fi
done; wait
echo "  prontos: $(ls 00_wgs/psi.chr*.vcf.gz 2>/dev/null | wc -l)/23"

echo "=== [1/7] IAGDP -> VCF por cromossomo ==="
for c in $CHRS; do
  ( plink2 --bfile $IAGDP --chr $c --threads 1 --memory 4000 \
      --output-chr chrM --export vcf bgz id-paste=iid --ref-from-fa --fa $FA \
      --out 01_iagdp_vcf/raw.chr$c > log/plink.chr$c.log 2>&1
    tabix -f 01_iagdp_vcf/raw.chr$c.vcf.gz 2>/dev/null
    bcftools view -S ^meta/drop_iagdp.txt --force-samples 01_iagdp_vcf/raw.chr$c.vcf.gz \
      -Oz -o 01_iagdp_vcf/iagdp.chr$c.vcf.gz 2>> log/plink.chr$c.log
    tabix -f 01_iagdp_vcf/iagdp.chr$c.vcf.gz 2>/dev/null
    rm -f 01_iagdp_vcf/raw.chr$c.vcf.gz* ) &
done; wait
echo "  prontos: $(ls 01_iagdp_vcf/iagdp.chr*.vcf.gz 2>/dev/null | wc -l)/23"

echo "=== [2/7] conferencias antes do merge ==="
bcftools view -h 01_iagdp_vcf/iagdp.chr1.vcf.gz | grep -m1 "contig=<ID=chr1" >/dev/null \
  && echo "  nomes de cromossomo: OK (chr1)" || { echo "  ERRO: cromossomos sem o prefixo chr"; exit 1; }
bcftools query -l 01_iagdp_vcf/iagdp.chr1.vcf.gz | sort > meta/ids_iagdp.txt
bcftools query -l 00_wgs/psi.chr1.vcf.gz          | sort > meta/ids_wgs.txt
comm -12 meta/ids_iagdp.txt meta/ids_wgs.txt > meta/ainda_repetidos.txt
echo "  IAGDP: $(wc -l < meta/ids_iagdp.txt) amostras | WGS: $(wc -l < meta/ids_wgs.txt) amostras"
echo "  repetidos entre os dois: $(wc -l < meta/ainda_repetidos.txt) (precisa ser 0)"
[ -s meta/ainda_repetidos.txt ] && { echo "  PARANDO: veja meta/ainda_repetidos.txt"; exit 1; }

echo "=== [3/7] normalizando contra o hg38 ==="
for c in $CHRS; do
  ( bcftools norm -m -any -f $FA -c s 01_iagdp_vcf/iagdp.chr$c.vcf.gz -Ou 2>> log/norm.iagdp.chr$c.log \
    | bcftools view -m2 -M2 -v snps -Oz -o 02_norm/iagdp.chr$c.vcf.gz 2>> log/norm.iagdp.chr$c.log
    tabix -f 02_norm/iagdp.chr$c.vcf.gz 2>/dev/null ) &
  ( bcftools norm -m -any -f $FA -c s 00_wgs/psi.chr$c.vcf.gz -Ou 2>> log/norm.wgs.chr$c.log \
    | bcftools view -m2 -M2 -v snps -Oz -o 02_norm/psi.chr$c.vcf.gz 2>> log/norm.wgs.chr$c.log
    tabix -f 02_norm/psi.chr$c.vcf.gz 2>/dev/null ) &
done; wait
echo "  prontos: $(ls 02_norm/*.vcf.gz 2>/dev/null | wc -l)/46"

echo "=== [4/7] merge (interseccao de sitios) ==="
for c in $CHRS; do
  ( bcftools isec -n=2 -w1 02_norm/iagdp.chr$c.vcf.gz 02_norm/psi.chr$c.vcf.gz \
      -p 03_merged/isec$c -Oz > log/isec.chr$c.log 2>&1
    bcftools query -f '%CHROM\t%POS\n' 03_merged/isec$c/0000.vcf.gz > 03_merged/sites.chr$c.txt
    bgzip -f 03_merged/sites.chr$c.txt && tabix -s1 -b2 -e2 -f 03_merged/sites.chr$c.txt.gz
    bcftools merge -R 03_merged/sites.chr$c.txt.gz \
      02_norm/iagdp.chr$c.vcf.gz 02_norm/psi.chr$c.vcf.gz \
      -Oz -o 03_merged/merged.chr$c.vcf.gz 2>> log/isec.chr$c.log
    tabix -f 03_merged/merged.chr$c.vcf.gz 2>/dev/null
    rm -rf 03_merged/isec$c ) &
done; wait
echo "  prontos: $(ls 03_merged/merged.chr*.vcf.gz 2>/dev/null | wc -l)/23"
echo "  sitios no chr1: $(bcftools index -n 03_merged/merged.chr1.vcf.gz 2>/dev/null)"

echo "=== [5/7] filtros de qualidade ==="
for c in $CHRS; do
  ( bcftools view -i 'F_MISSING<0.05 && MAF>0.01' 03_merged/merged.chr$c.vcf.gz \
      -Oz -o 04_filtrado/filt.chr$c.vcf.gz 2>> log/filt.chr$c.log
    tabix -f 04_filtrado/filt.chr$c.vcf.gz 2>/dev/null ) &
done; wait
echo "  prontos: $(ls 04_filtrado/filt.chr*.vcf.gz 2>/dev/null | wc -l)/23"

echo "=== [6/7] faseamento ==="
if command -v SHAPEIT5_phase_common >/dev/null; then
  for c in $CHRS; do
    ( SHAPEIT5_phase_common --input 04_filtrado/filt.chr$c.vcf.gz --region chr$c \
        --thread 2 --output 05_fase/fase.chr$c.bcf > log/shapeit.chr$c.log 2>&1
      bcftools index -f 05_fase/fase.chr$c.bcf 2>/dev/null ) &
  done; wait
  echo "  prontos: $(ls 05_fase/fase.chr*.bcf 2>/dev/null | wc -l)/23"
  for c in $CHRS; do echo "05_fase/fase.chr$c.bcf"; done > 05_fase/lista.txt
else
  echo "  SHAPEIT5 nao encontrado -- seguindo sem fasear"
  for c in $CHRS; do echo "04_filtrado/filt.chr$c.vcf.gz"; done > 05_fase/lista.txt
fi

echo "=== [7/7] concat + PLINK ==="
bcftools concat -f 05_fase/lista.txt -Oz -o 06_plink/all.vcf.gz --threads $NPROC 2> log/concat.log
tabix -f 06_plink/all.vcf.gz 2>/dev/null
plink2 --vcf 06_plink/all.vcf.gz --double-id --make-bed --threads $NPROC \
  --out 06_plink/nat_psi_merged > log/plink_final.log 2>&1

echo "=== RESUMO ==="
echo "amostras : $(bcftools query -l 06_plink/all.vcf.gz 2>/dev/null | wc -l)"
echo "variantes: $(wc -l < 06_plink/nat_psi_merged.bim 2>/dev/null)"
bcftools query -l 06_plink/all.vcf.gz 2>/dev/null | sort | uniq -d > meta/duplicados_final.txt
echo "IDs repetidos: $(wc -l < meta/duplicados_final.txt) (precisa ser 0)"
echo "saida em: $OUT/06_plink/"
