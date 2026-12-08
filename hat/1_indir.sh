#!/bin/bash
# ADIM 1: Referans genomu, kişinin okumalarını ve doğru cevap listesini indir.
set -e; source hat/ayarlar.sh

echo "1a) Referans: referansın yalnızca $KROMOZOM kromozomu"
curl -sL $REF_URL | zcat | awk -v k=">$KROMOZOM" '/^>/{y=($1==k)} y' > $V/referans.fa
samtools faidx $V/referans.fa
cut -f1,2 $V/referans.fa.fai > $S/referans_bilgi.tsv

echo "1b) Kişinin okumaları: HG002, Illumina NovaSeq, ~35x, bölge $OKUMA_BOLGE"
# Uzak dosyadan yalnızca bu bölgeyi okuyoruz; kopya (duplicate) ve ikincil hizalamalar atılır.
samtools view -b -F 0xF00 $OKUMA_URL $OKUMA_BOLGE > $V/ham.bam
# Okumaları hizalamasından çıkarıp ham hale (FASTQ) getiriyoruz: makinenin çıktısı gibi
samtools collate -Ou $V/ham.bam $V/tmp | samtools fastq -1 $V/okuma_1.fq.gz -2 $V/okuma_2.fq.gz -s /dev/null -0 /dev/null -
rm -f $V/ham.bam
echo -e "okuma_cifti\t$(( $(zcat $V/okuma_1.fq.gz | wc -l) / 4 ))" > $S/okuma_bilgi.tsv

echo "1c) Doğru cevap listesi (GIAB)"
curl -sL -o $V/dogru.vcf.gz $GIAB/$DOGRU_VCF
curl -sL -o $V/dogru.vcf.gz.tbi $GIAB/$DOGRU_VCF.tbi
curl -sL -o $V/dogru.bed $GIAB/$DOGRU_BED
