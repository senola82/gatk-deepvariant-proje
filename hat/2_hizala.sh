#!/bin/bash
# ADIM 2: Okumaları seçilen referansa hizala (BWA-MEM) ve çalışılacak bölgeyi belirle.
set -e; source hat/ayarlar.sh

T0=$(date +%s)
bwa index $V/referans.fa 2> /dev/null
# @RG satırı: GATK ve DeepVariant okumaların hangi kişiye ait olduğunu buradan bilir
bwa mem -t $IS -R '@RG\tID:HG002\tSM:HG002\tPL:ILLUMINA' $V/referans.fa $V/okuma_1.fq.gz $V/okuma_2.fq.gz 2> /dev/null \
  | samtools sort -@ $IS -o $V/hizali.bam -
samtools index $V/hizali.bam
zaman hizalama $(( $(date +%s) - T0 ))
samtools flagstat $V/hizali.bam > $S/hizalama_ozeti.txt

# Okumalar referansta nereye düştü? Kenarlarda kapsama yarım kalır, iki uçtan 100 kb kırpıyoruz.
samtools view -q 20 $V/hizali.bam | cut -f4 | sort -n > $V/konumlar.txt
N=$(wc -l < $V/konumlar.txt)
BAS=$(sed -n "$(( N / 20 ))p" $V/konumlar.txt)
SON=$(sed -n "$(( N * 19 / 20 ))p" $V/konumlar.txt)
echo "$KROMOZOM:$(( BAS + 100000 ))-$(( SON - 100000 ))" > $S/bolge.txt
echo "Çalışılan bölge (referans koordinatı): $(cat $S/bolge.txt)"

# Doğru cevap listesini bu bölgeyle sınırla
B=$(cat $S/bolge.txt); C=${B%%:*}; R=${B#*:}
awk -v c=$C -v s=${R%-*} -v e=${R#*-} 'BEGIN{OFS="\t"} $1==c && $3>s && $2<e {if($2<s)$2=s; if($3>e)$3=e; print}' $V/dogru.bed > $S/dogru_bolge.bed
bcftools view -R $S/dogru_bolge.bed -Oz -o $S/dogru.vcf.gz $V/dogru.vcf.gz && tabix -f $S/dogru.vcf.gz
