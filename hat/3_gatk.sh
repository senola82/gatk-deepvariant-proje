#!/bin/bash
# ADIM 3: GATK HaplotypeCaller + GATK'nın önerdiği sert filtreler.
set -e; source hat/ayarlar.sh
B=$(cat $S/bolge.txt)
D="docker run --rm -v $PWD:/w -w /w $GATK"

$D gatk CreateSequenceDictionary -R $V/referans.fa 2> /dev/null || true
T0=$(date +%s)
# -bamout: GATK'nın bölgeyi yeniden birleştirdiği (haplotip) okumalar, arayüzde göstermek için
$D gatk --java-options -Xmx6g HaplotypeCaller -R $V/referans.fa -I $V/hizali.bam -L $B \
   -O $S/gatk_ham.vcf.gz --native-pair-hmm-threads $IS 2> $S/gatk.log
zaman gatk_haplotypecaller $(( $(date +%s) - T0 ))

T0=$(date +%s)
# SNP ve INDEL'e ayrı eşikler (GATK Best Practices "hard filtering")
$D bash -c "
gatk SelectVariants -V $S/gatk_ham.vcf.gz -select-type SNP -O $V/snp.vcf.gz
gatk SelectVariants -V $S/gatk_ham.vcf.gz -select-type INDEL -select-type MIXED -O $V/indel.vcf.gz
gatk VariantFiltration -V $V/snp.vcf.gz -O $V/snp_f.vcf.gz \
  -filter 'QD < 2.0' --filter-name QD2 -filter 'QUAL < 30.0' --filter-name QUAL30 \
  -filter 'SOR > 3.0' --filter-name SOR3 -filter 'FS > 60.0' --filter-name FS60 \
  -filter 'MQ < 40.0' --filter-name MQ40 -filter 'MQRankSum < -12.5' --filter-name MQRankSum-12.5 \
  -filter 'ReadPosRankSum < -8.0' --filter-name ReadPosRankSum-8
gatk VariantFiltration -V $V/indel.vcf.gz -O $V/indel_f.vcf.gz \
  -filter 'QD < 2.0' --filter-name QD2 -filter 'QUAL < 30.0' --filter-name QUAL30 \
  -filter 'FS > 200.0' --filter-name FS200 -filter 'ReadPosRankSum < -20.0' --filter-name ReadPosRankSum-20
gatk MergeVcfs -I $V/snp_f.vcf.gz -I $V/indel_f.vcf.gz -O $S/gatk_filtreli.vcf.gz
" 2>> $S/gatk.log
zaman gatk_filtre $(( $(date +%s) - T0 ))
