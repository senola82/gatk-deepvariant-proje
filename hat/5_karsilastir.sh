#!/bin/bash
# ADIM 5: Üç sonucu doğru cevap listesiyle karşılaştır (hap.py, GIAB/GA4GH'nin standart aracı).
set -e; source hat/ayarlar.sh
for ad in gatk_ham gatk_filtreli deepvariant; do
  docker run --rm -v $PWD:/w -w /w $HAPPY /opt/hap.py/bin/hap.py \
    $S/dogru.vcf.gz $S/$ad.vcf.gz -f $S/dogru_bolge.bed -r $V/referans.fa \
    -o $S/happy_$ad --engine=vcfeval --threads $IS > /dev/null 2>&1
  echo "$ad tamam"
done
rm -f $S/happy_*.json $S/happy_*.roc.* $S/happy_*.metrics.json.gz 2>/dev/null || true
