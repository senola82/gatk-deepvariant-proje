#!/bin/bash
# ADIM 4: DeepVariant. Hazır eğitilmiş WGS modeli kullanılır (biz eğitmiyoruz).
# Model HG002 dahil GIAB örnekleriyle eğitildi ama chr20-22 eğitimde hiç kullanılmadı: chr20 model için yeni veri.
set -e; source hat/ayarlar.sh
B=$(cat $S/bolge.txt)
T0=$(date +%s)
# --disable_small_model: 1.8'den beri gelen hızlı ön model kapalı; makaledeki gibi her aday resme çevrilip sinir ağına girer
docker run --rm -v $PWD:/w -w /w $DEEPVARIANT /opt/deepvariant/bin/run_deepvariant \
  --model_type=WGS --ref=$V/referans.fa --reads=$V/hizali.bam --regions=$B \
  --output_vcf=$S/deepvariant.vcf.gz --intermediate_results_dir=$V/dv_ara \
  --disable_small_model=true --num_shards=$IS > $S/deepvariant.log 2>&1
zaman deepvariant $(( $(date +%s) - T0 ))
