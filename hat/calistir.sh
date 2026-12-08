#!/bin/bash
# Bütün adımları sırayla çalıştırır (GitHub'ın Linux makinesinde).
# Kullanım: SENARYO=makale bash hat/calistir.sh   ya da   SENARYO=guncel bash hat/calistir.sh
set -e; cd "$(dirname "$0")/.."
source hat/ayarlar.sh; rm -f $S/sureler.tsv
echo "Senaryo: $SENARYO"
for a in 1_indir 2_hizala 3_gatk 4_deepvariant 5_karsilastir 6_resimler; do
  echo "===== $a ($(date +%H:%M:%S))"; bash hat/$a.sh
done
echo "Bitti."
