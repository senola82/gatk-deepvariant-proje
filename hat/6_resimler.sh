#!/bin/bash
# ADIM 6: Arayüz için örnek konumlar: hatalı konumların hepsi + 60 doğru konum.
# Bu konumlar için DeepVariant'ın sinir ağına giren resimleri ve küçük bir okuma dosyası çıkarılır.
set -e; source hat/ayarlar.sh
python3 hat/konum_sec.py $S > $S/secilen.vcf
grep -v '^#' $S/secilen.vcf | awk '{s=$2-150; if(s<1)s=1; print $1"\t"s"\t"$2+150}' > $V/pencere.bed
samtools view -b -L $V/pencere.bed $V/hizali.bam > $S/ornek_okumalar.bam && samtools index $S/ornek_okumalar.bam
mkdir -p $S/resim
docker run --rm -v $PWD:/w -w /w $DEEPVARIANT bash -c "
for f in $V/dv_ara/make_examples.tfrecord-*-of-*.gz; do
  /opt/deepvariant/bin/show_examples --examples=\$f --example_info_json=\$f.example_info.json --vcf=$S/secilen.vcf --output=$S/resim/r
done" > /dev/null 2>&1 || echo "resim çıkarılamadı"
# dosya adlarındaki : | > karakterleri Windows'ta sorun çıkarır
for f in $S/resim/*; do n=$(basename "$f" | tr ':|>' '__-'); [ "$n" = "$(basename "$f")" ] || sudo mv "$f" "$S/resim/$n" 2>/dev/null || mv "$f" "$S/resim/$n"; done
echo "resim sayısı: $(ls $S/resim | wc -l)"
