# GATK ile DeepVariant karşılaştırması (HG002)

**Şenol AKTAŞ** · Hesaplamalı Genomik ve Biyoenformatik dersi

Poplin ve ark. (2018, *Nature Biotechnology*) makalesi, DeepVariant'ın GATK gibi klasik yöntemlerden daha doğru varyant çağırdığını ileri sürüyor.
Bu projede iki aracı aynı kişinin (HG002, GIAB) okumalarıyla iki kurguda çalıştırıp GIAB doğru cevap listesine göre puanladım:

| Senaryo | Referans | Doğru cevap listesi |
|---|---|---|
| `makale` | GRCh37 (hs37d5), makale dönemine benzer | GIAB v3.3.2 |
| `guncel` | T2T-CHM13 v2.0 | GIAB v5.0q |

Okumalar: Illumina NovaSeq ~35x, kromozom 20'nin ~4,3 Mb'lık bölgesi.
**Model eğitmedim.** DeepVariant'ın Google tarafından önceden eğitilmiş WGS modelini kullandım (chr20 o modelin eğitiminde kullanılmadı).

## Klasörler

| Klasör | Ne var | Kim yazdı |
|---|---|---|
| `kod/` | Sonuçları okuyup tablo ve grafik yapan kısa Python kodları | Ben |
| `hat/` | İndirme, hizalama, GATK, DeepVariant, hap.py adımları (Linux + Docker) | Yapay zekâ desteğiyle |
| `simulasyon/` | Sonuçları aşama aşama gösteren tarayıcı arayüzü | Yapay zekâ desteğiyle |
| `sonuc/` | Kendi bilgisayarımda (Windows + WSL + Docker) üretilen gerçek sonuçlar | Otomatik |

## Çalıştırma (Spyder)

`kod/` içindeki dosyaları sırayla açıp **F5**:

1. `1_kiyasla.py`: SNP/INDEL tablosu, F1 ve hata sayısı grafiği
2. `2_konumlar.py`: iki aracın farklı karar verdiği konumlar
3. `3_deepvariant_adimlari.py`: DeepVariant'ın 3 adımı ve sinir ağına giren resmin 7 katmanı

Simülasyon: `simulasyon/gvk.py` aç, F5, konsola `calistir()` yaz (ya da terminalde `python3 simulasyon/gvk.py`). Tarayıcıda http://127.0.0.1:8772 açılır.

## Sonuçları yeniden üretmek

GATK ve DeepVariant Windows'u desteklemediği için analizi Windows bilgisayarımda **WSL (Ubuntu) + Docker** ile çalıştırdım. Ubuntu'da:

```
sudo apt install -y docker.io bwa samtools bcftools tabix python3 curl
sudo SENARYO=makale bash hat/calistir.sh
sudo SENARYO=guncel bash hat/calistir.sh
```

İndirmeler internet hızına göre birkaç saat sürebilir; hesap kısmı birkaç dakika. Aynı adımlar `.github/workflows/kiyas.yml` ile GitHub Actions'ta da çalıştırılabilir.

## İlk bulgular (F1 %)

| Senaryo | Tür | GATK filtresiz | GATK filtreli | DeepVariant |
|---|---|---|---|---|
| makale | SNP | 99,62 | 99,54 | **99,96** |
| makale | INDEL | 99,82 | 99,82 | **99,94** |
| guncel | SNP | **99,10** | 98,52 | 99,03 |
| guncel | INDEL | 95,69 | 95,69 | **96,82** |

İki senaryonun doğru cevap listeleri farklı sürüm olduğu için senaryolar arası doğrudan kıyas yapılmamalı.

## Yapılacaklar
- [ ] Ayrışan konumları tek tek incelemek (okumalara bakmak)
- [ ] Üçüncü senaryo: GRCh37 + GIAB v4.2.1 (aynı referans, yeni liste)
- [ ] Sunum
