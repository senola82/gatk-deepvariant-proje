# GATK ve DeepVariant Karşılaştırması – Proje Raporu

**Şenol AKTAŞ** · Hesaplamalı Genomik ve Biyoenformatik

## 1. Amaç

Poplin ve ark. (2018) DeepVariant'ı tanıttıkları makalede, derin öğrenmeye dayalı bu yöntemin GATK gibi klasik istatistiksel yöntemlerden daha doğru varyant çağırdığını gösterdi. Bu projede iki aracı aynı kişinin verisi üzerinde çalıştırıp GIAB doğru cevap listesine göre puanladım. Karşılaştırmayı iki kurguda yaptım:

| Senaryo | Referans genom | Doğru cevap listesi | Neden |
|---|---|---|---|
| `makale` | GRCh37 (hs37d5) | GIAB v3.3.2 | Makalenin dönemine benzer kurgu |
| `guncel` | T2T-CHM13 v2.0 | GIAB v5.0q | En güncel referansla sonuç değişiyor mu |

## 2. Veri

- **Kişi:** HG002 (GIAB'ın referans örneklerinden biri)
- **Okumalar:** Illumina NovaSeq, PCR-free, yaklaşık 35x. Google'ın DeepVariant örnek verisindeki kromozom 20 okumaları. 576.898 okuma çifti.
- **Bölge:** Kromozom 20'nin yaklaşık 4,3 milyon bazlık kısmı
  - GRCh37: 20:10.331.457–14.625.987
  - T2T: chr20:10.393.435–14.695.188
- **Doğru cevap listesi:** GIAB'ın birçok teknolojiyle doğruladığı varyantlar. Bölgede GRCh37'de 5.782, T2T'de 6.111 doğru varyant var.

## 3. Yöntem

### 3.1 İş akışı

GATK ve DeepVariant Linux'ta Docker ile çalışıyor; kendi bilgisayarımda çalıştırmak zordu. Bu yüzden betikleri GitHub Actions'ta çalıştırdım. Actions'ta "Run workflow" seçilince GitHub bir Linux makine açıyor ve `hat/` klasöründeki 6 betiği sırayla yürütüyor. İki senaryo aynı anda çalışıyor ve toplam yaklaşık 11 dakika sürüyor. Sonuçları GitHub kendisi `sonuc/` klasörüne kaydediyor.

| Adım | Betik | Program | Süre (GRCh37) |
|---|---|---|---|
| 1. İndirme | `1_indir.sh` | – | – |
| 2. Hizalama | `2_hizala.sh` | BWA-MEM, samtools | 87 sn |
| 3. GATK | `3_gatk.sh` | GATK 4.6.2.0 HaplotypeCaller + sert filtre | 79 sn |
| 4. DeepVariant | `4_deepvariant.sh` | DeepVariant 1.9.0, hazır WGS modeli | 205 sn |
| 5. Puanlama | `5_karsilastir.sh` | hap.py 0.3.12 | – |
| 6. Resimler | `6_resimler.sh` | DeepVariant show_examples | – |

Okumaların %99,85'i referansa hizalandı. DeepVariant'ın modelini eğitmedim. Google'ın önceden eğittiği WGS modelini kullandım. Kromozom 20 bu modelin eğitiminde kullanılmadığı için model bu bölgeyi ilk kez görüyor.

### 3.2 GATK HaplotypeCaller

GATK okumaların referanstan farklılaştığı aktif bölgeleri buluyor ve buradaki olası dizileri (haplotip) yeniden birleştiriyor. Ardından her okumanın her haplotipe uyma olasılığını hesaplayıp Bayes kuralıyla genotip kararı veriyor. Bu çağrılara GATK'nın önerdiği sert filtreleri uyguladım; örneğin QD < 2, FS > 60, SOR > 3, MQ < 40. İki sonucu da karşılaştırdım: filtresiz (`gatk_ham`) ve filtreli (`gatk_filtreli`).

### 3.3 DeepVariant

DeepVariant üç programdan oluşuyor:

1. **make_examples:** Okumaların referanstan farklı olduğu yerleri aday olarak işaretliyor ve her adayın çevresini bir resme çeviriyor. GRCh37'de 9.465 aday bulundu ve 10.048 resim üretildi (35 sn).
2. **call_variants:** Hazır sinir ağı her resme bakıp üç olasılık veriyor: 0/0 (varyant yok), 0/1 (tek kopyada), 1/1 (iki kopyada). 10.048 resim için 91 sn sürdü.
3. **postprocess_variants:** En yüksek olasılığı genotip kararı olarak VCF dosyasına yazıyor (3 sn).

**Resim nasıl yapılıyor:** Resim 100 satır × 221 sütundan oluşuyor. İlk 5 satır referans dizisi, diğer satırların her biri bir okuma. Aday her zaman tam ortada, 111. sütunda. Bir hücre için 7 bilgi tutuluyor ve her biri ayrı bir gri katman oluyor:

![DeepVariant resminin 7 katmanı](rapor/katmanlar.png)

| Katman | Bilgi | Değer |
|---|---|---|
| 1 | Okunan baz | A=250, G=180, T=100, C=30 |
| 2 | Baz kalitesi | 0–254 |
| 3 | Hizalama kalitesi | 0–254 |
| 4 | İplik yönü | + yön 70, − yön 240 |
| 5 | Okuma varyantı destekliyor mu | evet 255, hayır 152 |
| 6 | Baz referanstan farklı mı | evet 255, hayır 50 |
| 7 | Okuma çiftinin arasındaki mesafe | 0–255 |

Makalede (2018) bu bilgiler tek bir RGB resimde birleştiriliyordu. Kırmızı baz, yeşil kalite, mavi iplik yönüydü. Saydamlık şöyle hesaplanıyordu: (varyantı destekliyorsa 1, değilse 0,6) × (referanstan farklıysa 1, aynıysa 0,2). Aşağıdaki resmi, aynı adayın (20:10.895.512 C→T, 0/1) gerçek katmanlarından bu kuralla çizdim:

![Makaledeki gibi RGB resim](rapor/rgb.png)

### 3.4 Puanlama

Üç çağrı kümesini hap.py ile GIAB listesine göre puanladım:

- **TP:** doğru bulunan varyant
- **FN:** kaçırılan varyant
- **FP:** olmayan yerde "var" denen varyant
- **Duyarlılık** = TP / (TP + FN)
- **Kesinlik** = TP / (TP + FP)
- **F1** = duyarlılık ve kesinliğin harmonik ortalaması

## 4. Uygulama

### 4.1 Klasörler

| Klasör | İçerik |
|---|---|
| `hat/`, `.github/workflows/` | GitHub'da çalışan betikler |
| `sonuc/makale/`, `sonuc/guncel/` | GitHub'ın ürettiği sonuçlar: puan tabloları, VCF dosyaları, çalışma kayıtları, resimler |
| `kod/` | Sonuçları okuyan kısa Python kodları |
| `simulasyon/` | Sonuçları aşama aşama gösteren arayüz |

### 4.2 Kısa kodlar (`kod/`)

Spyder'da açılıp F5 ile çalışıyor.

- `1_kiyasla.py`: hap.py özetlerini okuyor, her senaryo için TP/FN/FP/F1 tablosunu yazıyor ve F1 ile hata sayısı grafiğini çiziyor.
- `2_konumlar.py`: her konumda iki aracın doğru mu yanlış mı bildiğini sayıyor. DeepVariant'ın bilip GATK'nın bilemediği konumları listeliyor.
- `3_deepvariant_adimlari.py`: DeepVariant'ın çalışma kaydından üç adımın sayılarını ve sürelerini okuyor. Bir resmin 7 katmanını ve makaledeki RGB halini gösteriyor.

### 4.3 Simülasyon (`simulasyon/`)

`gvk.py` çalıştırılıp konsola `calistir()` yazılınca tarayıcıda 8 aşamalı bir arayüz açılıyor:

1. Veri
2. GitHub'da çalışma
3. Hizalama
4. GATK
5. DeepVariant: aday bulma, okuma → piksel, resim, sinir ağı, VCF yazma
6. Karşılaştırma
7. Ayrışan konumlar
8. Sonuç

Arayüz yeni bir hesap yapmıyor; `sonuc/` klasöründeki gerçek sonuçları gösteriyor.

![GitHub'da çalışma aşaması](rapor/ekran_github.png)

"Okuma → piksel" aşamasında gerçek bir okumanın aday çevresindeki bazlarının piksele nasıl dönüştüğü tek tek görülüyor:

![Okuma → piksel](rapor/ekran_piksel.png)

"Ayrışan konumlar" aşamasında bir konum seçilince şunlar görülüyor: DeepVariant'ın resmi, sinir ağının olasılıkları, GATK'nın değerleri ve hangi filtreyle elediği. Örneğin 20:12.106.409'da gerçekte varyant yok. GATK "var" dedi (yanlış alarm). DeepVariant bu konumu aday olarak inceledi ve %94,9 olasılıkla "yok" dedi:

![Ayrışan konumlar](rapor/ekran_ayrisan.png)

## 5. Sonuçlar

### 5.1 GRCh37 + GIAB v3.3.2

| Araç | Tür | TP | FN | FP | F1 (%) |
|---|---|---|---|---|---|
| GATK filtresiz | SNP | 4.957 | 12 | 26 | 99,62 |
| GATK filtreli | SNP | 4.930 | 39 | 7 | 99,54 |
| DeepVariant | SNP | 4.966 | 3 | 1 | **99,96** |
| GATK filtresiz | INDEL | 812 | 1 | 2 | 99,82 |
| GATK filtreli | INDEL | 812 | 1 | 2 | 99,82 |
| DeepVariant | INDEL | 813 | 0 | 1 | **99,94** |

![GRCh37 karşılaştırma](rapor/karsilastirma_makale.png)

### 5.2 T2T-CHM13 + GIAB v5.0q

| Araç | Tür | TP | FN | FP | F1 (%) |
|---|---|---|---|---|---|
| GATK filtresiz | SNP | 4.880 | 56 | 33 | **99,10** |
| GATK filtreli | SNP | 4.812 | 124 | 21 | 98,52 |
| DeepVariant | SNP | 4.860 | 76 | 19 | 99,03 |
| GATK filtresiz | INDEL | 1.102 | 73 | 28 | 95,69 |
| GATK filtreli | INDEL | 1.102 | 73 | 28 | 95,69 |
| DeepVariant | INDEL | 1.122 | 53 | 22 | **96,82** |

![T2T karşılaştırma](rapor/karsilastirma_guncel.png)

### 5.3 Konum konum karşılaştırma (GATK filtreli ve DeepVariant)

| | GRCh37 | T2T |
|---|---|---|
| İkisi de doğru | 5.770 | 5.978 |
| Sadece DeepVariant doğru | 41 | 118 |
| Sadece GATK doğru | 1 | 45 |
| İkisi de yanlış | 3 | 97 |

### 5.4 Tekrarlanabilirlik

İş akışı farklı günlerde iki kez çalıştırıldı. Puan tabloları birebir aynı çıktı; sadece süreler makineye göre değişti.

## 6. Tartışma

- **GRCh37'de makalenin iddiası tuttu.** DeepVariant SNP'de 4, INDEL'de 1 hata yaptı. Filtreli GATK SNP'de 46, INDEL'de 3 hata yaptı.
- **GATK'nın sert filtresi gerçek varyantları da eledi.** Filtresiz GATK'nın bulduğu ama filtrenin elediği gerçek SNP sayısı GRCh37'de 27, T2T'de 68. Bunların çoğunu MQ < 40 (hizalama kalitesi) ve SOR > 3 (iplik yanlılığı) filtreleri eledi. Bu yüzden SNP'de filtresiz GATK filtreliden daha iyi sonuç verdi. DeepVariant ise sabit eşik kullanmıyor; aynı bilgileri katman olarak alıp birlikte değerlendiriyor.
- **T2T'de iki aracın da hatası arttı.** DeepVariant INDEL'de önde kaldı, ama SNP'de filtresiz GATK biraz önde. Bu senaryonun doğru cevap listesi (v5.0q) daha zor bölgeleri de içeriyor; bu yüzden iki senaryonun F1 değerleri doğrudan kıyaslanamaz.
- **Sınırlılıklar:** Makale bütün genomu ve eski sürümleri kullanmıştı. Ben kromozom 20'nin 4,3 Mb'lık bölgesini ve güncel sürümleri kullandım. Bu yüzden çalışma makalenin tam tekrarı değil.

## 7. Yapılacaklar

- [ ] Ayrışan konumları okumalara bakarak tek tek incelemek
- [ ] Üçüncü senaryo: GRCh37 + GIAB v4.2.1. Aynı referansla daha yeni listeyi denemek.
- [ ] Sunum

## Kaynaklar

1. Poplin R, Chang PC, Alexander D, et al. A universal SNP and small-indel variant caller using deep neural networks. *Nature Biotechnology*. 2018;36:983–987.
2. McKenna A, Hanna M, Banks E, et al. The Genome Analysis Toolkit: a MapReduce framework for analyzing next-generation DNA sequencing data. *Genome Research*. 2010;20:1297–1303.
3. Zook JM, Catoe D, McDaniel J, et al. Extensive sequencing of seven human genomes to characterize benchmark reference materials. *Scientific Data*. 2016;3:160025.
4. Krusche P, Trigg L, Boutros PC, et al. Best practices for benchmarking germline small-variant calls in human genomes. *Nature Biotechnology*. 2019;37:555–560.
5. Li H. Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv:1303.3997. 2013.
6. Nurk S, Koren S, Rhie A, et al. The complete sequence of a human genome. *Science*. 2022;376:44–53.
