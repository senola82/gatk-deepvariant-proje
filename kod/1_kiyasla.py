# 1) GATK ve DeepVariant sonuçlarını karşılaştırma
# hap.py'nin özet dosyalarını okuyup tablo ve grafik yapıyorum.
# Spyder'da F5 ile çalışır.

import csv
import os
import matplotlib.pyplot as plt

# sonuçların olduğu klasör (bir üst klasördeki sonuc/)
klasor = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "sonuc")

senaryolar = {"makale": "GRCh37 + GIAB v3.3.2", "guncel": "T2T-CHM13 + GIAB v5.0q"}
araclar = {"gatk_ham": "GATK filtresiz", "gatk_filtreli": "GATK filtreli", "deepvariant": "DeepVariant"}
renkler = {"gatk_ham": "navajowhite", "gatk_filtreli": "darkorange", "deepvariant": "steelblue"}


def ozet_oku(senaryo, arac):
    """hap.py özet dosyasından SNP ve INDEL satırlarını okur."""
    dosya = os.path.join(klasor, senaryo, "happy_" + arac + ".summary.csv")
    sonuc = {}
    with open(dosya) as f:
        for satir in csv.DictReader(f):
            if satir["Filter"] == "PASS":      # sadece geçerli çağrılar
                sonuc[satir["Type"]] = satir
    return sonuc


# bütün sonuçları bir kere okuyup sözlüğe koyuyorum: veri[senaryo][arac][tur]
veri = {}
for s in senaryolar:
    veri[s] = {}
    for a in araclar:
        veri[s][a] = ozet_oku(s, a)

# 1) tabloyu ekrana yaz
# TP: doğru bulunan, FN: kaçırılan, FP: olmayan yerde varyant demek
for s in senaryolar:
    print("=====", s, "(" + senaryolar[s] + ") =====")
    print("%-15s %-6s %6s %5s %5s %10s %9s %7s" % ("arac", "tur", "TP", "FN", "FP", "duyarlilik", "kesinlik", "F1"))
    for a in araclar:
        for tur in ["SNP", "INDEL"]:
            x = veri[s][a][tur]
            print("%-15s %-6s %6s %5s %5s %10.2f %9.2f %7.2f" % (
                araclar[a], tur, x["TRUTH.TP"], x["TRUTH.FN"], x["QUERY.FP"],
                100 * float(x["METRIC.Recall"]), 100 * float(x["METRIC.Precision"]),
                100 * float(x["METRIC.F1_Score"])))
    print()

# 2) grafik: üst satır F1, alt satır hata sayısı (FN + FP)
# F1 değerleri %99 civarında olduğu için farkı hata sayısında daha iyi görüyoruz.
fig, eksen = plt.subplots(2, 2, figsize=(12, 8))

for i, s in enumerate(senaryolar):
    for j, tur in enumerate(["SNP", "INDEL"]):
        for k, a in enumerate(araclar):
            x = veri[s][a][tur]
            konum = j * 4 + k                  # SNP için 0,1,2  INDEL için 4,5,6
            f1 = 100 * float(x["METRIC.F1_Score"])
            fn = int(x["TRUTH.FN"])
            fp = int(x["QUERY.FP"])

            # üst: F1
            eksen[0, i].bar(konum, f1, color=renkler[a], label=araclar[a] if j == 0 else None)
            eksen[0, i].text(konum, f1 + 0.05, "%.2f" % f1, ha="center", fontsize=8)

            # alt: kaçırılan (koyu) + yanlış alarm (açık) üst üste
            eksen[1, i].bar(konum, fn, color=renkler[a], edgecolor="black")
            eksen[1, i].bar(konum, fp, bottom=fn, color=renkler[a], alpha=0.4, edgecolor="black", hatch="//")
            eksen[1, i].text(konum, fn + fp + 1, str(fn + fp), ha="center", fontsize=8)

    eksen[0, i].set_title(s + ": " + senaryolar[s])
    eksen[0, i].set_ylim(94, 100.6)
    eksen[0, i].set_ylabel("F1 (%)")
    eksen[1, i].set_ylabel("hata sayısı (FN düz, FP taralı)")
    for e in eksen[:, i]:
        e.set_xticks([1, 5])
        e.set_xticklabels(["SNP", "INDEL"])

eksen[0, 0].legend(loc="lower left")
plt.tight_layout()
plt.savefig("karsilastirma.png", dpi=120)
plt.show()
print("grafik kaydedildi: karsilastirma.png")
