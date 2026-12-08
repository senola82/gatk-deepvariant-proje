# 2) Hangi konumlarda GATK ile DeepVariant farklı sonuç verdi?
# konumlar.tsv dosyasında her varyant konumu için iki aracın durumu var:
# TP = doğru buldu, FN = kaçırdı, FP = olmayan varyant dedi, GT = genotipi yanlış

import csv
import os
import matplotlib.pyplot as plt

klasor = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "sonuc")
gruplar = ["ikisi doğru", "sadece DeepVariant", "sadece GATK", "ikisi yanlış"]


def grup_bul(g, d):
    """GATK (g) ve DeepVariant (d) durumundan konumun grubunu bulur."""
    if g == "TP" and d == "TP":
        return "ikisi doğru"
    if d == "TP":
        return "sadece DeepVariant"
    if g == "TP":
        return "sadece GATK"
    return "ikisi yanlış"


fig, eksen = plt.subplots(1, 2, figsize=(12, 4))

for i, senaryo in enumerate(["makale", "guncel"]):
    sayac = {}                                   # sayac[(grup, tur)] = adet
    ornekler = []                                # DeepVariant buldu, GATK bulamadı
    with open(os.path.join(klasor, senaryo, "konumlar.tsv")) as f:
        for satir in csv.DictReader(f, delimiter="\t"):
            g = satir["gatk_filtreli"]
            d = satir["deepvariant"]
            if g == "-" and d == "-":            # ikisi de çağrı yapmamış ve hata yok
                continue
            grup = grup_bul(g, d)
            anahtar = (grup, satir["tur"])
            sayac[anahtar] = sayac.get(anahtar, 0) + 1
            if grup == "sadece DeepVariant" and len(ornekler) < 5:
                ornekler.append(satir)

    print("=====", senaryo, "=====")
    print("%-20s %6s %6s" % ("grup", "SNP", "INDEL"))
    for grup in gruplar:
        print("%-20s %6d %6d" % (grup, sayac.get((grup, "SNP"), 0), sayac.get((grup, "INDEL"), 0)))
    print("DeepVariant'ın bulup GATK'nın bulamadığı ilk 5 konum:")
    for s in ornekler:
        print("  ", s["kromozom"], s["pozisyon"], s["ref"], "->", s["alt"], s["tur"], " GATK:", s["gatk_filtreli"])
    print()

    # grafik: "ikisi doğru" çok büyük olduğu için onu çizmiyorum, sadece ayrışanlar
    for j, grup in enumerate(gruplar[1:]):
        snp = sayac.get((grup, "SNP"), 0)
        indel = sayac.get((grup, "INDEL"), 0)
        eksen[i].bar(j, snp, color="steelblue", label="SNP" if j == 0 else None)
        eksen[i].bar(j, indel, bottom=snp, color="darkorange", label="INDEL" if j == 0 else None)
        eksen[i].text(j, snp + indel + 1, str(snp + indel), ha="center")
    eksen[i].set_xticks([0, 1, 2])
    eksen[i].set_xticklabels(gruplar[1:])
    eksen[i].set_title(senaryo + "  (ikisi doğru: %d)" % (sayac.get(("ikisi doğru", "SNP"), 0) + sayac.get(("ikisi doğru", "INDEL"), 0)))
    eksen[i].set_ylabel("konum sayısı")

eksen[0].legend()
plt.tight_layout()
plt.savefig("ayrisan_konumlar.png", dpi=120)
plt.show()

# TODO: bu konumlarda okumalara bakıp neden farklı olduğunu incelemek
