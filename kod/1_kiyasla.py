# GATK ve DeepVariant sonuclarini karsilastirma
# sonuclar bilgisayarimda (WSL + Docker) calistirilip sonuc klasorune kaydedildi, burada sadece okuyorum

import pandas as pd
import matplotlib.pyplot as plt

araclar = ["gatk_ham", "gatk_filtreli", "deepvariant"]

for senaryo in ["makale", "guncel"]:
    satirlar = []
    for arac in araclar:
        df = pd.read_csv("../sonuc/" + senaryo + "/happy_" + arac + ".summary.csv")
        df = df[df["Filter"] == "PASS"]
        for i, s in df.iterrows():
            # TP: dogru bulunan, FN: kacirilan, FP: yanlis alarm
            satirlar.append([arac, s["Type"], s["TRUTH.TP"], s["TRUTH.FN"], s["QUERY.FP"], s["METRIC.F1_Score"] * 100])

    tablo = pd.DataFrame(satirlar, columns=["arac", "tur", "TP", "FN", "FP", "F1"])
    tablo["hata"] = tablo["FN"] + tablo["FP"]
    print("=====", senaryo, "=====")
    print(tablo.round(2))

    # F1 ve hata sayisi grafigi
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    tablo.pivot(index="tur", columns="arac", values="F1").plot(kind="bar", ax=ax[0])
    tablo.pivot(index="tur", columns="arac", values="hata").plot(kind="bar", ax=ax[1])
    ax[0].set_ylim(94, 100)
    ax[0].set_title(senaryo + " - F1 (%)")
    ax[1].set_title(senaryo + " - hata sayisi (FN + FP)")
    plt.tight_layout()
    plt.savefig("karsilastirma_" + senaryo + ".png")
    plt.show()
