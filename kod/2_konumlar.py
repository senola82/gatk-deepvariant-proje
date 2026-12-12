# iki aracin farkli karar verdigi konumlar
# TP = dogru buldu, FN = kacirdi, FP = yanlis alarm, GT = genotipi yanlis, - = "yok" dedi (dogru)

import pandas as pd

for senaryo in ["makale", "guncel"]:
    df = pd.read_csv("../sonuc/" + senaryo + "/konumlar.tsv", sep="\t")
    df = df[(df["gatk_filtreli"] != "-") | (df["deepvariant"] != "-")]

    gatk_dogru = df["gatk_filtreli"].isin(["TP", "-"])
    dv_dogru = df["deepvariant"].isin(["TP", "-"])

    print("=====", senaryo, "=====")
    print("ikisi de dogru     :", (gatk_dogru & dv_dogru).sum())
    print("sadece DeepVariant :", (~gatk_dogru & dv_dogru).sum())
    print("sadece GATK        :", (gatk_dogru & ~dv_dogru).sum())
    print("ikisi de yanlis    :", (~gatk_dogru & ~dv_dogru).sum())

    print("DeepVariant'in bilip GATK'nin bilemedigi ilk 5 konum:")
    print(df[~gatk_dogru & dv_dogru][["pozisyon", "ref", "alt", "tur", "gatk_filtreli", "deepvariant"]].head(5))
    print()

# TODO: bu konumlarda okumalara bakip neden farkli oldugunu incelemek
