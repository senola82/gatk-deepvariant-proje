# 3) DeepVariant'ın üç adımı
# DeepVariant'ı GitHub'da hazır eğitilmiş modeliyle çalıştırdık (modeli biz eğitmedik).
# Burada çalışmanın günlüğünden (deepvariant.log) her adımın ne kadar iş yaptığını okuyorum
# ve sinir ağına giren bir resmi 7 katmanına ayırıp gösteriyorum.
# Not: bu resim renkli değil; her katman 0-255 arası sayılardan oluşan gri bir tablo.

import os
import matplotlib.pyplot as plt

klasor = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "sonuc")
senaryo = "makale"     # "guncel" da yazılabilir

aday = 0          # make_examples: aday varyant sayısı
ornek = 0         # make_examples: resme çevrilen örnek sayısı
tahmin = 0        # call_variants: sinir ağının baktığı resim sayısı
yazilan = 0       # postprocess_variants: VCF'e dönüştürülen kayıt
sureler = []      # her adımın süresi ("real 3m38.5s" satırları)

with open(os.path.join(klasor, senaryo, "deepvariant.log")) as f:
    for satir in f:
        if "candidate variants found" in satir:
            aday += int(satir.split()[0])
        elif "examples written" in satir:
            ornek += int(satir.split()[0])
        elif "call_variants.py" in satir and "Wrote" in satir:
            tahmin = int(satir.split("Wrote")[1].split()[0])
        elif "Processed" in satir and "variants." in satir:
            yazilan += int(satir.split("Processed")[1].split()[0])
        elif satir.startswith("real"):
            dk, sn = satir.split()[1].rstrip("s").split("m")
            sureler.append(int(dk) * 60 + float(sn))

adimlar = [
    ("make_examples", "okumalardan aday konum bul, her adayı resme çevir", "%d aday, %d resim" % (aday, ornek)),
    ("call_variants", "hazır sinir ağı her resme bakıp 0/0, 0/1, 1/1 olasılığı verir", "%d resim tahmin edildi" % tahmin),
    ("postprocess_variants", "olasılıkları genotipe çevirip VCF dosyası yazar", "%d kayıt işlendi" % yazilan),
]

print("Senaryo:", senaryo)
for i, (ad, ne_yapar, sonuc) in enumerate(adimlar):
    sure = sureler[i] if i < len(sureler) else 0
    print("%d) %-21s %-70s -> %-26s (%.0f sn)" % (i + 1, ad, ne_yapar, sonuc, sure))

# ---- sinir ağına giren bir resim
# show_examples aracının çıkardığı PNG: 7 katman yan yana, her biri 221 x 100 piksel,
# üstte 20 piksellik yazı şeridi var. Her satır bir okuma, ortadaki sütun aday konum.
resim_klasoru = os.path.join(klasor, senaryo, "resim")
ad = sorted(os.listdir(resim_klasoru))[0]
resim = plt.imread(os.path.join(resim_klasoru, ad))
if resim.ndim == 3:              # renkli kaydedildiyse tek kanal al
    resim = resim[:, :, 0]

katmanlar = ["okunan baz", "baz kalitesi", "hizalama kalitesi", "iplik yönü",
             "varyantı destekliyor mu", "referanstan farklı mı", "parça boyu"]

fig, eksen = plt.subplots(1, 7, figsize=(16, 3))
for k in range(7):
    parca = resim[20:120, k * 221:(k + 1) * 221]
    eksen[k].imshow(parca, cmap="gray", aspect="auto")
    eksen[k].axvline(110, color="red", linewidth=0.8)     # aday konum
    eksen[k].set_title(katmanlar[k], fontsize=9)
    eksen[k].axis("off")
fig.suptitle("DeepVariant'ın sinir ağına giren resim: " + ad)
plt.tight_layout()
plt.savefig("deepvariant_resim.png", dpi=120)
plt.show()
