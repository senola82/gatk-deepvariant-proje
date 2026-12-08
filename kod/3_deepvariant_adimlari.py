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

# ---- makaledeki gibi tek bir RGB resim (Poplin ve ark. 2018)
# Makalede bilgiler tek resimde birleştiriliyordu:
#   R (kırmızı) = baz (A=250, G=180, T=100, C=30)
#   G (yeşil)   = kalite (baz kalitesi ve hizalama kalitesinden küçüğü)
#   B (mavi)    = iplik yönü (+ 70, - 240)
#   saydamlık   = (varyantı destekliyor 1 / değil 0.6) x (referanstan farklı 1 / aynı 0.2)
# Bizim sürüm (1.9) bunları ayrı katman veriyor; ben makaledeki kuralla birleştiriyorum.
import numpy as np

k = [resim[20:120, i * 221:(i + 1) * 221] * 255 for i in range(7)]   # imread 0-1 verir, 0-255'e çevir
destek = k[4] > 200
farkli = k[5] > 200
alfa = np.where(destek, 1.0, 0.6) * np.where(farkli, 1.0, 0.2)
alfa[:5] = 0.4                                    # ilk 5 satır referans
rgb = np.dstack([k[0], np.minimum(k[1], k[2]), k[3]]) * alfa[:, :, None] / 255

plt.figure(figsize=(7, 3.5))
plt.imshow(rgb, aspect="auto")
plt.axvline(110, color="white", linestyle="--", linewidth=0.8)
plt.title("Makaledeki gibi RGB resim (parlak = varyantı taşıyan baz)")
plt.axis("off")
plt.savefig("deepvariant_rgb.png", dpi=120)
plt.show()
