# DeepVariant'in adimlari
# hazir egitilmis modeli bilgisayarimda (WSL + Docker) calistirdim, burada log dosyasindan sayilari okuyorum

import numpy as np
import matplotlib.pyplot as plt

senaryo = "makale"
aday = 0
resim = 0
sureler = []

for satir in open("../sonuc/" + senaryo + "/deepvariant.log"):
    if "candidate variants found" in satir:
        aday = aday + int(satir.split()[0])
    if "examples written" in satir:
        resim = resim + int(satir.split()[0])
    if satir.startswith("real"):
        sureler.append(satir.split()[1])

print("1) make_examples       : aday konum bulur ve resme cevirir ->", aday, "aday,", resim, "resim, sure:", sureler[0])
print("2) call_variants       : hazir sinir agi her resme bakar   -> sure:", sureler[1])
print("3) postprocess_variants: sonucu VCF dosyasina yazar        -> sure:", sureler[2])

# sinir agina giren bir resim: 7 gri katman yan yana, her biri 221 x 100 piksel (ustte 20 piksel yazi)
dosya = "../sonuc/" + senaryo + "/resim/r_20_10895511_C--T.png"
r = plt.imread(dosya) * 255
katman_adi = ["baz", "baz kalitesi", "hizalama kalitesi", "iplik yonu", "varyanti destekliyor", "referanstan farkli", "parca boyu"]
k = []
plt.figure(figsize=(16, 3))
for i in range(7):
    k.append(r[20:120, i * 221:(i + 1) * 221])
    plt.subplot(1, 7, i + 1)
    plt.imshow(k[i], cmap="gray")
    plt.title(katman_adi[i], fontsize=8)
    plt.axis("off")
plt.show()

# makaledeki gibi RGB resim: kirmizi = baz, yesil = kalite, mavi = iplik
# referansla ayni bazlar soluk (x0.2), varyanti tasimayan okumalar biraz soluk (x0.6)
alfa = np.where(k[4] > 200, 1, 0.6) * np.where(k[5] > 200, 1, 0.2)
rgb = np.dstack([k[0], np.minimum(k[1], k[2]), k[3]]) * alfa[:, :, None] / 255
plt.imshow(rgb)
plt.title("makaledeki gibi RGB resim")
plt.show()
