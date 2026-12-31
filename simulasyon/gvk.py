# -*- coding: utf-8 -*-
"""
GATK ile DeepVariant karşılaştırması - simülasyon arayüzü
(Bu arayüz yapay zekâ desteğiyle hazırlandı; kendi yazdığım kısa kodlar kod/ klasöründe.)

Ağır hesap (hizalama, GATK, DeepVariant, hap.py) bilgisayarımda WSL + Docker ile yapılır,
sonuçlar sonuc/makale/ ve sonuc/guncel/ klasörlerine yazılır. Bu dosya o sonuçları okur,
tarayıcıda aşama aşama gösterir ve rapor üretir.

Spyder'da F5 ile çalıştır, sonra konsola yaz:
    calistir()        # tarayıcıda http://127.0.0.1:8772 açılır
    rapor()           # rapor/rapor.html dosyasını üretir
"""
import os
import csv
import gzip
import json
import threading
import webbrowser
import builtins
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlparse, unquote

KLASOR = os.path.dirname(os.path.abspath(__file__))
SONUC = os.path.join(KLASOR, "..", "sonuc")
PORT = 8772

SENARYO_ADI = {
    "makale": "Makaleye benzer: GRCh37 (hs37d5) + GIAB v3.3.2",
    "guncel": "Güncel: T2T-CHM13 v2.0 + GIAB v5.0q",
}
ARACLAR = {"gatk_ham": "GATK (filtresiz)", "gatk_filtreli": "GATK (sert filtre)", "deepvariant": "DeepVariant"}


# ---------------------------------------------------------------- dosya okuma
def dosya_oku(senaryo, ad):
    yol = os.path.join(SONUC, senaryo, ad)
    if not os.path.exists(yol):
        return ""
    with open(yol, encoding="utf-8", errors="replace") as f:
        return f.read()


def happy_ozet(senaryo, arac):
    """hap.py özet tablosundan SNP ve INDEL için duyarlılık, kesinlik, F1."""
    yol = os.path.join(SONUC, senaryo, f"happy_{arac}.summary.csv")
    sonuc = {}
    if not os.path.exists(yol):
        return sonuc
    with open(yol, encoding="utf-8") as f:
        for satir in csv.DictReader(f):
            if satir["Filter"] != "PASS":
                continue
            sonuc[satir["Type"]] = {
                "dogru_toplam": int(satir["TRUTH.TOTAL"]),
                "TP": int(satir["TRUTH.TP"]),
                "FN": int(satir["TRUTH.FN"]),
                "FP": int(satir["QUERY.FP"]),
                "duyarlilik": float(satir["METRIC.Recall"]),
                "kesinlik": float(satir["METRIC.Precision"]),
                "F1": float(satir["METRIC.F1_Score"]),
            }
    return sonuc


def cagri_say(senaryo, ad):
    """Bir VCF dosyasındaki PASS (geçerli) çağrı sayısı."""
    yol = os.path.join(SONUC, senaryo, ad)
    if not os.path.exists(yol):
        return None
    sayi = 0
    with gzip.open(yol, "rt") as f:
        for satir in f:
            if not satir.startswith("#") and satir.split("\t")[6] in ("PASS", "."):
                sayi += 1
    return sayi


def sureler(senaryo):
    s = {}
    for satir in dosya_oku(senaryo, "sureler.tsv").splitlines():
        p = satir.split("\t")
        if len(p) == 2:
            s[p[0]] = int(p[1])
    return s


def log_satirlari(senaryo):
    """Günlüklerden ekranda akıtılacak anlamlı satırlar."""
    gatk = [x for x in dosya_oku(senaryo, "gatk.log").splitlines() if "ProgressMeter" in x and "chr" in x or "ProgressMeter -" in x and "Locus" not in x]
    dv = []
    for x in dosya_oku(senaryo, "deepvariant.log").splitlines():
        if "candidates (" in x or "Processed" in x or "postprocess" in x.lower() and "Writing" in x or "call_variants" in x and "Running" in x:
            dv.append(x[x.find("]") + 1:].strip() if "]" in x else x)
    return gatk[:40], dv[:60]


def dv_asamalari(senaryo):
    """DeepVariant günlüğünden üç alt adımın gerçek sayıları ve süreleri."""
    a = {"aday": 0, "ornek": 0, "tahmin": 0, "islenen": 0, "sureler": [], "sekil": "100 x 221 x 7"}
    for x in dosya_oku(senaryo, "deepvariant.log").splitlines():
        if "candidate variants found" in x:
            a["aday"] += int(x.split()[0])
        elif "examples written" in x:
            a["ornek"] += int(x.split()[0])
        elif "call_variants.py" in x and "Wrote" in x:
            a["tahmin"] = int(x.split("Wrote")[1].split()[0])
        elif "Processed" in x and "variants." in x:
            a["islenen"] += int(x.split("Processed")[1].split()[0])
        elif x.startswith("real"):
            dk, sn = x.split()[1].rstrip("s").split("m")
            a["sureler"].append(round(int(dk) * 60 + float(sn)))
    return a


def vcf_oku(senaryo, ad):
    """(kromozom, pozisyon) -> VCF satırı bilgisi."""
    yol = os.path.join(SONUC, senaryo, ad)
    d = {}
    if not os.path.exists(yol):
        return d
    with gzip.open(yol, "rt") as f:
        for satir in f:
            if satir.startswith("#"):
                continue
            k = satir.rstrip("\n").split("\t")
            ornek = dict(zip(k[8].split(":"), k[9].split(":")))
            bilgi = dict(p.split("=", 1) for p in k[7].split(";") if "=" in p)
            d[(k[0], int(k[1]))] = {"satir": "\t".join(k[:7] + [k[7][:60], k[8], k[9]]), "filtre": k[6],
                                    "qual": k[5], "gt": ornek.get("GT", ""), "pl": ornek.get("PL", ""),
                                    "dp": ornek.get("DP", ""), "qd": bilgi.get("QD", ""), "fs": bilgi.get("FS", ""),
                                    "mq": bilgi.get("MQ", "")}
    return d


def pl_olasilik(pl):
    """PL (Phred) değerlerini 0/0, 0/1, 1/1 olasılığına çevirir: P ~ 10^(-PL/10)."""
    try:
        v = [10 ** (-int(x) / 10) for x in pl.split(",")[:3]]
    except ValueError:
        return None
    if len(v) != 3:
        return None
    t = sum(v)
    return [round(x / t, 4) for x in v]


def hizalama_orani(senaryo):
    for satir in dosya_oku(senaryo, "hizalama_ozeti.txt").splitlines():
        if "primary mapped" in satir and "(" in satir:
            return satir[satir.find("(") + 1:satir.find("%")]
    return "?"


def konumlar(senaryo):
    """konumlar.tsv: her varyant konumunda üç çağrı kümesinin durumu (TP, FN, FP, GT)."""
    yol = os.path.join(SONUC, senaryo, "konumlar.tsv")
    liste = []
    if not os.path.exists(yol):
        return liste
    resimler = set(os.listdir(os.path.join(SONUC, senaryo, "resim"))) if os.path.isdir(os.path.join(SONUC, senaryo, "resim")) else set()
    with open(yol, encoding="utf-8") as f:
        for k in csv.DictReader(f, delimiter="\t"):
            # DeepVariant resim adı: r_<kromozom>_<0 tabanlı konum>_<ref>--<alt>.png
            resim = f"r_{k['kromozom']}_{int(k['pozisyon']) - 1}_{k['ref']}--{k['alt']}.png"
            k["resim"] = resim if resim in resimler else ""
            liste.append(k)
    dv, gh, gf = vcf_oku(senaryo, "deepvariant.vcf.gz"), vcf_oku(senaryo, "gatk_ham.vcf.gz"), vcf_oku(senaryo, "gatk_filtreli.vcf.gz")
    for k in liste:
        if not k["resim"] and k["gatk_filtreli"] == k["deepvariant"] == "TP":
            continue  # sadece gösterilecek konumlara ek bilgi
        a = (k["kromozom"], int(k["pozisyon"]))
        d = dv.get(a, {})
        k["dv_vcf"] = d.get("satir", "")
        k["dv_filtre"] = d.get("filtre", "")
        k["dv_olasilik"] = pl_olasilik(d.get("pl", "")) if d else None
        g = gh.get(a, {})
        k["gatk_bilgi"] = {x: g.get(x, "") for x in ("qual", "qd", "fs", "mq", "dp", "gt")} if g else None
        k["gatk_filtre"] = gf.get(a, {}).get("filtre", "")
    return liste


def senaryo_bilgisi(senaryo):
    k = konumlar(senaryo)
    dogru = lambda d: d in ("TP", "-")   # "-": varyant olmayan yerde "yok" dedi, bu da doğru
    gruplar = {"ikisi_dogru": 0, "sadece_dv": 0, "sadece_gatk": 0, "ikisi_yanlis": 0}
    ayrisan = []
    for x in k:
        g, d = x.get("gatk_filtreli", "-"), x.get("deepvariant", "-")
        if g == "-" and d == "-":
            continue
        if dogru(g) and dogru(d):
            gruplar["ikisi_dogru"] += 1
        elif dogru(d):
            gruplar["sadece_dv"] += 1
        elif dogru(g):
            gruplar["sadece_gatk"] += 1
        else:
            gruplar["ikisi_yanlis"] += 1
        if not (dogru(g) and dogru(d)):
            ayrisan.append(x)
    gatk_log, dv_log = log_satirlari(senaryo)
    ref = dosya_oku(senaryo, "referans_bilgi.tsv").split()
    return {
        "ad": SENARYO_ADI.get(senaryo, senaryo),
        "bolge": dosya_oku(senaryo, "bolge.txt").strip(),
        "okuma_cifti": (dosya_oku(senaryo, "okuma_bilgi.tsv").split() + ["?", "?"])[1],
        "referans": {"kromozom": ref[0] if ref else "?", "uzunluk": int(ref[1]) if len(ref) > 1 else 0},
        "hizalama_orani": hizalama_orani(senaryo),
        "sureler": sureler(senaryo),
        "dv": dv_asamalari(senaryo),
        "cagri": {a: cagri_say(senaryo, a + ".vcf.gz") for a in ARACLAR},
        "dogru_sayisi": cagri_say(senaryo, "dogru.vcf.gz"),
        "ozet": {a: happy_ozet(senaryo, a) for a in ARACLAR},
        "gruplar": gruplar,
        "ayrisan": ayrisan[:400],
        "ornek_dogru": [x for x in k if x.get("resim") and x.get("deepvariant") == "TP" and x.get("gatk_filtreli") == "TP"][:20],
        "gatk_log": gatk_log,
        "dv_log": dv_log,
    }


def tum_veri():
    veri = {}
    for s in ("makale", "guncel"):
        if os.path.exists(os.path.join(SONUC, s, "happy_deepvariant.summary.csv")):
            veri[s] = senaryo_bilgisi(s)
    return {"senaryolar": veri, "araclar": ARACLAR}


# ---------------------------------------------------------------- rapor
def rapor():
    """Sonuçları tek bir HTML rapora yazar (tarayıcıdan PDF'e yazdırılabilir)."""
    v = tum_veri()["senaryolar"]
    os.makedirs(os.path.join(KLASOR, "rapor"), exist_ok=True)  # simulasyon/rapor/
    yol = os.path.join(KLASOR, "rapor", "rapor.html")
    h = ["<html><head><meta charset='utf-8'><title>GATK - DeepVariant Raporu</title>",
         "<style>body{font-family:Arial;max-width:900px;margin:30px auto;color:#222}table{border-collapse:collapse;margin:10px 0}"
         "td,th{border:1px solid #bbb;padding:5px 10px;text-align:center}th{background:#eee}</style></head><body>",
         "<h1>GATK ile DeepVariant Karşılaştırması</h1><p>Kişi: HG002 (GIAB). Okumalar: Illumina NovaSeq, ~35x, chr20 bölgesi.</p>"]
    for s, b in v.items():
        h.append(f"<h2>{b['ad']}</h2><p>Bölge: {b['bolge']} · Okuma çifti: {b['okuma_cifti']} · Hizalanan: %{b['hizalama_orani']}</p>")
        h.append("<table><tr><th>Araç</th><th>Tür</th><th>Doğru (TP)</th><th>Kaçırılan (FN)</th><th>Yanlış alarm (FP)</th><th>Duyarlılık</th><th>Kesinlik</th><th>F1</th></tr>")
        for a, ad in ARACLAR.items():
            for tur in ("SNP", "INDEL"):
                o = b["ozet"][a].get(tur)
                if o:
                    h.append(f"<tr><td>{ad}</td><td>{tur}</td><td>{o['TP']}</td><td>{o['FN']}</td><td>{o['FP']}</td>"
                             f"<td>{o['duyarlilik']:.4f}</td><td>{o['kesinlik']:.4f}</td><td>{o['F1']:.4f}</td></tr>")
        h.append("</table>")
        g = b["gruplar"]
        h.append(f"<p>İkisi de doğru: {g['ikisi_dogru']} · Yalnız DeepVariant doğru: {g['sadece_dv']} · "
                 f"Yalnız GATK doğru: {g['sadece_gatk']} · İkisi de yanlış: {g['ikisi_yanlis']}</p>")
        h.append("<p>Süreler (sn): " + ", ".join(f"{k}: {x}" for k, x in b["sureler"].items()) + "</p>")
    h.append("</body></html>")
    with open(yol, "w", encoding="utf-8") as f:
        f.write("\n".join(h))
    print("Rapor yazıldı:", yol)
    return yol


# ---------------------------------------------------------------- sunucu
class Isleyici(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def gonder(self, govde, tur):
        try:
            self.send_response(200)
            self.send_header("Content-Type", tur)
            self.send_header("Content-Length", str(len(govde)))
            self.end_headers()
            self.wfile.write(govde)
        except (ConnectionAbortedError, ConnectionResetError, BrokenPipeError):
            pass

    def do_GET(self):
        yol = unquote(urlparse(self.path).path)
        if yol == "/":
            with open(os.path.join(KLASOR, "arayuz.html"), "rb") as f:
                self.gonder(f.read(), "text/html; charset=utf-8")
        elif yol == "/veri":
            self.gonder(json.dumps(tum_veri(), ensure_ascii=False).encode("utf-8"), "application/json; charset=utf-8")
        elif yol == "/rapor":
            self.gonder(json.dumps({"yol": rapor()}, ensure_ascii=False).encode("utf-8"), "application/json; charset=utf-8")
        elif yol.startswith("/resim/"):
            _, _, senaryo, ad = yol.split("/", 3)
            dosya = os.path.join(SONUC, os.path.basename(senaryo), "resim", os.path.basename(ad))
            if os.path.exists(dosya):
                with open(dosya, "rb") as f:
                    self.gonder(f.read(), "image/png")
            else:
                self.send_error(404)
        else:
            self.send_error(404)


def calistir(tarayici=True):
    """Uygulamayı başlatır. Tekrar F5 + calistir() aynı sunucuyu kullanır."""
    if getattr(builtins, "_gvk_sunucu", None) is None:
        ThreadingHTTPServer.allow_reuse_address = True
        s = ThreadingHTTPServer(("127.0.0.1", PORT), Isleyici)
        threading.Thread(target=s.serve_forever, daemon=True).start()
        builtins._gvk_sunucu = s
    else:
        builtins._gvk_sunucu.RequestHandlerClass = Isleyici
    v = tum_veri()["senaryolar"]
    print("Bulunan senaryolar:", ", ".join(v) if v else "yok (önce hat/calistir.sh ile analizi çalıştır)")
    print("Uygulama açık: http://127.0.0.1:%d" % PORT)
    if tarayici:
        webbrowser.open("http://127.0.0.1:%d" % PORT)


if __name__ == "__main__":
    print(__doc__)
