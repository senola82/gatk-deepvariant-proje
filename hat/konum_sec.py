"""hap.py sonuçlarından her konumun durumunu çıkarır (konumlar.tsv) ve arayüzde
gösterilecek konumları seçer: bütün hatalar + eşit aralıklı 60 doğru konum.
Kullanım: python3 konum_sec.py sonuc > sonuc/secilen.vcf"""
import gzip, sys

S = sys.argv[1]
ARACLAR = ["gatk_ham", "gatk_filtreli", "deepvariant"]
konumlar = {}   # (kromozom, pozisyon) -> bilgi

for arac in ARACLAR:
    for satir in gzip.open(f"{S}/happy_{arac}.vcf.gz", "rt"):
        if satir.startswith("#"):
            continue
        k = satir.rstrip("\n").split("\t")
        alanlar = k[8].split(":")
        dogru = dict(zip(alanlar, k[9].split(":")))    # TRUTH sütunu
        cagri = dict(zip(alanlar, k[10].split(":")))   # QUERY sütunu
        if dogru.get("BD") == "N" and cagri.get("BD") == "N":
            continue  # karşılaştırma bölgesi dışında
        if dogru.get("BD") == "TP" or cagri.get("BD") == "TP":
            durum = "TP"                          # doğru bulundu
        elif dogru.get("BD") == "FN" and cagri.get("BD") == "FP":
            durum = "GT"                          # varyant doğru, genotip yanlış
        elif dogru.get("BD") == "FN":
            durum = "FN"                          # kaçırıldı
        elif cagri.get("BD") == "FP":
            durum = "FP"                          # yanlış alarm
        else:
            continue
        # Filtrelenmiş kayıt (GATK sert filtresi, DeepVariant RefCall) çağrı sayılmaz:
        # filtre gerçek varyantı attıysa kaçırılmıştır, sahte varyantı attıysa doğru karar vermiştir.
        if k[6] not in (".", "PASS"):
            durum = {"TP": "FN", "GT": "FN", "FP": "-"}.get(durum, durum)
        anahtar = (k[0], int(k[1]))
        b = konumlar.setdefault(anahtar, {"ref": k[3], "alt": k[4], "dogru_gt": "", "tur": ""})
        if dogru.get("GT", ".") not in (".", "./.", "0/0"):
            b["dogru_gt"] = dogru["GT"]
        tur = cagri.get("BVT") if cagri.get("BVT", "NOCALL") != "NOCALL" else dogru.get("BVT", "")
        b["tur"] = b["tur"] or tur
        b[arac] = durum

# her konum için eksik araç = o araç burada bir şey bulmadı ve doğru cevapta da yok (TN) ya da doğru cevapta var (FN zaten yazılı)
with open(f"{S}/konumlar.tsv", "w") as f:
    f.write("kromozom\tpozisyon\tref\talt\ttur\tdogru_gt\t" + "\t".join(ARACLAR) + "\n")
    for (c, p), b in sorted(konumlar.items(), key=lambda x: x[0][1]):
        f.write(f"{c}\t{p}\t{b['ref']}\t{b['alt']}\t{b['tur']}\t{b['dogru_gt']}\t" + "\t".join(b.get(a, "-") for a in ARACLAR) + "\n")

hatali = [k for k, b in konumlar.items() if any(b.get(a, "-") not in ("TP", "-") for a in ARACLAR)]
dogrular = [k for k in sorted(konumlar) if k not in set(hatali)]
adim = max(1, len(dogrular) // 60)
secilen = sorted(set(hatali) | set(dogrular[::adim][:60]), key=lambda x: x[1])

print("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
for c, p in secilen:
    print(f"{c}\t{p}\t.\t{konumlar[(c, p)]['ref']}\t{konumlar[(c, p)]['alt']}\t.\t.\t.")
print(f"{len(konumlar)} konum, {len(hatali)} hatalı, {len(secilen)} seçildi", file=sys.stderr)
