# Projenin bütün ayarları tek yerde. Senaryo: makale (GRCh37) ya da guncel (T2T-CHM13)
# Kişi her iki senaryoda da aynı: HG002 (GIAB örneği, gerçek bir insan; Aşkenazi Yahudi ailesinin oğlu)
SENARYO=${SENARYO:-guncel}
GIAB_ANA=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son

if [ "$SENARYO" = "makale" ]; then
  # Makaleye benzer: makale döneminin referansı (GRCh37, hs37d5) ve o dönemin GIAB doğru cevap sürümü (v3.3.2)
  REF_URL=https://ftp-trace.ncbi.nih.gov/1000genomes/ftp/technical/reference/phase2_reference_assembly_sequence/hs37d5.fa.gz
  KROMOZOM=20
  GIAB=$GIAB_ANA/NISTv3.3.2/GRCh37
  DOGRU_VCF=HG002_GRCh37_GIAB_highconf_CG-IllFB-IllGATKHC-Ion-10X-SOLID_CHROM1-22_v.3.3.2_highconf_triophased.vcf.gz
  DOGRU_BED=HG002_GRCh37_GIAB_highconf_CG-IllFB-IllGATKHC-Ion-10X-SOLID_CHROM1-22_v.3.3.2_highconf_noinconsistent.bed
else
  # Güncel: T2T-CHM13 v2.0 (2022, ilk eksiksiz insan genomu) ve GIAB v5.0q (2025)
  REF_URL=https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz
  KROMOZOM=chr20
  GIAB=$GIAB_ANA/v5.0q
  DOGRU_VCF=HG002_CHM13v2.0_v5.0q_smvar.vcf.gz
  DOGRU_BED=HG002_CHM13v2.0_v5.0q_smvar.benchmark.bed
fi

# Kişinin okumaları: Illumina NovaSeq, PCR'sız, ~35x. İki senaryoda da aynı okumalar kullanılır;
# okumalar önce ham hale getirilir, sonra seçilen referansa yeniden hizalanır. Böylece fark yalnızca referanstan gelir.
OKUMA_URL=https://storage.googleapis.com/deepvariant/case-study-testdata/HG002.novaseq.pcr-free.35x.dedup.grch38_no_alt.chr20.bam
OKUMA_BOLGE=chr20:10000000-15000000

# Program sürümleri (Docker yalnızca GitHub'ın makinesinde kullanılır)
GATK=broadinstitute/gatk:4.6.2.0
DEEPVARIANT=google/deepvariant:1.9.0
HAPPY=jmcdani20/hap.py:v0.3.12

IS=$(nproc 2>/dev/null || echo 4)
V=veri/$SENARYO      # indirilen ve ara dosyalar (depoya girmez)
S=sonuc/$SENARYO     # sonuçlar (depoya yazılır)
mkdir -p $V $S
zaman() { echo -e "$1\t$2" >> $S/sureler.tsv; }   # adım süresini saniye olarak kaydet
