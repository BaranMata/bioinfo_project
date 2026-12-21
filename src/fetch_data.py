"""
fetch_data.py — VERİ TOPLAMA  (Bölüm A · Baran Asar)
=====================================================

İnsan, fare ve zebra balığına ait homolog SOX2 dizilerini internetten indirip
`data/` klasörüne FASTA olarak kaydeder.

  * Protein dizileri → UniProt REST API (rest.uniprot.org)
  * DNA (CDS) dizileri → NCBI E-utilities "efetch" (rettype=fasta_cds_na)
    Not: mRNA kaydının tamamı yerine sadece proteini kodlayan bölgeyi (CDS)
    alıyoruz; böylece DNA ve protein karşılaştırmaları aynı bölgeyi temsil eder.

`data/` klasöründe dosyalar zaten varsa tekrar indirmez (--force ile zorlanır).
Projeyi internetsiz çalıştırmak için indirilen dosyalar `data/` içinde hazır durur.

Kullanım:
    python src/fetch_data.py            # eksik dosyaları indir
    python src/fetch_data.py --force    # hepsini yeniden indir
"""

import argparse
import io
import time
import urllib.request
from pathlib import Path

from Bio import SeqIO

DATA_DIR = Path(__file__).resolve().parent.parent / "data"

# Tür kısaltması → (UniProt erişim no, NCBI RefSeq mRNA erişim no, açıklama)
SOX2_SOURCES = {
    "human":     ("P48431", "NM_003106", "Homo sapiens (İnsan)"),
    "mouse":     ("P48432", "NM_011443", "Mus musculus (Fare)"),
    "zebrafish": ("Q6P0E1", "NM_213118", "Danio rerio (Zebra balığı)"),
}

# Evrimsel mesafe merdiveni için ek türler (yalnızca B7'de kullanılır; A1–B6 analizleri
# üç ana türle çalışmaya devam eder). Ayrışma zamanları B7'de, TimeTree medyan tahminleri.
LADDER_SOURCES = {
    "chicken": ("P48430", "NM_205188", "Gallus gallus (Tavuk)"),
    "frog":    ("Q6NVN0", "NM_213704", "Xenopus tropicalis (Batı pençeli kurbağa)"),
}

# Kontrol (paralog) dizisi: İnsan SRY. SOX2 ile sadece HMG-box domainini paylaşır;
# lokal hizalamanın (Smith-Waterman) domain bulma gücünü göstermek için kullanılır.
EXTRA_PROTEINS = {
    "sry_human_protein": ("Q05066", "Homo sapiens (İnsan) SRY protein — SOX ailesi paraloğu"),
}

UNIPROT_URL ="https://rest.uniprot.org/uniprotkb/{acc}.fasta"
NCBI_URL = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            "?db=nuccore&id={acc}&rettype=fasta_cds_na&retmode=text&tool=bioinfo_course_project")


def _download(url: str) -> str:
    """Bir URL'den metin indirir (basit, bağımlılıksız)."""
    req = urllib.request.Request(url, headers={"User-Agent": "bioinfo-course-project/1.0"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return r.read().decode("utf-8")


def _save_single_record(fasta_text: str, out_path: Path, new_id: str, description: str) -> None:
    """FASTA metnindeki ilk kaydı okuyup kısa, okunaklı bir başlıkla kaydeder."""
    record = next(SeqIO.parse(io.StringIO(fasta_text), "fasta"))
    record.id = new_id
    record.description = description
    with open(out_path, "w", encoding="utf-8") as handle:
        SeqIO.write(record, handle, "fasta")
    print(f"  ✔ {out_path.name:28s} {len(record.seq):5d} karakter")


def fetch_all(force: bool = False) -> None:
    DATA_DIR.mkdir(exist_ok=True)
    for species, (uniprot_acc, refseq_acc, label) in {**SOX2_SOURCES, **LADDER_SOURCES}.items():
        prot_path = DATA_DIR / f"sox2_{species}_protein.fasta"
        dna_path = DATA_DIR / f"sox2_{species}_cds.fasta"

        if force or not prot_path.exists():
            txt = _download(UNIPROT_URL.format(acc=uniprot_acc))
            _save_single_record(txt, prot_path, f"SOX2_{species}_protein",
                                f"{label} SOX2 protein | UniProt {uniprot_acc}")
            time.sleep(0.4)
        if force or not dna_path.exists():
            txt = _download(NCBI_URL.format(acc=refseq_acc))
            _save_single_record(txt, dna_path, f"SOX2_{species}_CDS",
                                f"{label} SOX2 CDS | NCBI {refseq_acc}")
            time.sleep(0.4)  # NCBI: saniyede en fazla 3 istek

    for name, (acc, label) in EXTRA_PROTEINS.items():
        path = DATA_DIR / f"{name}.fasta"
        if force or not path.exists():
            txt = _download(UNIPROT_URL.format(acc=acc))
            _save_single_record(txt, path, name.upper(), f"{label} | UniProt {acc}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="SOX2 homolog dizilerini indir")
    ap.add_argument("--force", action="store_true", help="var olan dosyaları da yeniden indir")
    fetch_all(ap.parse_args().force)
