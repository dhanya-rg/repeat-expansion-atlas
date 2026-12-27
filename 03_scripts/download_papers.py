import os
import time
import urllib.request
import webbrowser
from pathlib import Path

# Base output directory
BASE_DIR = Path("01_literature")

# Organized by Clusters A, B, and C from reading_log.csv
CLUSTERS = {
    "Cluster_A_TNR_HD": [
        ("Paulson_2018_HCN", "10.1016/B978-0-444-63233-3.00009-9", "https://doi.org/10.1016/B978-0-444-63233-3.00009-9"),
        ("Orr_Zoghbi_2007_AnnuRev", "10.1146/annurev.neuro.29.051605.113042", "https://doi.org/10.1146/annurev.neuro.29.051605.113042"),
        ("Bates_2015_NatRevDisPrimers", "10.1038/nrdp.2015.5", "https://doi.org/10.1038/nrdp.2015.5"),
        ("Tabrizi_2022_NatRevNeurol", "10.1038/s41582-022-00718-w", "https://doi.org/10.1038/s41582-022-00718-w"),
        ("Lee_2025_Cell", None, "https://pubmed.ncbi.nlm.nih.gov/?term=Lee+2025+Single-neuron+somatic+CAG+expansion+Huntington"),
        ("Matuszek_2025_NatGenet", None, "https://pubmed.ncbi.nlm.nih.gov/?term=Matuszek+2025+base+editing+somatic+repeat+Huntington"),
    ],
    "Cluster_B_C9orf72_ASO": [
        ("DeJesus-Hernandez_2011_Neuron", "10.1016/j.neuron.2011.09.011", "https://doi.org/10.1016/j.neuron.2011.09.011"),
        ("Renton_2011_Neuron", "10.1016/j.neuron.2011.09.010", "https://doi.org/10.1016/j.neuron.2011.09.010"),
        ("Geng_Cai_2024_FrontMolNeuro", "10.3389/fnmol.2024.1342110", "https://doi.org/10.3389/fnmol.2024.1342110"),
        ("Haeusler_2014_Nature", "10.1038/nature13124", "https://doi.org/10.1038/nature13124"),
        ("Raguseo_2023_NatCommun", "10.1038/s41467-023-40521-1", "https://www.nature.com/articles/s41467-023-40521-1.pdf"),
        ("Ash_2013_Neuron", "10.1016/j.neuron.2013.02.004", "https://doi.org/10.1016/j.neuron.2013.02.004"),
        ("Zhang_2015_Nature", "10.1038/nature14973", "https://doi.org/10.1038/nature14973"),
        ("Ito_2024_ACTN", None, "https://pubmed.ncbi.nlm.nih.gov/?term=Ito+2024+sense-strand+antisense+oligonucleotide+C9orf72"),
        ("McEachin_2025_Cell", None, "https://pubmed.ncbi.nlm.nih.gov/?term=McEachin+2025+BIIB078+C9orf72+postmortem"),
    ],
    "Cluster_C_Models_Instability": [
        ("Mangiarini_1996_Cell", "10.1016/S0092-8674(00)81369-0", "https://doi.org/10.1016/S0092-8674(00)81369-0"),
        ("Khristich_Mirkin_2020_JBC", "10.1074/jbc.REV119.009677", "https://doi.org/10.1074/jbc.REV119.009677"),
        ("Gomes-Pereira_2023_NatCommun", None, "https://pubmed.ncbi.nlm.nih.gov/?term=Gomes-Pereira+2023+MutSbeta+MutLgamma+repeat+expansion"),
        ("Paulson_2021_NatRevMCB", None, "https://pubmed.ncbi.nlm.nih.gov/?term=Paulson+2021+repeat+expansion+diseases+Nature+Reviews"),
    ],
}

HEADERS = {"User-Agent": "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7)"}

def try_download_pdf(url: str, dest: Path) -> bool:
    """Attempt direct download only if the URL points to a PDF."""
    if not url.lower().endswith(".pdf"):
        return False
    try:
        req = urllib.request.Request(url, headers=HEADERS)
        with urllib.request.urlopen(req, timeout=20) as resp:
            content_type = resp.headers.get("Content-Type", "").lower()
            data = resp.read()
            if "pdf" in content_type or data.startswith(b"%PDF"):
                dest.write_bytes(data)
                return True
    except Exception as e:
        print(f"  [skip direct download] {e}")
    return False

def main():
    open_in_browser = []

    for cluster_name, papers in CLUSTERS.items():
        cluster_dir = BASE_DIR / cluster_name
        cluster_dir.mkdir(parents=True, exist_ok=True)
        print(f"\n=== {cluster_name} ===")

        for paper_id, doi, url in papers:
            pdf_path = cluster_dir / f"{paper_id}.pdf"
            if pdf_path.exists():
                print(f"  [exists] {pdf_path}")
                continue

            if try_download_pdf(url, pdf_path):
                print(f"  [downloaded] {pdf_path}")
            else:
                print(f"  [open in browser] {paper_id} -> {url}")
                open_in_browser.append((cluster_name, paper_id, url))

    if open_in_browser:
        print(f"\nOpening {len(open_in_browser)} article/PubMed pages in your browser...")
        print("Save each PDF into its matching folder inside 01_literature/ as <Paper_ID>.pdf")
        for _, _, url in open_in_browser:
            webbrowser.open(url)
            time.sleep(0.4)

if __name__ == "__main__":
    main()
