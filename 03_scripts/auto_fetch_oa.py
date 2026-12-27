import csv
import json
import re
import urllib.request
from pathlib import Path

CSV_PATH = Path("01_literature/reading_log.csv")
OUT_DIR = Path("01_literature/downloaded_oa")
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Unpaywall requires a valid email address in the query string
EMAIL = "dhanyagan2009@gmail.com"
HEADERS = {"User-Agent": "Mozilla/5.0"}

def extract_doi(url: str):
    if not url:
        return None
    m = re.search(r"(10\.\d{4,9}/[^\s\"'>]+)", url)
    return m.group(1).rstrip(".,)") if m else None

def download_file(pdf_url: str, dest: Path) -> bool:
    try:
        req = urllib.request.Request(pdf_url, headers=HEADERS)
        with urllib.request.urlopen(req, timeout=20) as resp:
            data = resp.read()
            if data.startswith(b"%PDF"):
                dest.write_bytes(data)
                return True
    except Exception:
        pass
    return False

with open(CSV_PATH, newline="", encoding="utf-8") as f:
    reader = csv.DictReader(f)
    for row in reader:
        paper_id = row["Paper_ID"].strip()
        url = row.get("Source_URL", "").strip()
        dest = OUT_DIR / f"{paper_id}.pdf"

        if dest.exists():
            print(f"[already exists] {paper_id}")
            continue

        # 1. If the URL is already a direct PDF, download it
        if url.lower().endswith(".pdf"):
            if download_file(url, dest):
                print(f"[downloaded direct] {paper_id}")
                continue

        # 2. Otherwise, check Unpaywall for a free OA PDF using the DOI
        doi = extract_doi(url)
        if not doi:
            print(f"[no DOI - search manually] {paper_id} -> {url}")
            continue

        try:
            api_url = f"https://api.unpaywall.org/v2/{doi}?email={EMAIL}"
            with urllib.request.urlopen(api_url, timeout=15) as resp:
                info = json.loads(resp.read().decode("utf-8"))
            best = info.get("best_oa_location") or {}
            pdf_url = best.get("url_for_pdf")
            if pdf_url and download_file(pdf_url, dest):
                print(f"[downloaded OA] {paper_id} ({doi})")
            elif best.get("url"):
                print(f"[OA webpage only] {paper_id} -> {best['url']}")
            else:
                print(f"[paywalled] {paper_id} ({doi})")
        except Exception as e:
            print(f"[error] {paper_id}: {e}")
