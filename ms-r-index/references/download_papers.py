"""
Download all referenced papers for ms-r-index project.
Uses arXiv, LIPIcs, bioRxiv, and Semantic Scholar.
"""
import urllib.request
import urllib.parse
import json
import os
import time
import sys

OUTDIR = os.path.dirname(os.path.abspath(__file__))

HEADERS = {
    "User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 "
                  "(KHTML, like Gecko) Chrome/120.0.0.0 Safari/537.36",
    "Accept": "application/pdf,application/octet-stream,*/*",
}

PAPERS = [
    {
        "key": "BW94",
        "filename": "BW94_BurrowsWheeler1994_BWT.pdf",
        "urls": [
            "https://www.hpl.hp.com/techreports/Compaq-DEC/SRC-RR-124.pdf",
            "https://www.cs.ox.ac.uk/people/richard.bird/online/BurrowsWheeler.pdf",
        ],
    },
    {
        "key": "FM00",
        "filename": "FM00_FerraginalManzini2000_FMIndex.pdf",
        "urls": [
            "https://people.unipmn.it/manzini/papers/focs00draft.pdf",
            "https://www.mi.fu-berlin.de/wiki/pub/ABI/RnaSeqP4/ANNUAL_SYMPOSIUM_ON_FOUNDATIONS_OF_COMPUTER_SCIENCE_2000_FerraginaOpportunistic_Data_Structures_with_Applications.pdf",
        ],
    },
    {
        "key": "GNP20",
        "filename": "GNP20_GagieNavarroPrezzaJACM2020_rIndex.pdf",
        "urls": ["https://arxiv.org/pdf/1803.09520.pdf"],
    },
    {
        "key": "NT21",
        "filename": "NT21_NishimotoTabei2021_OptimalBWTRuns.pdf",
        "urls": [
            "https://arxiv.org/pdf/2006.05104.pdf",
            "https://drops.dagstuhl.de/storage/00lipics/lipics-vol198-icalp2021/LIPIcs.ICALP.2021.101/LIPIcs.ICALP.2021.101.pdf",
        ],
    },
    {
        "key": "KP18",
        "filename": "KP18_KempaPrezzaSTOC2018_StringAttractors.pdf",
        "urls": ["https://arxiv.org/pdf/1710.10888.pdf"],
    },
    {
        "key": "KK20",
        "filename": "KK20_KempaKociumakaFOCS2020_BWTConjecture.pdf",
        "urls": ["https://arxiv.org/pdf/1912.03642.pdf"],
    },
    {
        "key": "BCGR19",
        "filename": "BCGR19_BoucherEtAl2019_PrefixFreeParsing.pdf",
        "urls": ["https://arxiv.org/pdf/1803.11245.pdf"],
    },
    {
        "key": "MOVE24",
        "filename": "MOVE24_BertramFischerNalbach2024_MoveR.pdf",
        "urls": [
            "https://drops.dagstuhl.de/storage/00lipics/lipics-vol301-sea2024/LIPIcs.SEA.2024.1/LIPIcs.SEA.2024.1.pdf",
        ],
    },
    {
        "key": "EBWT24",
        "filename": "EBWT24_BoucherEtAl2024_rIndexingEBWT.pdf",
        "urls": [
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC11090108/pdf/nihms-1804799.pdf",
        ],
    },
    {
        "key": "NAV21",
        "filename": "NAV21_Navarro2021_IndexingRepetitiveCollections.pdf",
        "urls": ["https://arxiv.org/pdf/2004.02781.pdf"],
    },
    {
        "key": "SIR20",
        "filename": "SIR20_SirenEtAl2020_HaplotypeAwareGraphIndex.pdf",
        "urls": [
            "https://arxiv.org/pdf/1805.03834.pdf",
            "https://www.biorxiv.org/content/10.1101/559583v1.full.pdf",
        ],
    },
    {
        "key": "CENZ24",
        "filename": "CENZ24_CenzatoEtAl2024_BWTVariantsSurvey.pdf",
        "urls": ["https://arxiv.org/pdf/2202.13235.pdf"],
    },
    {
        "key": "HPRC23",
        "filename": "HPRC23_HPRC2023_DraftHumanPangenome.pdf",
        "urls": [
            "https://www.biorxiv.org/content/10.1101/2022.07.09.499321v2.full.pdf",
            "https://www.biorxiv.org/content/10.1101/2022.07.09.499321v1.full.pdf",
        ],
    },
    {
        "key": "MONI21",
        "filename": "MONI21_RossiEtAl2022_MONIPangenomicIndex.pdf",
        "urls": [
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC8892979/pdf/nihms-1804794.pdf",
            "https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8892979/pdf/",
        ],
    },
    {
        "key": "GAGIE19",
        "filename": "GAGIE19_GagieNavarroPrezzaSODA2018_rIndex.pdf",
        "urls": ["https://arxiv.org/pdf/1710.10454.pdf"],
    },
    {
        "key": "DURBIN14",
        "filename": "DURBIN14_Durbin2014_PBWT.pdf",
        "urls": [
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC3998136/pdf/btu014.pdf",
        ],
    },
    {
        "key": "RUBIO23",
        "filename": "RUBIO23_RubioMedinaEtAl2023_IndexingPBWT.pdf",
        "urls": [
            "https://drops.dagstuhl.de/storage/00lipics/lipics-vol191-spire2023/LIPIcs.SPIRE.2023.20/LIPIcs.SPIRE.2023.20.pdf",
            "https://drops.dagstuhl.de/storage/00lipics/lipics-vol191-spire2023/LIPIcs.SPIRE.2023.21/LIPIcs.SPIRE.2023.21.pdf",
        ],
    },
]


def download_pdf(url, dest_path, timeout=60):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        content = resp.read()
    if content[:4] != b'%PDF':
        raise ValueError(f"Not a PDF (got: {content[:8]!r})")
    with open(dest_path, "wb") as f:
        f.write(content)
    return len(content)


results = []

for paper in PAPERS:
    key = paper["key"]
    dest = os.path.join(OUTDIR, paper["filename"])

    if os.path.exists(dest) and os.path.getsize(dest) > 10000:
        sz = os.path.getsize(dest) // 1024
        print(f"[SKIP]  {key}: already exists ({sz} KB)")
        results.append((key, "ok", paper["filename"], "cached"))
        continue

    print(f"\n[{key}]")
    success = False
    for url in paper["urls"]:
        print(f"  Trying: {url[:80]}")
        try:
            size = download_pdf(url, dest)
            print(f"  -> OK ({size // 1024} KB)")
            results.append((key, "ok", paper["filename"], url))
            success = True
            time.sleep(2)
            break
        except Exception as e:
            print(f"  -> FAIL: {e}")
        time.sleep(1)

    if not success:
        results.append((key, "not_found", paper["filename"], ""))


# ── Write README ──────────────────────────────────────────────────────────────
CITATIONS = {
    "BW94":   ("Burrows & Wheeler 1994",    "A block-sorting lossless data compression algorithm. Technical Report 124, DEC."),
    "FM00":   ("Ferragina & Manzini 2000",  "Opportunistic data structures with applications. FOCS 2000, pp.390-398."),
    "GNP20":  ("Gagie, Navarro, Prezza 2020","Fully functional suffix trees and optimal text searching in BWT-runs bounded space. JACM 67(1):2. arXiv:1803.09520"),
    "NT21":   ("Nishimoto & Tabei 2021",    "Optimal-time queries on BWT-runs compressed indexes. ICALP 2021. arXiv:2006.05104"),
    "KP18":   ("Kempa & Prezza 2018",       "At the roots of dictionary compression: String attractors. STOC 2018. arXiv:1710.10888"),
    "KK20":   ("Kempa & Kociumaka 2020",    "Resolution of the Burrows-Wheeler transform conjecture. FOCS 2020. arXiv:1912.03642"),
    "BCGR19": ("Boucher et al. 2019",       "Prefix-free parsing for building big BWTs. Algorithmica 82(6):1722-1748. arXiv:1803.11245"),
    "MOVE24": ("Bertram, Fischer, Nalbach 2024","Move-r: Optimizing the r-index. SEA 2024. LIPIcs vol.301"),
    "EBWT24": ("Boucher et al. 2024",       "r-Indexing the eBWT. Information and Computation 2024. PMC11090108"),
    "NAV21":  ("Navarro 2021",              "Indexing highly repetitive string collections, Part I. ACM Comput.Surveys 54(2):29. arXiv:2004.02781"),
    "SIR20":  ("Siren et al. 2020",         "Haplotype-aware graph indexes. Bioinformatics 36(2):400-407. arXiv:1805.03834"),
    "CENZ24": ("Cenzato et al. 2024",       "A survey of BWT variants for string collections. Bioinformatics 2024. arXiv:2202.13235"),
    "HPRC23": ("HPRC 2023",                 "A draft human pangenome reference. Nature 617:312-324. bioRxiv:2022.07.09.499321"),
    "MONI21": ("Rossi et al. 2022",         "MONI: A pangenomic index for finding maximal exact matches. J.Comp.Biology 29(2):169-187. PMC8892979"),
    "GAGIE19":("Gagie, Navarro, Prezza 2018","Optimal-time text indexing in BWT-runs bounded space. SODA 2018. arXiv:1710.10454"),
    "DURBIN14":("Durbin 2014",              "Efficient haplotype matching using the positional BWT (PBWT). Bioinformatics 30(9):1266-1272. PMC3998136"),
    "RUBIO23":("Rubio-Medina et al. 2023",  "Indexing the positional BWT. SPIRE 2023, pp.244-257."),
}

readme = [
    "# References — Downloaded Papers",
    "",
    "All 17 papers cited in `ms_r_index_paper.tex` and `thesis_expansion.tex`.",
    "",
    "| Key | Status | File |",
    "|-----|--------|------|",
]
for key, status, filename, url in results:
    icon = "OK" if status == "ok" else "NOT FOUND"
    readme.append(f"| `{key}` | {icon} | `{filename}` |")

readme += ["", "## Full Citations", ""]
for key, (authors, citation) in CITATIONS.items():
    readme.append(f"**[{key}]** {authors}. {citation}\n")

with open(os.path.join(OUTDIR, "README.md"), "w", encoding="utf-8") as f:
    f.write("\n".join(readme))

# Print summary
print("\n\n=== SUMMARY ===")
ok = [k for k, s, _, _ in results if s == "ok"]
fail = [k for k, s, _, _ in results if s != "ok"]
print(f"Downloaded: {len(ok)}/{len(results)}")
if ok:
    print("  OK:    " + ", ".join(ok))
if fail:
    print("  FAIL:  " + ", ".join(fail))
print("\nREADME.md written.")
