#!/usr/bin/env python
"""Record size, sha256 and header lines of the GO phase 0 downloads in DOWNLOADS.tsv.

Usage: python -I verify_downloads.py <project_root>
EBI GOA and the GO release archive publish no checksums for these files, so the check is
the byte count the server reported (Content-Length, also in work/download_log.tsv) plus
the release headers; sha256 is recorded for later integrity checks.
"""
import gzip
import hashlib
import sys
from pathlib import Path

FILES = [
    ("G1", "data/goa_248_current/goa_human.gaf.gz", 11091448,
     "GOA human GAF, current release (248) on 2026-11-30",
     "https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN/goa_human.gaf.gz"),
    ("G2", "data/goa_220/goa_human.gaf.220.gz", 8762569,
     "GOA human GAF release 220 (2023-12-04)",
     "https://ftp.ebi.ac.uk/pub/databases/GO/goa/old/HUMAN/goa_human.gaf.220.gz"),
    ("G4", "data/go_obo_20231115/go-basic.obo", 31136976,
     "GO go-basic.obo, release 2023-11-15 (the release public on 2023-12-04)",
     "https://release.geneontology.org/2023-11-15/ontology/go-basic.obo"),
    ("G5", "data/goa_gpi_220/goa_human.gpi.220.gz", 603584,
     "GOA human GPI release 220 (2023-12-04), substitute for the archived reference proteome",
     "https://ftp.ebi.ac.uk/pub/databases/GO/goa/old/HUMAN/goa_human.gpi.220.gz"),
]
KEYS = ("gaf-version", "gpi-version", "date-generated", "go-version", "data-version",
        "format-version")


def header(path):
    op = gzip.open if path.suffix == ".gz" else open
    keep = []
    with op(path, "rt", encoding="utf-8", errors="replace") as f:
        for i, line in enumerate(f):
            if i > 60:
                break
            s = line.strip().lstrip("!")
            if any(s.startswith(k) for k in KEYS):
                keep.append(s)
    return "; ".join(keep)


def main():
    root = Path(sys.argv[1])
    rows = ["item\tfile\tbytes\texpected_bytes\tsize_ok\tsha256\theader\tdescription\turl"]
    for item, rel, exp, desc, url in FILES:
        p = root / rel
        if not p.exists():
            print(f"{item}: not downloaded ({rel})")
            continue
        h = hashlib.sha256()
        with open(p, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        size = p.stat().st_size
        hd = header(p)
        rows.append(f"{item}\t{rel}\t{size}\t{exp}\t{size == exp}\t{h.hexdigest()}\t{hd}\t{desc}\t{url}")
        print(f"{item}: {size:,} bytes (expected {exp:,}, ok={size == exp}) sha256 {h.hexdigest()[:16]}…  {hd}")
    (root / "DOWNLOADS.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
