"""Run only the Swiss-Prot arm, independently of the earlier reconstruction."""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

from prepare import readfa
from run import D, analysis, step

def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()

def checked_inputs(fasta, gpi):
    import pandas as pd
    meta = json.loads((D/"sources.json").read_text())
    assert digest(fasta) == meta["members"]["uniprot_sprot.fasta.gz"]
    expected = json.loads((D/"coverage.json").read_text())
    accessions = set(pd.read_parquet(gpi).query("canonical").protein)
    records = list(readfa(fasta, True))
    proteins = dict(records)
    assert len(records) == len(proteins) == expected["human_canonical"]
    assert len(accessions) == expected["gpi"]
    standard = set("ACDEFGHIKLMNPQRSTVWY")
    selected = sorted(k for k in accessions & proteins.keys() if proteins[k] and
                      sum(aa not in standard for aa in proteins[k]) <= .05 * len(proteins[k]))
    assert len(selected) == expected["full_sp"]["n"]
    data = "".join(">"+k+"\n"+proteins[k]+"\n" for k in selected).encode()
    assert hashlib.sha256(data).hexdigest() == expected["full_sp"]["sha256"]
    print("Validated Swiss-Prot input:", len(selected), "proteins", flush=True)
    return data

def invoke(script):
    subprocess.run([sys.executable, "-B", "-X", "utf8", script], cwd=D, check=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-only", action="store_true", help="check both archived sequence formats and stop before scoring")
    args = parser.parse_args()
    manifest = D/"sources.json"
    initial = manifest.read_bytes()
    metadata = json.loads(initial)
    fasta = D/"sources"/"uniprot_sprot.fasta.gz"
    archive = D/"sources"/metadata["url"].split("/")[-1]
    gpi = D.parent/"work"/"gpi.parquet"
    if not gpi.exists():
        raise SystemExit("Generate GOA baseline files first. See README.md.")
    if not fasta.exists() or not archive.exists():
        try:
            invoke("download.py")
        finally:
            manifest.write_bytes(initial)
    assert digest(archive) == metadata["sha256"]
    data = checked_inputs(fasta, gpi)
    for subdir in ("work","out","logs"):
        (D/"full_sp"/subdir).mkdir(parents=True, exist_ok=True)
    dest = D/"full_sp/work/query.fa"
    if dest.exists():
        assert dest.read_bytes() == data
    else:
        dest.write_bytes(data)
    invoke("audit_archive.py")
    if not args.prepare_only:
        step("full_sp", "seq.py embed")
        analysis("full_sp")

if __name__=="__main__":
    main()
