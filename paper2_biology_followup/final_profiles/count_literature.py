"""Human NCBI GeneID -> number of distinct linked PMIDs in a pinned gzip snapshot."""
from array import array
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
SOURCE = OUT.parent / "gene2pubmed_20261201.gz"


def main():
    assert SOURCE.stat().st_size == 293682115
    with SOURCE.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    pairs = array("Q")
    with gzip.open(SOURCE, "rb") as f:
        assert f.readline().lower().strip().split() == [b"#tax_id", b"geneid", b"pubmed_id"]
        for line in f:
            if line.startswith(b"9606\t"):
                _, gene, pmid = line.rstrip().split(b"\t")
                gene, pmid = int(gene), int(pmid)
                assert 0 < gene < 2**32 and 0 < pmid < 2**32
                pairs.append(gene << 32 | pmid)
    unique = np.unique(np.frombuffer(pairs, dtype=np.uint64))
    ids, counts = np.unique(unique >> 32, return_counts=True)
    pd.DataFrame({"gene_id": ids, "linked_pmids": counts}).to_csv(
        OUT / "human_gene_pubmed_counts.tsv", sep="\t", index=False)
    meta = dict(url="https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2pubmed.gz",
                snapshot="2026-12-01", bytes=SOURCE.stat().st_size, sha256=digest,
                human_rows=len(pairs), unique_human_gene_pmid_pairs=len(unique), linked_genes=len(ids))
    (OUT / "literature_source.json").write_text(json.dumps(meta, indent=2)+"\n", encoding="utf-8")
    print(meta)


if __name__ == "__main__":
    main()
