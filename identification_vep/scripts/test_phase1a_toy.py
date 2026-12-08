"""Exercise s06–s08 on two synthetic VCF snapshots and hand-scored predictions."""
import gzip
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd


SCRIPTS = Path(__file__).resolve().parent
SINGLE = "criteria_provided,_single_submitter"
VUS = "Uncertain_significance"


def record(vid, *, pos=None, label=VUS, star=True, af=None, extra="", missense=True):
    fields = [f"CLNSIG={label}", f"CLNREVSTAT={SINGLE if star else 'no_assertion_criteria_provided'}",
              "CLNVC=single_nucleotide_variant", "MC=SO|" + ("missense_variant" if missense else "synonymous_variant"),
              f"GENEINFO=G{vid}:{vid}"]
    if af is not None:
        fields.append(f"AF_EXAC={af}")
    if extra:
        fields.append(extra)
    return f"1\t{pos or vid}\t{vid}\tA\tT\t.\t.\t{';'.join(fields)}\n"


def snapshot(path, rows):
    path.parent.mkdir(parents=True)
    with gzip.open(path, "wt") as stream:
        stream.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        stream.writelines(rows)


def run(script, root, *args):
    subprocess.run([sys.executable, "-P", "-E", SCRIPTS / script, root, *map(str, args)],
                   check=True, stdout=subprocess.DEVNULL)


def test(root):
    work = root / "work"
    work.mkdir()
    baseline = [record(1, af=.001, extra="AF_ESP=0.02", label=VUS + "|other"),
                record(2, af=.01), record(3), record(4, af=.0001), record(5, af=.001),
                record(6, af=.00001), record(7, af=.005), record(8, af=.051), record(9),
                record(10, af=0), record(11, star=False), record(12, af=.03), record(13),
                record(14), record(14, pos=140, missense=False)]
    follow = [record(1, label="Benign", af=.001), record(2, label="Likely_benign"),
              record(3, label="Pathogenic"), record(4, label="Likely_pathogenic", star=False),
              record(5), record(6, label="Conflicting_classifications_of_pathogenicity",
                                extra="CLNSIGCONF=Likely_benign(1)|Pathogenic(1)"),
              record(7, label="drug_response"), record(80, pos=8, label="Benign"),
              record(9, pos=90), record(9, pos=91), record(10, label="Benign", star=False),
              record(11, label="Benign", star=False), record(12, label="Benign", missense=False),
              record(13, label="Benign"), record(14)]
    snapshot(root / "data/clinvar_20231203/clinvar_20231203.vcf.gz", baseline)
    snapshot(root / "data/clinvar/clinvar.vcf.gz", follow)
    run("s06_baseline_cohort.py", root)
    run("s07_link_followup.py", root, 100)

    def read(name):
        return pd.read_csv(work / name, sep="\t")

    cohort = read("s07_cohort_followup.tsv.gz").set_index("vid")
    assert set(cohort.index) == set(range(1, 14))
    assert list(cohort.loc[[1, 2, 3, 4, 5, 8], "k"]) == [4, 3, 0, 1, 2, 5]
    assert cohort.loc[8, "cat_s1"] == "BLB_1plus" and cohort.loc[9, "cat_s1"] == "UNMATCHED"
    assert cohort.loc[6, "conf_side"] == "both"
    tables = read("s07_main.tsv").set_index(["analysis", "region"])
    cols = ["BLB_1plus", "BLB_0", "PLP_1plus", "PLP_0", "VUS", "CONF", "OTHER", "UNMATCHED"]
    assert list(tables.loc[("primary", "O"), cols]) == [2, 0, 0, 0, 0, 0, 0, 1]
    assert list(tables.loc[("primary", "U"), cols]) == [2, 1, 1, 1, 1, 1, 1, 1]
    assert tables.loc[("S1_position_match", "total"), "events"] == 5
    assert tables.loc[("S2_any_review_level", "total"), "events"] == 6
    der = read("s07_derived.tsv").query("analysis == 'primary'").set_index("quantity")
    for name, expected in {"p_O": 2/3, "p_U": 2/9, "ratio": 3, "diff": 4/9, "s_U": .5}.items():
        assert np.isclose(der.loc[name, "estimate"], expected)

    # Two positives, three follow-up benign controls with scores, one unrelated control.
    # A ranks both positives first. B ties the second positive with all negatives.
    ids = [101, 102, 1, 2, 13, 200]
    a = np.array([1., 1., 0., 0., 0., 0.])
    b = np.array([1., 0., 0., 0., 0., 0.])
    pairs = [("pg_BayesDel (addAF)", "pg_BayesDel (noAF)"), ("am", "ESM1b_comb"), ("am", "revel")]
    t = pd.DataFrame(dict(vid=list(map(str, ids)), gene=[f"G{i}" for i in ids], y=a.astype(int),
                          af_max=[.001,.001,.001,.01,0,.1], k=[2,2,2,3,0,5],
                          am=a, revel=b, pg_ESM1b=-b, esm1b=np.nan))
    t[pairs[0][0]], t[pairs[0][1]] = a, b
    t.to_parquet(work / "target.parquet")
    pd.DataFrame([dict(A=x,B=y,rule="R1",D_O=.25,D_target=.25) for x,y in pairs]).to_csv(
        work / "s04_results.tsv", sep="\t", index=False)
    pd.DataFrame([dict(A=x,B=y,row="D_vus",delta=.25,lo=0,hi=.5) for x,y in pairs]).to_csv(
        work / "s05_vus_target.tsv", sep="\t", index=False)
    run("s08_newly_benign.py", root, 100, 2, 2)
    results = read("s08_results.tsv")
    for region,n in (("O",1),("U",2),("all",3)):
        rows = results[results.row == "newly_benign_" + region]
        assert len(rows) == 3 and (rows.n_neg == n).all() and (rows.genes == n).all()
        if region == "O":
            assert rows.delta.isna().all()
        else:
            assert (rows.auroc_A == 1).all() and (rows.auroc_B == .75).all() and (rows.delta == .25).all()
    assert "c_new" not in set(results.row)
    run("s08_newly_benign.py", root, 30, 2, 4)
    assert read("s08_results.tsv").query("row.str.startswith('newly_benign')").delta.isna().all()


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        test(Path(directory))
    print("Toy s06, s07 and s08 checks passed.")
