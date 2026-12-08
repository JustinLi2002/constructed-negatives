"""Correct only s07's descriptive conflict-side field; leave its frozen files intact."""
import argparse
import re
from pathlib import Path

import pandas as pd


def conflict_side(value):
    # ClinVar writes e.g. Likely_benign_(2); accept both observed count suffix formats.
    terms = {re.sub(r"_?\(\d+\)$", "", token) for token in value.split("|")}
    benign = bool(terms & {"Benign", "Likely_benign", "Benign/Likely_benign"})
    pathogenic = any(term.startswith(("Pathogenic", "Likely_pathogenic")) for term in terms)
    if benign and pathogenic:
        return "both"
    if benign:
        return "benign_only"
    return "pathogenic_only" if pathogenic else "neither"


def correct(project):
    work = project / "work"
    cols = ["vid", "stars", "region", "cat_primary", "fu_conf", "conf_side"]
    cohort = pd.read_csv(work / "s07_cohort_followup.tsv.gz", sep="\t", usecols=cols,
                         dtype=str, keep_default_na=False)
    conflicts = cohort.loc[cohort.cat_primary == "CONF", cols].copy()
    conflicts["conf_side_corrected"] = conflicts.fu_conf.map(conflict_side)
    primary = conflicts[conflicts.stars.astype(int) >= 1]
    counts = pd.crosstab(primary.region, primary.conf_side_corrected).reindex(
        index=["O", "U"], columns=["benign_only", "pathogenic_only", "both", "neither"], fill_value=0)
    main = pd.read_csv(work / "s07_main.tsv", sep="\t").query("analysis == 'primary'").set_index("region")
    assert (counts.sum(axis=1) == main.loc[counts.index, "CONF"]).all()
    assert conflicts.vid.is_unique
    conflicts.to_csv(work / "s07_conflict_terms_corrected.tsv.gz", sep="\t", index=False)
    counts.to_csv(work / "s07_conflict_counts_corrected.tsv", sep="\t")
    print(counts.to_string())


if __name__ == "__main__":
    assert conflict_side("Uncertain_significance_(1)|Likely_benign_(2)") == "benign_only"
    assert conflict_side("Benign(2)|Pathogenic_(1)") == "both"
    assert conflict_side("Likely_pathogenic_(2)|Uncertain_significance_(1)") == "pathogenic_only"
    assert conflict_side("Uncertain_significance_(2)") == "neither"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    correct(parser.parse_args().project)
