"""
Feature table (Name, Sequence, Type, Notes; Type is always "misc") of the TRBV and TRAV nucleotide sequences, for uploading to
ClutchBio so that the V genes of assembled TCR plasmids are annotated automatically.

One row per unique V-gene block: TRBV (22) and TRAV (85 blocks covering 89 names; names with identical sequence share a row).
Each block runs from the leader ATG to the Cys104 codon and is read from the same reference tables the pipeline uses
(TRBV_TRAC_OH_frags.csv, TRBC_TRAV_OH_frags.csv), then checked by translation against V_reference_aa.csv.
J segments, CDR3s and the constants are not included: their DNA differs per construct or is not a V gene.
"""
import re
from pathlib import Path

import pandas as pd
from Bio.Seq import Seq

REF = Path(__file__).resolve().parent / "references" / "mouse"
HEADER = ["Name", "Sequence", "Type", "Notes"]


def _natkey(s):
    return [int(t) if t.isdigit() else t for t in re.findall(r"\d+|\D+", s)]


def v_blocks():
    """chain -> {gene: nt}; ATG (leader) to the Cys104 codon = left piece + right piece minus the shared 4-nt overhang."""
    ref = pd.read_csv(REF / "V_reference_aa.csv").set_index(["chain", "gene"]).v_aa.to_dict()
    out = {"TRB": {}, "TRA": {}}
    f = pd.read_csv(REF / "TRBV_TRAC_OH_frags.csv")
    for g, l, r in zip(f.trbv, f.trbv_left_frag, f.trbv_right_frag):
        out["TRB"][g] = (l + r[4:]).upper()
    f = pd.read_csv(REF / "TRBC_TRAV_OH_frags.csv")
    for g, l, r in zip(f.trav, f.trav_left_frag, f.trav_right_frag):
        out["TRA"][g] = (l + r[4:]).upper()
    for chain, d in out.items():
        for g, nt in d.items():
            assert str(Seq(nt).translate()) == ref[(chain, g)], f"{g}: nucleotide block does not translate to the V reference protein"
    return out


def library_features():
    rows = []
    vb = v_blocks()
    ohs = {"TRB": pd.read_csv(REF / "TRBV_TRAC_OHset.csv").set_index("TRBV_name"), "TRA": pd.read_csv(REF / "TRBC_TRAV_OHset.csv").set_index("TRAV_name")}
    for chain, label in (("TRB", "TRBV"), ("TRA", "TRAV")):
        by_nt = {}
        for g, nt in vb[chain].items():
            by_nt.setdefault(nt, []).append(g)
        for nt, genes in sorted(by_nt.items(), key=lambda kv: _natkey(sorted(kv[1], key=_natkey)[0])):
            genes = sorted(genes, key=_natkey)
            oh = ohs[chain].loc[genes[0], label]
            pool = ohs[chain].loc[genes[0], "set"]
            rows.append({"Name": "/".join(genes), "Sequence": nt, "Type": "misc",
                         "Notes": f"Mouse {label} V region, consensus protein from HAM-07-007-012, mouse codon-optimized; ATG (leader) to the Cys104 codon ({len(nt)} nt); "
                                  f"last nt re-coded to carry the {oh} overhang (synonymous only); {'TRAV pool ' + pool if chain == 'TRA' else 'Step-1 TRBV set ' + pool}"
                                  + (f"; same sequence for {', '.join(genes)}" if len(genes) > 1 else "")})
    return rows


def write(rows, path_base):
    df = pd.DataFrame(rows, columns=HEADER)
    df.to_csv(f"{path_base}.csv", index=False)
    df.to_csv(f"{path_base}.tsv", index=False, sep="\t")
    return df
