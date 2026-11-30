#!/usr/bin/env python
"""
Design a Gibson/HiFi assembly for ONE cloning plasmid (Step-1 KanR or Step-2 CamR) from vectors/*.csv.

Plan: (1) PCR the backbone block (ori + resistance) from the source plasmid with plain primers,
      (2) order the insert as a gene fragment carrying homology arms identical to the backbone ends,
      (3) assemble the two fragments (they overlap at both ends) into the circular plasmid.
The script writes the gene fragment, the primers, an in-silico assembly check, and a protocol summary.

usage: uv run python TCRAFT/scripts/gibson_part.py pKL0031 [--arm 30] [--outdir output/clone_9686]
"""
import argparse
import re
import sys
from pathlib import Path

import pandas as pd
from Bio.SeqUtils import MeltingTemp as mt

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from TCRAFT.overhang_tools import rc  # noqa: E402

VEC = ROOT / "TCRAFT" / "references" / "mouse" / "vectors"


def read_fa(p):
    return "".join(l.strip() for l in open(p) if not l.startswith(">")).upper()


def tm(s):
    return round(mt.Tm_NN(s, Na=50, Mg=1.5, dNTPs=0.2), 1)


def gc(s):
    return round(100 * (s.count("G") + s.count("C")) / len(s), 1)


def pick_primer(seq, min_tm=60.0):
    for n in range(18, 33):
        p = seq[:n]
        if tm(p) >= min_tm and p[-1] in "GC":
            return p
    return seq[:26]


def max_homopolymer(s):
    return max(len(m.group()) for m in re.finditer(r"A+|C+|G+|T+", s))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("plasmid")
    ap.add_argument("--arm", type=int, default=30)
    ap.add_argument("--outdir", default=None)
    a = ap.parse_args()

    s1 = pd.read_csv(VEC / "Step1_TRBV_plasmids.csv").drop_duplicates("plasmid").set_index("plasmid")
    s2 = pd.read_csv(VEC / "Step2_TRAV_plasmids.csv").drop_duplicates("plasmid").set_index("plasmid")
    if a.plasmid in s1.index:
        step, seq, desc = 1, s1.loc[a.plasmid, "Sequence"], s1.loc[a.plasmid, "Construct map"]
        sk, tmpl_name = read_fa(VEC / "skeleton_KanR_ori.fa"), "pKL0015"
    elif a.plasmid in s2.index:
        step, seq, desc = 2, s2.loc[a.plasmid, "Sequence"], s2.loc[a.plasmid, "Construct map"]
        sk, tmpl_name = read_fa(VEC / "skeleton_CamR_ori.fa"), "pKL0010"
    else:
        sys.exit(f"{a.plasmid} not found in the Step 1 / Step 2 plasmid tables")
    tmpl = read_fa(VEC / "source" / f"{tmpl_name}.fa")
    assert seq.startswith(sk), "plasmid does not start with its backbone block"
    insert = seq[len(sk):]
    L = a.arm
    out = Path(a.outdir or ROOT / "output" / f"gibson_{a.plasmid}")
    out.mkdir(parents=True, exist_ok=True)

    # ---- backbone PCR primers (plain, no tails): block start / block end
    fwd = pick_primer(sk)
    rev = pick_primer(rc(sk))
    tt = tmpl + tmpl[:60]  # circular template
    n_f, n_fr = len(re.findall("(?=%s)" % fwd, tt)), len(re.findall("(?=%s)" % rc(fwd), tt))
    n_r, n_rr = len(re.findall("(?=%s)" % rev, tt)), len(re.findall("(?=%s)" % rc(rev), tt))
    i0 = tt.index(fwd)
    j1 = tt.index(rc(rev)) + len(rev)
    product = tt[i0:j1]
    pcr_ok = product == sk
    diffs = [i for i, (x, y) in enumerate(zip(product, sk)) if x != y] if len(product) == len(sk) else ["length differs"]

    # ---- gene fragment: left arm = end of backbone, right arm = start of backbone
    left, right = sk[-L:], sk[:L]
    gblock = left + insert + right
    # ---- in-silico assembly of PCR product + gene fragment
    assert product[-L:] == gblock[:L] and gblock[-L:] == product[:L], "overlaps do not match"
    assembled = product + gblock[L:-L]
    ok = assembled == seq

    with open(out / f"{a.plasmid}_gBlock_with_arms.fa", "w") as f:
        f.write(f">{a.plasmid}_gene_fragment | {L}-nt arms + insert | {len(gblock)} bp\n{gblock}\n")
    with open(out / f"{a.plasmid}_insert_only.fa", "w") as f:
        f.write(f">{a.plasmid}_insert_only | {len(insert)} bp\n{insert}\n")
    pd.DataFrame([
        dict(primer=f"{a.plasmid}_bb_F", sequence=fwd, length=len(fwd), Tm_C=tm(fwd), GC_pct=gc(fwd), anneals_to=f"{tmpl_name} block start"),
        dict(primer=f"{a.plasmid}_bb_R", sequence=rev, length=len(rev), Tm_C=tm(rev), GC_pct=gc(rev), anneals_to=f"{tmpl_name} block end"),
    ]).to_csv(out / f"{a.plasmid}_backbone_primers.csv", index=False)
    (out / f"{a.plasmid}_assembled.fa").write_text(f">{a.plasmid} (in-silico Gibson product) | {len(assembled)} bp\n{assembled}\n")

    print(f"{a.plasmid} (Step {step}): {desc}")
    print(f"  backbone block {len(sk)} bp | insert {len(insert)} bp | gene fragment {len(gblock)} bp (arms {L} nt) | plasmid {len(seq)} bp")
    print(f"  backbone PCR from {tmpl_name}: F {fwd} (Tm {tm(fwd)}, {len(fwd)} nt) | R {rev} (Tm {tm(rev)}, {len(rev)} nt)")
    print(f"  primer sites in {tmpl_name}: F fwd/rc = {n_f}/{n_fr}, R fwd/rc = {n_r}/{n_rr} (want 1/0 each) | product = {len(product)} bp, identical to designed backbone: {pcr_ok}", "" if pcr_ok else f"(differences at {diffs[:5]})")
    print(f"  overlap arms: left Tm {tm(left)} GC {gc(left)}% | right Tm {tm(right)} GC {gc(right)}%")
    print(f"  gene fragment GC {gc(gblock)}% | longest homopolymer {max_homopolymer(gblock)} | AarI/BsaI/BsmBI/BbsI/SapI irrelevant for Gibson")
    print(f"  in-silico Gibson product identical to {a.plasmid} in the plasmid table: {ok}")
    print(f"  files in {out}")


if __name__ == "__main__":
    main()
