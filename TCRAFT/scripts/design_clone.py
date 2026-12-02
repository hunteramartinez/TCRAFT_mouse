#!/usr/bin/env python
"""
Design ONE TCR clone for either (or all) of the cloning routes, from the TCR's V/J genes and CDR3s.

  --route clutchbio   a ClutchBio Genie input CSV (Level-0 parts + Level 1/2/3 assemblies) in the format of
                      docs/TCRAFT example Genie inputs - 20261117 inputs.csv, plus the expected assembly products.
  --route vector      our own vector plan: the Step-1 (KanR) and Step-2 (CamR) plasmids for this TCR from
                      references/mouse/vectors, Gibson designs for them, SnapGene maps, and one order list.
  --route fragments   fragment-only plan (no cloning vectors except the pMSCV destination); one CSV + SnapGene maps.
  --route all         everything above.

The CDR3 oligo is generated once (seeded) and shared by all routes; pass --oligo-csv to reuse an existing oligo.
TCR input: either --clone-id N --clonotypes <paired clonotype CSV>, or explicit --trbv --trav --trbj --traj --cdr3a --cdr3b.

usage: uv run python TCRAFT/scripts/design_clone.py --clone-id 9686 --clonotypes input_data/HAM-07-007-012/<file>.csv \
         --route all --outdir output/clone_9686
"""
import argparse
import csv
import json
import random
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from TCRAFT.sgrna_tools import select  # noqa: E402
from TCRAFT.Generate import create_CDR3_oligo  # noqa: E402

REF = ROOT / "TCRAFT" / "references" / "mouse"
VEC = REF / "vectors"
rc = lambda s: s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]  # noqa: E731
PAD5, PAD3 = "ACTGAC", "GTCAGT"  # same pads as the fragment route


def fa(path):
    return "".join(l.strip() for l in open(path) if not l.startswith(">")).upper()


def load_tcr(a):
    if a.clone_id is not None:
        cols = ["clone_id", "tra_v_call", "tra_j_call", "tra_junction_aa", "trb_v_call", "trb_j_call", "trb_junction_aa"]
        d = pd.read_csv(a.clonotypes, usecols=cols, low_memory=False)
        r = d[d.clone_id == a.clone_id]
        if r.empty:
            sys.exit(f"clone_id {a.clone_id} not found in {a.clonotypes}")
        r = r.iloc[0]
        g = lambda x: str(x).split("*")[0]  # noqa: E731
        return dict(trav=g(r.tra_v_call), traj=g(r.tra_j_call), cdr3a=r.tra_junction_aa, trbv=g(r.trb_v_call), trbj=g(r.trb_j_call), cdr3b=r.trb_junction_aa)
    need = ("trbv", "trav", "trbj", "traj", "cdr3a", "cdr3b")
    if not all(getattr(a, k) for k in need):
        sys.exit("give --clone-id/--clonotypes, or all of --trbv --trav --trbj --traj --cdr3a --cdr3b")
    return {k: getattr(a, k) for k in need}


def make_oligo(t, a, out):
    """Return (oligo, pool). Reuses --oligo-csv if given (matching the TCR), else generates a seeded oligo."""
    if a.oligo_csv:
        o = pd.read_csv(a.oligo_csv).iloc[0]
        assert (o.TRAV, o.TRBV, o.CDR3A, o.CDR3B) == (t["trav"], t["trbv"], t["cdr3a"], t["cdr3b"]), "--oligo-csv is for a different TCR"
        return o.Sequence, o.Pool
    random.seed(a.seed); np.random.seed(a.seed)
    return create_CDR3_oligo(t["trav"], t["trbv"], t["cdr3a"], t["cdr3b"], t["traj"], t["trbj"])


def pieces(t, oligo):
    """All TCR-specific pieces from the reference tables."""
    oh1 = pd.read_csv(REF / "TRBV_TRAC_OHset.csv").set_index("TRBV_name").loc[t["trbv"]]
    oh2 = pd.read_csv(REF / "TRBC_TRAV_OHset.csv").set_index("TRAV_name").loc[t["trav"]]
    f1 = pd.read_csv(REF / "TRBV_TRAC_OH_frags.csv").set_index("trbv").loc[t["trbv"]]
    f2 = pd.read_csv(REF / "TRBC_TRAV_OH_frags.csv").set_index("trav").loc[t["trav"]]
    oc = json.load(open(REF / "Oligo_Components.json"))
    p = dict(oh1=oh1, oh2=oh2, f1=f1, f2=f2, oc=oc, pool=oh2.set, cons=open(REF / "TRAC_nt_conserved.txt").read().strip().upper(),
             linker=open(REF / "RAKR_GSG_P2A.txt").read().strip().upper())
    O = oligo.upper()
    lf, lb, rb, lr = len(oc["fwd_primer"]), len(oc["bbs1"][0]), len(oc["bbs1"][1]), len(oc["rev_primer"])
    inner = O[lf + lb + 4:len(O) - lr - rb - 4]
    assert O[lf + lb:lf + lb + 4] == oh1.TRBV.upper() and O[len(O) - lr - rb - 4:len(O) - lr - rb] == oh1.TRAC.upper(), "oligo ends do not carry the expected overhangs"
    p["oligo_inner"] = inner
    # TRBV vector part (circular dropout vector): TRAC remainder + SapI | pad + Cam backbone (2 nt trimmed each end) + pad | SapI + TRBV
    cam = fa(VEC / "skeleton_CamR_ori.fa").replace("GATTTC", "GATATC")  # native Cam backbone (the EcoRV edit is not used here)
    right = f1.trac_right_frag.upper()[4:] + p["cons"] + "AGAAGAGC"
    left = "GCTCTTCA" + f1.trbv_left_frag.upper()[:-4]
    p["trbv_vector_part"] = right + PAD3 + cam[2:-2] + PAD5 + left
    p["trav_donor_part"] = f2.trbc_right_frag.upper()[4:] + p["linker"] + f2.trav_left_frag.upper()[:-4]
    assert f2.trbc_right_frag.upper()[:4] == oh2.TRBC.upper() and f2.trav_left_frag.upper()[-4:] == oh2.TRAV.upper()
    return p


# ------------------------------------------------------------------------------------------------ ClutchBio route
def route_clutchbio(t, a, oligo, pool, p, out):
    out.mkdir(parents=True, exist_ok=True)
    clone = str(a.clone_id) if a.clone_id is not None else a.name
    if not clone.isdigit():
        raise SystemExit("--route clutchbio names parts <p|f><prefix><clone id><0001...>: give --clone-id, or a digits-only --name")
    nm = lambda i, f="p": f"{f}{a.part_prefix}{clone}{i + 1:04d}"  # p = plasmid, f = linear fragment  # noqa: E731
    f_oligo, p_trbv, p_trav, p_dest = nm(0, "f"), nm(1), nm(2), nm(3)
    L1, L2, L3 = nm(4), nm(5), nm(6)
    enz = "BsmBI" if pool == "A" else "BsaI"
    oh1, oh2 = p["oh1"], p["oh2"]
    dest = fa(VEC / "source" / "pMSCV_SapI_GFP-PheS_destination_ClutchBio.fa")
    hdr = ["Name", "Part Description", "Type", "Sequence", "5' OH", "3' OH", "AntiR", "Linear? ", "Description", "Notes"]
    cn = a.name
    rows = [["LEVEL 0 BASIC PARTS"] + [""] * 9, hdr,
            [f_oligo, f"c{cn}_CDR3_oligo", "custom-BbsI", p["oligo_inner"], oh1.TRBV, oh1.TRAC, "none", "yes", f"CDR3αβ_part (pool {pool})", "Make as a custom BbsI part; overhangs are positions on ends of fragment. "],
            [p_trbv, f"c{cn}_{t['trbv']}", "custom-BbsI", p["trbv_vector_part"], oh1.TRAC, oh1.TRBV, a.step1_marker, "no", "TRBV-TRAC vector", "Input as a dropout vector part"],
            [p_trav, f"c{cn}_{t['trav']}", f"custom-{enz}", p["trav_donor_part"], oh2.TRBC, oh2.TRAV, a.step2_marker, "no", f"TRBC1(Cys)-RAKR-GSG-P2A-TRAV vector (pool {pool})", f"Make as a custom {enz} part; overhangs are positions on ends of fragment. "],
            [p_dest, "pMSCV_SapI_GFP-PheS_destination", "circular", dest, ".", ".", "AmpR", "no", "SapI destination vector", "Either input as a circular part type. GFP/PheS counter-selection designed by ClutchBio."],
            [""] * 10,
            ["LEVEL 1 ASSEMBLY PLASMIDS (BbsI)"] + [""] * 9, ["Name", "Part", "Part", "", "Description"] + [""] * 5,
            [L1, f_oligo, p_trbv, "", "TRBV-CDR3β-CDR3α-TRAC (Step-1 product; the oligo's middle site is opened in Level 2)"] + [""] * 5, [""] * 10,
            [f"LEVEL 2 ASSEMBLY PLASMIDS ({enz}, Pool {pool})"] + [""] * 9, ["Name", "Part", "Part", "", "Description"] + [""] * 5,
            [L2, L1, p_trav, "", "TRBV-CDR3β-TRBC1-RAKR-GSG-P2A-TRAV-CDR3α-TRAC"] + [""] * 5, [""] * 10,
            ["LEVEL 3 ASSEMBLY PLASMIDS (SapI)"] + [""] * 9, ["Name", "Part", "Part", "", "Description"] + [""] * 5,
            [L3, L2, p_dest, "", "TRBV-CDR3β-TRBC1-RAKR-GSG-P2A-TRAV-CDR3α-TRAC-pMSCV"] + [""] * 5]
    csv_path = out / f"clone_{cn}_clutchbio_inputs.csv"
    csv.writer(open(csv_path, "w", newline="", encoding="utf-8")).writerows(rows)

    # ---- in-silico assembly of the parts (as the platform should do it) -> expected products
    S1 = p["trbv_vector_part"]
    P1 = S1 + oh1.TRBV.upper() + p["oligo_inner"] + oh1.TRAC.upper()           # circular: ...TRBV | GAAT-oligo-ACCT | TRAC...
    mid = (p["oc"]["bsmb1"] if pool == "A" else p["oc"]["bsa1"]).upper()
    cut = (p["f2"].trbc_left_frag.upper() + mid + p["f2"].trav_right_frag.upper())
    assert P1.count(cut) == 1, "middle junction not unique in the Step-1 product"
    P2 = P1.replace(cut, p["f2"].trbc_left_frag.upper() + p["trav_donor_part"] + p["f2"].trav_right_frag.upper())
    rot = P2[P2.index("GCTCTTCA"):] + P2[:P2.index("GCTCTTCA")]
    cassette = rot[8:rot.index("AGAAGAGC")]
    m1, m2 = re.search("ATG.GAAGAGC", dest), re.search("GCTCTTC.TGA", dest)
    FIN = dest[:m1.start()] + cassette + dest[m2.end():]
    ofs = FIN.index("GCCGCCACCATG") + 9
    prot = str(Seq(FIN[ofs:ofs + 3 * ((len(FIN) - ofs) // 3)]).translate()); prot = prot[:prot.index("*") + 1]
    checks = {"CDR3b": t["cdr3b"][1:] in prot, "CDR3a": t["cdr3a"][1:] in prot, "RAKR-GSG-P2A junction": "KRKNSRAKRGSGATNFSLLKQAGDVEENPGP" in prot,
              "TRBC1 Cys (GVCTDP)": "GVCTDP" in prot, "TRAC Cys (DKCVLD)": "DKCVLD" in prot, "no LVL (NLSVMGLRILLLK)": "NLSVMGLRILLLK" in prot and "NLLVIVLRILLLK" not in prot,
              "no SapI left": all(FIN.count(x) == 0 for x in ("GCTCTTC", "GAAGAGC"))}
    with open(out / f"clone_{cn}_expected_products.fa", "w") as f:
        for lab, s in ((f"{L1} Level-1 product (circular, {len(P1)} bp)", P1), (f"{L2} Level-2 product (circular, {len(P2)} bp)", P2), (f"{L3} Level-3 FINAL pMSCV-TCR (circular, {len(FIN)} bp)", FIN)):
            f.write(f">{lab}\n{s}\n")
    print(f"[clutchbio] wrote {csv_path.name} (parts: oligo {len(p['oligo_inner'])} nt, TRBV vector {len(S1)} nt, TRAV donor {len(p['trav_donor_part'])} nt, destination {len(dest)} nt)")
    print(f"            expected final {len(FIN)} bp, ORF {len(prot) - 1} aa | " + " | ".join(f"{k}: {'ok' if v else 'FAIL'}" for k, v in checks.items()))
    assert all(checks.values()), checks
    return csv_path


# ------------------------------------------------------------------------------------------------ vector plan
def route_vector(t, a, oligo, pool, p, out, oligo_csv):
    out.mkdir(parents=True, exist_ok=True)
    ol = pd.read_csv(VEC / "plasmid_order_list.csv")
    s1 = ol[(ol.Step == 1) & (ol.Genes == t["trbv"])]
    s2 = ol[(ol.Step == 2) & ol.Genes.apply(lambda g: t["trav"] in [x.strip() for x in g.split(",")])]
    if s1.empty or s2.empty:
        sys.exit(f"no Step-1/Step-2 plasmid for {t['trbv']}/{t['trav']} in plasmid_order_list.csv")
    n1, n2 = s1.iloc[0]["Client Name"], s2.iloc[0]["Client Name"]
    run = lambda *args: subprocess.run([sys.executable, "-I", *map(str, args)], check=True, capture_output=True, text=True, cwd=ROOT)  # noqa: E731
    for n in (n1, n2):
        r = run(ROOT / "TCRAFT" / "scripts" / "gibson_part.py", n, "--outdir", out / f"gibson_{n}")
        print("[vector]   " + [l for l in r.stdout.splitlines() if "in-silico Gibson product" in l][0].strip())
    # oligo order sheet (the snapgene exporter reads Item 4 = the oligo)
    pd.DataFrame([dict(Item=4, Name=f"c{a.name}_CDR3_oligo", Sequence=oligo)]).to_csv(out / "oligo_item.csv", index=False)
    run(ROOT / "TCRAFT" / "scripts" / "export_snapgene_clone.py", "--trbv", t["trbv"], "--trav", t["trav"], "--step1", n1, "--step2", n2, "--dest-name", "pKL0123",
        "--order-sheet", out / "oligo_item.csv", "--outdir", out / "snapgene")
    f_pr, r_pr = p["oc"]["fwd_primer"].upper(), rc(p["oc"]["rev_primer"].upper())
    rows = []
    for n, s in ((n1, s1), (n2, s2)):
        r = s.iloc[0]
        rows.append({"Client Name": n, "Description": r.Description, "Construct map": r["Construct map"], "Type": "circular plasmid", "Sequence": r.Sequence, "Length (bp)": r["Length (bp)"], "Step": r.Step,
                     "How to make": "whole-plasmid synthesis, or Gibson (see gibson_" + n + "/)"})
    d = ol[ol.Step == 3].iloc[0]
    rows.append({"Client Name": d["Client Name"], "Description": d.Description, "Construct map": d["Construct map"], "Type": "circular plasmid", "Sequence": d.Sequence, "Length (bp)": d["Length (bp)"], "Step": 3, "How to make": "whole-plasmid synthesis"})
    rows.append({"Client Name": f"c{a.name}_CDR3_oligo", "Description": f"CDR3 oligo ({t['trbv']} {t['cdr3b']} / {t['trav']} {t['cdr3a']}), ssDNA; PCR with Oligo_f/Oligo_r before Step 1", "Construct map": "fwd-BbsI-TRBV..CDR3b..TRBC1-mid-TRAV..CDR3a..TRAC-BbsI-rev",
                 "Type": "oligo (ssDNA)", "Sequence": oligo, "Length (bp)": len(oligo), "Step": 0, "How to make": "oligo synthesis"})
    for nm_, s_, de in (("TCRAFT_Oligo_f", f_pr, "forward primer for oligo PCR"), ("TCRAFT_Oligo_r", r_pr, "reverse primer for oligo PCR")):
        rows.append({"Client Name": nm_, "Description": de, "Construct map": "", "Type": "primer", "Sequence": s_, "Length (bp)": len(s_), "Step": 0, "How to make": "oligo synthesis"})
    path = out / f"clone_{a.name}_vector_plan_order_list.csv"
    pd.DataFrame(rows).to_csv(path, index=False)
    print(f"[vector]   wrote {path.name}: Step-1 {n1} ({t['trbv']}), Step-2 {n2} ({t['trav']}), destination {d['Client Name']}, oligo + 2 primers; SnapGene maps in snapgene/")


def route_fragments(t, a, out, oligo_csv):
    r = subprocess.run([sys.executable, "-I", str(ROOT / "TCRAFT" / "scripts" / "export_clone_fragments.py"), "--name", a.name, "--trbv", t["trbv"], "--trav", t["trav"],
                        "--oligo-csv", str(oligo_csv), "--outdir", str(out)], check=True, capture_output=True, text=True, cwd=ROOT)
    print("[fragments] " + [l for l in r.stdout.splitlines() if l.startswith("wrote")][0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--route", choices=["clutchbio", "vector", "fragments", "all"], default="all")
    ap.add_argument("--clone-id", type=int); ap.add_argument("--clonotypes")
    for k in ("trbv", "trav", "trbj", "traj", "cdr3a", "cdr3b"):
        ap.add_argument(f"--{k}")
    ap.add_argument("--name", help="short clone label used in file/part names (default: clone id)")
    ap.add_argument("--oligo-csv", help="reuse an existing All_*_CDR3_oligos.csv row for this TCR")
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--sgrna", help="guides you will use (Design IDs / 20-nt sequences, comma-separated, or a text file; default references/mouse/sgrna/selected.txt): "
                                    "every sequence written for this clone is scanned and the run fails if a guide recognises it (see check_sgrna.py)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--part-prefix", default="TCR", help="ClutchBio part names are <p|f><prefix><clone id><0001..>, e.g. pTCR96860001 (p plasmid, f linear fragment)")
    ap.add_argument("--step1-marker", default="CamR"); ap.add_argument("--step2-marker", default="AmpR")
    a = ap.parse_args()
    t = load_tcr(a)
    a.name = a.name or (str(a.clone_id) if a.clone_id is not None else f"{t['trbv']}_{t['trav']}")
    a.seed = a.seed if a.seed is not None else (a.clone_id or 0)
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    oligo, pool = make_oligo(t, a, out)
    # oligo CSV in the pipeline's own format (also what export_clone_fragments.py reads)
    o_csv = out / "oligo" / "All_1_CDR3_oligos.csv"; o_csv.parent.mkdir(exist_ok=True)
    pd.DataFrame([dict(TRAV=t["trav"], TRBV=t["trbv"], CDR3A=t["cdr3a"], CDR3B=t["cdr3b"], TRAJ=t["traj"], TRBJ=t["trbj"], Length=len(oligo), Pool=pool, Sequence=oligo)]).to_csv(o_csv, index=False)
    p = pieces(t, oligo)
    pool = p["pool"]  # the TRAV (Step-2) pool decides BsmBI (A) vs BsaI (B); the oligo's own "Pool" is the Step-1 TRBV pool
    print(f"TCR {a.name}: {t['trbv']}/{t['trbj']} {t['cdr3b']} + {t['trav']}/{t['traj']} {t['cdr3a']} | oligo {len(oligo)} nt | Step-2 pool {pool} ({'BsmBI' if pool == 'A' else 'BsaI'})")
    routes = ["clutchbio", "vector", "fragments"] if a.route == "all" else [a.route]
    if "clutchbio" in routes:
        route_clutchbio(t, a, oligo, pool, p, out / "clutchbio")
    if "vector" in routes:
        route_vector(t, a, oligo, pool, p, out / "vector_plan", o_csv)
    if "fragments" in routes:
        route_fragments(t, a, out / "fragments", o_csv)
    if a.sgrna or select():
        r = subprocess.run([sys.executable, str(Path(__file__).parent / "check_sgrna.py")] + (["--sgrna", a.sgrna] if a.sgrna else []) + [ "--clone-dir", str(out), "--sets", "clone", "--out", str(out / "sgrna_check")],
                           capture_output=True, text=True)
        print("[sgrna]    " + "\n[sgrna]    ".join(l.strip() for l in r.stdout.splitlines() if l.strip().startswith(("selected", "ok", "ERROR", "WARN"))))
        if r.returncode:
            sys.exit("sgRNA check failed: a selected guide recognises the sequences above (details: " + str(out / "sgrna_check" / "sgrna_hits.csv") + ")")


if __name__ == "__main__":
    main()
