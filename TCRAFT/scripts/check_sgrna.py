#!/usr/bin/env python
"""
Does any sgRNA in references/mouse/sgrna/sgrna_trac_trbc.csv recognize our constructs?

A site is reported if a 20-nt protospacer on either strand matches a guide with <= --max-mm mismatches AND is followed by an
NGG PAM (or an NAG PAM with <= --max-mm-nag mismatches). Mismatch positions are numbered 1-20 from the PAM-distal end, so 20 is
the base next to the PAM (the "seed" is roughly 9-20).

Target sets:
  control   native IMGT TRAC / TRBC1 / TRBC2 cDNA (the guides should hit these: validates the search)
  constants our Cys constants (mouse_constants_cys_nt.fa)
  variants  every per-V-gene recoded TRAC (22) / TRBC1 (85) as built in the tables, with the J/C junction included
  vgenes    the 107 TRBV/TRAV blocks
  oligos    all generated CDR3 oligos (--oligos)
  plasmids  Step-1/Step-2 plasmids, skeletons, both destination vectors, expected final plasmids
Choose the guides to enforce with --sgrna (Design IDs or 20-nt sequences, comma-separated, or a text file with one per line;
default: references/mouse/sgrna/selected.txt; every catalog guide is always reported, only the selected ones are enforced). With --sgrna, a hit of a selected guide in any construct
set is an ERROR (exit 1), and a selected guide that finds no endogenous target (genomic/cDNA control) is a WARNING.

usage: uv run python TCRAFT/scripts/check_sgrna.py [--sgrna CD.Cas9.FFVW8301.AB,Mm.Cas9.TRAC.sgRNA1]
                                                    [--oligos output/mouse_HAM-07-007-012/full_gen/All_164646_CDR3_oligos.csv]
                                                    [--clone-dir output/clone_9686]
"""
import argparse
import csv
import glob
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from TCRAFT.sgrna_tools import rc, scan, select  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
REF = ROOT / "TCRAFT" / "references" / "mouse"
def fa(path):
    return {r.id: str(r.seq).upper() for r in SeqIO.parse(path, "fasta")}


def sets(args):
    S = {}
    nt = lambda p, f: {k: v for k, v in fa(REF / "imgt_genes_nt" / p).items() if f(k)}  # noqa: E731
    S["control"] = {**{k.split("|")[1]: v.replace("N", "") for k, v in nt("IMGT_TRAC_nt.fa", lambda k: True).items()},
                    **{k.split("|")[1] if "|" in k else k: v for k, v in nt("IMGT_TRBC_nt.fa", lambda k: True).items()}}
    for fn, keep in (("mm_trac_HDR_sequences.fa", "genomic"), ("mm_trbc_HDR_sequences.fa", "genomic")):
        S["control"].update({k: v for k, v in fa(REF / fn).items() if keep in k})  # genomic TRAC / TRBC1 / TRBC2 (introns included)
    cys = {k.split()[0]: v for k, v in fa(REF / "mouse_constants_cys_nt.fa").items()}
    S["constants"] = cys
    cons = open(REF / "TRAC_nt_conserved.txt").read().strip().upper()
    f1 = pd.read_csv(REF / "TRBV_TRAC_OH_frags.csv"); f2 = pd.read_csv(REF / "TRBC_TRAV_OH_frags.csv")
    S["variants"] = {**{f"TRAC_for_{r.trbv}": (r.trac_left_frag + r.trac_right_frag[4:]).upper() + cons for r in f1.itertuples()},
                     **{f"TRBC1_for_{r.trav}": (r.trbc_left_frag + r.trbc_right_frag[4:]).upper() for r in f2.itertuples()}}
    S["vgenes"] = {**{r.trbv: (r.trbv_left_frag + r.trbv_right_frag[4:]).upper() for r in f1.itertuples()},
                   **{r.trav: (r.trav_left_frag + r.trav_right_frag[4:]).upper() for r in f2.itertuples()}}
    pl = {}
    for f in ("Step1_TRBV_plasmids.csv", "Step2_TRAV_plasmids.csv"):
        for r in pd.read_csv(REF / "vectors" / f).drop_duplicates("plasmid").itertuples():
            pl[r.plasmid] = r.Sequence.upper()
    # supplied source plasmids are scanned except pMSCV_TCR_base (a reference plasmid that carries someone else's TCR constants; it is not built or used)
    for p in glob.glob(str(REF / "vectors" / "skeleton_*.fa")) + glob.glob(str(REF / "vectors" / "pMSCV_destination_SapI.fa")) + [x for x in glob.glob(str(REF / "vectors" / "source" / "*.fa")) if "TCR_base" not in x]:
        for k, v in fa(p).items():
            pl[Path(p).stem + "|" + k[:30]] = v
    for p in glob.glob(str(ROOT / "output" / "clone_*" / "clutchbio" / "*expected_products.fa")):
        for k, v in fa(p).items():
            pl[Path(p).parent.parent.name + "|" + k.split()[0]] = v
    S["plasmids"] = pl
    if args.oligos and Path(args.oligos).exists():
        o = pd.read_csv(args.oligos, usecols=["Sequence"]).Sequence
        S["oligos"] = {f"oligo_{i}": s.upper() for i, s in enumerate(o)}
    return S


def clone_dir_seqs(d):
    """Every DNA string (>= 30 nt, ACGT only) in the FASTA/CSV files of one design_clone.py output folder."""
    seqs = {}
    for f in Path(d).rglob("*"):
        if f.suffix in (".fa", ".fasta"):
            for k, v in fa(f).items():
                seqs[f"{f.name}|{k.split()[0]}"] = v
        elif f.suffix == ".csv":
            df = pd.read_csv(f, dtype=str).fillna("")
            for c in df.columns:
                for i, v in enumerate(df[c]):
                    v = v.strip().upper()
                    if len(v) >= 30 and set(v) <= set("ACGT"):
                        seqs[f"{f.name}|{c}|row{i + 1}"] = v
    return seqs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sgrna", help="guides you will use: Design IDs / 20-nt sequences (comma-separated), a text file, or 'all'; default references/mouse/sgrna/selected.txt. Hits of these fail the run")
    ap.add_argument("--sets", help="comma-separated subset of: control,constants,variants,vgenes,plasmids,oligos,clone (default: all available)")
    ap.add_argument("--strict", action="store_true", help="treat every site (up to 4 mismatches NGG / 3 NAG) as an error, not just those with <= 2 mismatches")
    ap.add_argument("--clone-dir", help="also scan every sequence in a design_clone.py output folder")
    ap.add_argument("--guides", default=str(REF / "sgrna" / "sgrna_trac_trbc.csv"))
    ap.add_argument("--oligos")
    ap.add_argument("--max-mm", type=int, default=4); ap.add_argument("--max-mm-nag", type=int, default=3)
    ap.add_argument("--out", default=str(ROOT / "output" / "sgrna_check"))
    a = ap.parse_args()
    rows = list(csv.DictReader(open(a.guides, encoding="utf-8-sig")))
    guides = {}
    for r in rows:
        g = r["Sequence"].strip().upper()
        guides.setdefault(g, []).append(r["Design ID"])
    gname = {g: "|".join(ids) for g, ids in guides.items()}
    G = {gname[g]: g for g in guides}
    print(f"{len(rows)} guide rows, {len(G)} distinct protospacers")
    S = sets(a)
    if a.clone_dir:
        S["clone"] = clone_dir_seqs(a.clone_dir)
    if a.sets:
        S = {k: v for k, v in S.items() if k in a.sets.split(",") or k == "control"}
    allhits = []
    summary = []
    for sname, seqs in S.items():
        h = scan(seqs, G, a.max_mm, a.max_mm_nag)
        for x in h:
            allhits.append(dict(set=sname, guide=x[0], target=x[1], strand=x[2], pos=x[3] + 1, mismatches=x[4], mismatch_positions=",".join(map(str, x[5])), PAM=x[6]))
        summary.append((sname, len(seqs), sum(len(v) for v in seqs.values()), len(h)))
        print(f"  {sname:10s} {len(seqs):7d} sequences {sum(len(v) for v in seqs.values()):10d} nt -> {len(h)} site(s) with <= {a.max_mm} mm + NGG (or <= {a.max_mm_nag} + NAG)")
    df = pd.DataFrame(allhits)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / "sgrna_hits.csv", index=False)
    print(f"wrote {out / 'sgrna_hits.csv'} ({len(df)} rows)")
    status = 0
    sel = select(a.sgrna, rows)
    if sel:
        print(f"\nselected guides: {', '.join(n for n, _ in sel)}")
        for name, seq in sel:
            key = next((k for k in G if G[k] == seq), name)
            h = df[(df.guide == key)] if len(df) else df
            bad = h[~h.set.isin(["control"])]
            ctrl = h[h.set == "control"]
            # ERROR: could plausibly cut (NGG with <= 2 mismatches, or a perfect NAG); WARN: 3-4 mismatches, low-probability off-target
            err = bad[(bad.mismatches <= (4 if a.strict else 2)) & (bad.PAM.str[1:] == "GG") | (bad.mismatches == 0) | a.strict] if len(bad) else bad
            warn = bad.drop(err.index) if len(bad) else bad
            fmt = lambda d: "; ".join(f"{r.set}:{r.target} ({r.mismatches} mm at {r.mismatch_positions}, PAM {r.PAM})" for r in d.head(4).itertuples()) + (f" (+{len(d) - 4} more)" if len(d) > 4 else "")  # noqa: E731
            if len(err):
                status = 1
                print(f"  ERROR  {name}: likely to cut our constructs -> {fmt(err)}")
            if len(warn):
                print(f"  WARN   {name}: {len(warn)} weak site(s), 3-4 mismatches or NAG PAM (low probability) -> {fmt(warn)}")
            if not len(err) and not len(warn):
                print(f"  ok     {name}: no site in " + ", ".join(k for k in S if k != "control"))
            if not len(ctrl):
                print(f"  WARN   {name}: finds no endogenous target in the genomic/cDNA control (check species / locus / sequence)")
    return status, df, S, G


if __name__ == "__main__":
    sys.exit(main()[0])
