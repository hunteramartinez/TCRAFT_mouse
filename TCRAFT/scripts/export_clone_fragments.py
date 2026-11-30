#!/usr/bin/env python
"""
Fragment-only plan for ONE TCR: no cloning vectors except the pMSCV SapI/GFP destination.

  Step 0  PCR the single-stranded CDR3 oligo with Oligo_f / Oligo_r  -> dsDNA
  Step 1  BbsI : Step-1 fragment (cut into left piece + stuffer + right piece) + oligo inner piece -> linear product P1
  Step 2  BsmBI (pool A) / BsaI (pool B) : P1 (cut at the oligo's middle site) + Step-2 fragment inner piece -> linear P2
  Step 3  SapI : P2 cassette (ATG ... TGA) + destination backbone -> circular pMSCV-TCR plasmid

Writes: <outdir>/clone_<name>_fragments_to_order.csv  and  <outdir>/snapgene/*.gb  (inputs + expected products).
Every step is checked with real enzyme cutting (Biopython) for sticky-end compatibility.

usage: uv run python TCRAFT/scripts/export_clone_fragments.py --name 9686 --trbv TRBV19 --trav TRAV9-1 \
        --oligo-csv output/clone_9686/oligo/gen/All_1_CDR3_oligos.csv --outdir output/clone_9686
"""
import argparse
import json
import re
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Restriction import BbsI, BsaI, BsmBI, SapI
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils import MeltingTemp as mt

ROOT = Path(__file__).resolve().parents[2]
REF = ROOT / "TCRAFT" / "references" / "mouse"
COMP = str.maketrans("ACGTacgt", "TGCAtgca")
rc = lambda s: s.translate(COMP)[::-1]  # noqa: E731
PAD5, PAD3 = "ACTGAC", "GTCAGT"  # so the end SapI sites can be cut efficiently in Step 3
ENZ = {"SapI": "GCTCTTC", "BbsI": "GAAGAC", "BsmBI": "CGTCTC", "BsaI": "GGTCTC", "XhoI": "CTCGAG", "NotI": "GCGGCCGC", "EcoRV": "GATATC", "AarI": "CACCTGC"}


def n_sites(s, site):
    s = s.upper()
    return s.count(site) + (s.count(rc(site)) if rc(site) != site else 0)


def gg(vector, insert, site, loh, roh, space, ohl):
    """Golden Gate by string logic (same model as Validate.py): vector flanks + insert between the two overhangs."""
    v, i, sp = vector.upper(), insert.upper(), "." * space
    vl = re.search(f"{loh}{sp}{rc(site)}", v).span()[0]
    il = re.search(f"{site}{sp}{loh}", i).span()[1]
    vr = re.search(f"{site}{sp}{roh}", v).span()[1]
    ir = re.search(f"{roh}{sp}{rc(site)}", i).span()[0]
    return v[:vl + ohl] + i[il:ir + ohl] + v[vr:]


def compat(acceptor, insert, enzyme, k, acceptor_circular):
    """Real-enzyme sticky-end check. Returns (ok_left, ok_right, details)."""
    fa = [str(x).upper() for x in enzyme.catalyse(Seq(acceptor), linear=not acceptor_circular)]
    fi = [str(x).upper() for x in enzyme.catalyse(Seq(insert), linear=True)]
    ins = max(fi, key=len)
    pa = acceptor + acceptor if acceptor_circular else acceptor
    if acceptor_circular:  # backbone = longest fragment; its ends flank the removed piece
        bb = max(fa, key=len); j = pa.find(bb)
        left_piece_end_next, right_piece_start = pa[j + len(bb):j + len(bb) + k], bb[:k]
    else:  # linear acceptor: leftmost and rightmost pieces
        L, R = fa[0], fa[-1]
        left_piece_end_next, right_piece_start = acceptor[len(L):len(L) + k], R[:k]
    ii = insert.find(ins)
    ins_right_next = insert[ii + len(ins):ii + len(ins) + k]
    return (left_piece_end_next == ins[:k], ins_right_next == right_piece_start,
            dict(acceptor_pieces=[len(x) for x in fa], insert_pieces=[len(x) for x in fi], insert_left=ins[:k], insert_right_next=ins_right_next,
                 acceptor_left_junction=left_piece_end_next, acceptor_right_start=right_piece_start))


def feat(a, b, label, ftype="misc_feature", strand=None):
    return SeqFeature(FeatureLocation(a, b, strand=strand), type=ftype, qualifiers={"label": [label]})


def write_gb(path, name, desc, seq, feats, topology, mol="DNA"):
    r = SeqRecord(Seq(seq.upper()), id=name, name=name[:16], description=desc, annotations={"molecule_type": mol, "topology": topology})
    r.features = feats
    SeqIO.write(r, path, "genbank")


def site_feats(sq):
    out = []
    for n, site in ENZ.items():
        if n == "AarI":
            continue
        for st, pat in ((1, site), (-1, rc(site))):
            if st == -1 and rc(site) == site:
                continue
            out += [feat(m.start(), m.start() + len(site), f"{n} site", strand=st) for m in re.finditer("(?=%s)" % pat, sq.upper())]
    return out


def tm(s):
    return round(mt.Tm_NN(s, Na=50, Mg=1.5, dNTPs=0.2), 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True); ap.add_argument("--trbv", required=True); ap.add_argument("--trav", required=True)
    ap.add_argument("--oligo-csv", required=True); ap.add_argument("--outdir", required=True)
    ap.add_argument("--dest-name", default="pMGIA00001")
    a = ap.parse_args()
    out = Path(a.outdir); (out / "snapgene").mkdir(parents=True, exist_ok=True)

    o = pd.read_csv(a.oligo_csv).iloc[0]
    oligo_raw, O = o.Sequence, o.Sequence.upper()
    oh1 = pd.read_csv(REF / "TRBV_TRAC_OHset.csv").set_index("TRBV_name").loc[a.trbv]
    oh2 = pd.read_csv(REF / "TRBC_TRAV_OHset.csv").set_index("TRAV_name").loc[a.trav]
    f1 = pd.read_csv(REF / "TRBV_TRAC_OH_frags.csv").set_index("trbv").loc[a.trbv]
    f2 = pd.read_csv(REF / "TRBC_TRAV_OH_frags.csv").set_index("trav").loc[a.trav]
    ins_b = pd.read_csv(REF / "TRBV_vector_inserts.csv").set_index("TRBV").loc[a.trbv, "Sequence"].upper()
    ins_a = pd.read_csv(REF / "TRAV_vector_inserts.csv").set_index("TRAV").loc[a.trav, "Sequence"].upper()
    cons = open(REF / "TRAC_nt_conserved.txt").read().strip().upper()
    oc = json.load(open(REF / "Oligo_Components.json"))
    p2a = open(REF / "RAKR_GSG_P2A.txt").read().strip().upper()
    dest = "".join(l.strip() for l in open(REF / "vectors" / "pMSCV_destination_SapI.fa") if not l.startswith(">")).upper()
    pool = oh2.set
    enz, mid_name = (BsmBI, "BsmBI-BsaI-BsmBI") if pool == "A" else (BsaI, "BsaI-BsmBI-BsaI")

    # ------------------------------------------------------------------ the fragments to order
    core1 = "GCTCTTCA" + ins_b + cons + "AGAAGAGC"             # SapI(f)-ATG-TRBV...stuffer...TRAC-TGA-SapI(r)
    F1 = PAD5 + core1 + PAD3
    F2 = ins_a
    f_pr, r_pr = oc["fwd_primer"].upper(), rc(oc["rev_primer"].upper())
    assert O.startswith(f_pr) and O.endswith(rc(r_pr))
    for nm, s in (("Step-1 fragment", F1), ("Step-2 fragment", F2)):
        gc = 100 * sum(c in "GC" for c in s) / len(s)
        print(f"{nm}: {len(s)} bp, GC {gc:.1f}%")
    # pads must not create new sites
    assert all(n_sites(F1, v) == n_sites(core1, v) for v in ENZ.values()), "padding created a new site"

    # ------------------------------------------------------------------ in-silico assembly
    P1 = gg(F1, O, BbsI.site, oh1.TRBV, oh1.TRAC, 2, 4)
    P2 = gg(P1, F2, enz.site, oh2.TRBC, oh2.TRAV, 1, 4)
    FIN = gg(dest, P2, SapI.site, "ATG", "TGA", 1, 3)

    # real-enzyme sticky-end checks
    c1 = compat(F1, O, BbsI, 4, False); c2 = compat(P1, F2, enz, 4, False); c3 = compat(dest, P2, SapI, 3, True)
    print("\nSticky-end compatibility (real enzyme cuts):")
    for lab, c, e in (("Step 1 BbsI ", c1, "BbsI"), ("Step 2 " + enz.__name__.ljust(5), c2, enz.__name__), ("Step 3 SapI ", c3, "SapI")):
        print(f"  {lab}: left {c[0]} | right {c[1]} | acceptor pieces {c[2]['acceptor_pieces']} | insert pieces {c[2]['insert_pieces']} | "
              f"junctions {c[2]['acceptor_left_junction']}/{c[2]['acceptor_right_start']}")
        assert c[0] and c[1], f"{lab} ends are NOT compatible"
    print(f"  products: P1 {len(P1)} bp (linear) | P2 {len(P2)} bp (linear) | FINAL {len(FIN)} bp (circular)")
    assert n_sites(P1, ENZ["BbsI"]) == 0, "BbsI sites left in P1"
    kz = FIN.index("GCCGCCACCATG"); atg = kz + 9
    prot = str(Seq(FIN[atg:atg + 3 * ((len(FIN) - atg) // 3)]).translate()); prot = prot[:prot.index("*") + 1]
    ok_prot = (o.CDR3B[1:] in prot) and (o.CDR3A[1:] in prot) and ("KRKNSRAKRGSGATNFSLLKQAGDVEENPGP" in prot)
    print(f"  final ORF {len(prot) - 1} aa | contains CDR3b {o.CDR3B[1:]} / CDR3a {o.CDR3A[1:]} / P2A: {ok_prot} | SapI sites in final: {n_sites(FIN, ENZ['SapI'])}")
    assert ok_prot

    # ------------------------------------------------------------------ CSV: what to order
    bo = f"[{oh1.TRBV}]"
    rows = [
        dict(Name=f"c{a.name}_Oligo_f", Description=f"Forward primer. Anneals to the 12-nt 5' flank of the CDR3 oligo and makes the ssDNA oligo double-stranded (Q5, ~12 cycles). Universal for any oligo from this pipeline. Tm ~{tm(f_pr)} C (12 nt; anneal cold)",
             Step_usage="Step 0: PCR of the oligo", Enzyme="none (PCR)", OH_5prime="-", OH_3prime="-", Length=len(f_pr), Sequence_5to3=f_pr),
        dict(Name=f"c{a.name}_Oligo_r", Description=f"Reverse primer. Anneals to the 13-nt 3' flank of the CDR3 oligo (reverse complement of the oligo's last 13 nt). Universal. Tm ~{tm(r_pr)} C (13 nt; anneal cold)",
             Step_usage="Step 0: PCR of the oligo", Enzyme="none (PCR)", OH_5prime="-", OH_3prime="-", Length=len(r_pr), Sequence_5to3=r_pr),
        dict(Name=f"c{a.name}_CDR3_oligo", Description=(f"CDR3 oligo for clone_id {a.name}, single-stranded 5'->3': fwd primer site | BbsI | {a.trbv} 3' end to Cys104 [{oh1.TRBV}] | CDR3b+TRBJ ({o.CDR3B}) | "
                                                       f"TRBC1 5' end [{oh2.TRBC}] | middle site {mid_name} (pool {pool}) | {a.trav} 3' end to Cys104 [{oh2.TRAV}] | CDR3a+TRAJ ({o.CDR3A}) | TRAC 5' end [{oh1.TRAC}] | BbsI | rev primer site. PCR to dsDNA first"),
             Step_usage="Step 0: PCR -> dsDNA; Step 1: inserted between the Step-1 fragment halves", Enzyme="BbsI (Step 1); middle site is cut by " + enz.__name__ + " in Step 2",
             OH_5prime=oh1.TRBV, OH_3prime=oh1.TRAC, Length=len(oligo_raw), Sequence_5to3=oligo_raw),
        dict(Name=f"c{a.name}_Step1_fragment_{a.trbv}", Description=(f"Step-1 gene fragment (dsDNA, {PAD5}/{PAD3} 6-nt pads so the end SapI sites cut well): pad-SapI-[ATG]{a.trbv}[{oh1.TRBV}]-BbsI-BsmBI-BsaI-EcoRV-BsaI-BsmBI-BbsI-[{oh1.TRAC}]TRAC(Cys)-[TGA]SapI-pad. "
                                                                  f"BbsI removes the stuffer; the oligo takes its place. SapI sites are kept for Step 3"),
             Step_usage="Step 1: acceptor (cut into left piece + stuffer + right piece)", Enzyme="BbsI", OH_5prime=oh1.TRBV, OH_3prime=oh1.TRAC, Length=len(F1), Sequence_5to3=F1),
        dict(Name=f"c{a.name}_Step2_fragment_{a.trav}", Description=(f"Step-2 gene fragment (dsDNA): XhoI-{'BsaI-BsmBI' if pool == 'A' else 'BsmBI-BsaI'}-[{oh2.TRBC}]TRBC1(Cys)-RAKR-GSG-P2A-{a.trav}[{oh2.TRAV}]-{'BsmBI-BsaI' if pool == 'A' else 'BsaI-BsmBI'}-XhoI-NotI. "
                                                                  f"{enz.__name__} releases the inner TRBC1-P2A-TRAV piece, which goes between CDR3b and CDR3a"),
             Step_usage=f"Step 2: insert (pool {pool})", Enzyme=enz.__name__, OH_5prime=oh2.TRBC, OH_3prime=oh2.TRAV, Length=len(F2), Sequence_5to3=F2),
        dict(Name=f"{a.dest_name}_pMSCV_SapI_GFP_destination", Description="Destination plasmid (circular, AmpR, 6,330 bp): MSCV backbone | Kozak GCCGCCACC | [ATG]SapI | J23119-RBS-GFP dropout | SapI[TGA] | EMCV IRES-hCD8a marker. SapI removes the GFP dropout; the finished TCR cassette goes in. Origin SapI site removed",
             Step_usage="Step 3: acceptor for the finished cassette", Enzyme="SapI", OH_5prime="ATG", OH_3prime="TGA", Length=len(dest), Sequence_5to3=dest),
    ]
    csv = out / f"clone_{a.name}_fragments_to_order.csv"
    pd.DataFrame(rows).rename(columns={"Step_usage": "Step usage", "OH_5prime": "5' OH", "OH_3prime": "3' OH", "Sequence_5to3": "Sequence (5'->3', to order)"}).to_csv(csv, index=False)

    # ------------------------------------------------------------------ SnapGene GenBank files
    seg, i = {}, 0

    def take(n, p):
        nonlocal i
        assert O[i:i + len(p)] == p.upper(), n
        seg[n] = (i, i + len(p)); i += len(p)
    take("fwd", oc["fwd_primer"]); take("bbsL", oc["bbs1"][0]); take("vR", f1.trbv_right_frag)
    k = O.index(f2.trbc_left_frag.upper(), i); seg["cdr3b"] = (i, k); i = k
    mid = (oc["bsmb1"] if pool == "A" else oc["bsa1"]).upper()
    take("trbcL", f2.trbc_left_frag); take("mid", mid); take("avR", f2.trav_right_frag)
    k = O.index(f1.trac_left_frag.upper(), i); seg["cdr3a"] = (i, k); i = k
    take("tracL", f1.trac_left_frag); take("bbsR", oc["bbs1"][1]); take("rev", oc["rev_primer"])
    cb, ca = O[slice(*seg["cdr3b"])], O[slice(*seg["cdr3a"])]
    of = [feat(*seg["fwd"], "Oligo_f primer site", "primer_bind", 1), feat(*seg["bbsL"], "BbsI site + spacer"),
          feat(*seg["vR"], f"{a.trbv} 3' end (overhang {oh1.TRBV} to Cys104)"), feat(*seg["cdr3b"], "CDR3b + TRBJ (new DNA)"),
          feat(*seg["trbcL"], f"TRBC1 5' end (to overhang {oh2.TRBC})"), feat(*seg["mid"], f"Step-2 middle site ({mid_name})"),
          feat(*seg["avR"], f"{a.trav} 3' end (overhang {oh2.TRAV} to Cys104)"), feat(*seg["cdr3a"], "CDR3a + TRAJ + J/C residue (new DNA)"),
          feat(*seg["tracL"], f"TRAC 5' end (to overhang {oh1.TRAC})"), feat(*seg["bbsR"], "BbsI site + spacer"), feat(*seg["rev"], "Oligo_r primer site", "primer_bind", -1)]
    snap = out / "snapgene"
    write_gb(snap / f"00_ORDER_c{a.name}_CDR3_oligo_ssDNA.gb", "CDR3_oligo_ssDNA", "CDR3 oligo to ORDER (single-stranded)", O, of, "linear", "ss-DNA")
    write_gb(snap / f"01_c{a.name}_CDR3_oligo_dsDNA_after_PCR.gb", "CDR3_oligo_dsDNA", "CDR3 oligo after PCR with Oligo_f/Oligo_r (double-stranded)", O, of, "linear")
    # Step-1 fragment features
    p0 = len(PAD5); parts = [("pad", PAD5), ("SapI site + spacer", "GCTCTTCA"), (f"{a.trbv} (ATG to overhang {oh1.TRBV})", f1.trbv_left_frag.upper())]
    cass = F1[sum(len(x) for _, x in parts):len(F1) - len(PAD3) - 8 - len(cons) - len(f1.trac_right_frag)]
    parts += [("BbsI stuffer (BsmBI/BsaI/EcoRV = remnant destruction)", cass), (f"TRAC first 30 nt (overhang {oh1.TRAC})", f1.trac_right_frag.upper()),
              ("TRAC remainder + TGA", cons), ("spacer + SapI site (rev)", "AGAAGAGC"), ("pad", PAD3)]
    assert "".join(x for _, x in parts) == F1
    pos, fl = 0, []
    for lab, x in parts:
        fl.append(feat(pos, pos + len(x), lab)); pos += len(x)
    write_gb(snap / f"02_ORDER_c{a.name}_Step1_fragment_{a.trbv}.gb", "Step1_fragment", f"Step-1 fragment {a.trbv} (ORDER)", F1, fl + site_feats(F1), "linear")
    h = F2.index(f2.trbc_right_frag.upper())
    parts2 = [("flank (cloning sites)", F2[:h]), (f"TRBC1 Cys from overhang {oh2.TRBC}", f2.trbc_right_frag.upper()), ("RAKR-GSG-P2A", p2a), (f"{a.trav} leader to overhang {oh2.TRAV}", f2.trav_left_frag.upper())]
    parts2 += [("flank (cloning sites)", F2[sum(len(x) for _, x in parts2):])]
    assert "".join(x for _, x in parts2) == F2
    pos, fl = 0, []
    for lab, x in parts2:
        fl.append(feat(pos, pos + len(x), lab)); pos += len(x)
    write_gb(snap / f"03_ORDER_c{a.name}_Step2_fragment_{a.trav}.gb", "Step2_fragment", f"Step-2 fragment {a.trav} (ORDER)", F2, fl + site_feats(F2), "linear")
    shutil_src = REF / "vectors" / "gb" / "pKL0123.gb"
    dr = SeqIO.read(shutil_src, "genbank"); assert str(dr.seq).upper() == dest
    dr.id = dr.name = a.dest_name; dr.description = "pMSCV SapI/GFP-dropout destination (ORDER)"
    SeqIO.write(dr, snap / f"04_ORDER_{a.dest_name}_pMSCV_SapI_GFP_destination.gb", "genbank")

    def cassette(seq, at, tail_label):
        stop_end = at + 3 * len(str(Seq(seq[at:at + 3 * ((len(seq) - at) // 3)]).translate(to_stop=True))) + 3
        c0 = seq.index(cb); c1 = c0 + len(cb); a0 = seq.index(ca); a1 = a0 + len(ca)
        p0_ = seq.index(p2a); p1_ = p0_ + len(p2a)
        return [feat(at, stop_end, "TCR ORF: b chain - P2A - a chain", "CDR3" if False else "CDS", 1), feat(at, c0, f"{a.trbv} (leader to Cys104)"),
                feat(c0, c1, "CDR3b + TRBJ (new DNA)"), feat(c1, p0_, "TRBC1 (Cys, S57C)"), feat(p0_, p1_, "RAKR-GSG-P2A"), feat(p1_, a0, f"{a.trav} (leader to Cys104)"),
                feat(a0, a1, "CDR3a + TRAJ + J/C residue (new DNA)"), feat(a1, stop_end, tail_label)]
    # P1
    sf = P1.index("GCTCTTCAATG"); c0 = P1.index(cb); a0 = P1.index(ca); m0 = P1.index(mid); r0 = P1.index("AGAAGAGC", a0)
    f_ = [feat(sf, sf + 7, "SapI site", strand=1), feat(sf + 8, c0, f"{a.trbv} (ATG to Cys104; overhang {oh1.TRBV})"), feat(c0, c0 + len(cb), "CDR3b + TRBJ (new DNA)"),
          feat(c0 + len(cb), m0, f"TRBC1 5' end (to overhang {oh2.TRBC})"), feat(m0, m0 + len(mid), f"Step-2 middle site ({mid_name})"),
          feat(m0 + len(mid), a0, f"{a.trav} 3' end (overhang {oh2.TRAV} to Cys104)"), feat(a0, a0 + len(ca), "CDR3a + TRAJ + J/C residue (new DNA)"),
          feat(a0 + len(ca), r0, f"TRAC (from overhang {oh1.TRAC}) to stop"), feat(r0 + 1, r0 + 8, "SapI site (reverse)", strand=-1)]
    write_gb(snap / "05_expected_Step1_product_P1_linear.gb", "Step1_product_P1", "Expected Step-1 product (BbsI): Step-1 fragment halves + oligo inner piece; linear", P1, f_, "linear")
    sf = P2.index("GCTCTTCAATG"); r0 = P2.index("AGAAGAGC", sf)
    write_gb(snap / "06_expected_Step2_product_P2_linear.gb", "Step2_product_P2", f"Expected Step-2 product ({enz.__name__}, pool {pool}); linear, SapI-flanked cassette", P2,
             [feat(sf, sf + 7, "SapI site", strand=1)] + cassette(P2, sf + 8, "TRAC (Cys, T48C) to stop") + [feat(r0 + 1, r0 + 8, "SapI site (reverse)", strand=-1)], "linear")
    extra = [feat(kz, kz + 9, "Kozak")]
    for mot, lab in (("MSIQHFRVALIPFFAAFC", "AmpR"), ("MALPVTALLLPLALLLHAARP", "hCD8a marker (after IRES)")):
        for strand, s in ((1, FIN), (-1, rc(FIN))):
            for fr in range(3):
                pp = str(Seq(s[fr:len(s) - ((len(s) - fr) % 3)]).translate())
                for m in re.finditer(r"M[^*]*\*", pp):
                    if mot in m.group() and not (lab.startswith("hCD8a") and abs(fr + 3 * m.start() - atg) < 3):
                        x0 = fr + 3 * m.start(); x1 = x0 + 3 * len(m.group())
                        extra.append(feat(x0, x1, lab, "CDS", 1) if strand == 1 else feat(len(FIN) - x1, len(FIN) - x0, lab, "CDS", -1))
    write_gb(snap / "07_expected_FINAL_pMSCV_TCR.gb", "pMSCV_TCR_final", "Expected final pMSCV-TCR plasmid after Step 3 (SapI)", FIN, extra + cassette(FIN, atg, "TRAC (Cys, T48C) to stop"), "circular")
    print(f"\nwrote {csv.name} ({len(rows)} rows) and {len(list(snap.glob('*.gb')))} GenBank files in {snap}")


if __name__ == "__main__":
    main()
