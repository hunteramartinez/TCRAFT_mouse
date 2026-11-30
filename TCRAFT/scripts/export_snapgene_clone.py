#!/usr/bin/env python
"""
Export annotated GenBank files (SnapGene-ready) for ONE TCR so the three Golden Gate steps can be
done in silico by hand and compared with the expected products.

Inputs (all circular unless noted): Step-1 vector, CDR3 oligo (linear dsDNA), Step-2 donor, pMSCV destination.
Expected products: Step-1 product (BbsI), Step-2 product (BsmBI or BsaI by pool), final pMSCV-TCR plasmid (SapI).

usage: uv run python TCRAFT/scripts/export_snapgene_clone.py --trbv TRBV19 --trav TRAV9-1 \
         --step1 pKL0031 --step2 pKL0079 --dest-name pKL0123 --order-sheet output/clone_9686/clone_9686_order_sheet.csv \
         --outdir output/clone_9686/snapgene
"""
import argparse
import json
import re
import shutil
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Restriction import BbsI, BsaI, BsmBI, SapI
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from TCRAFT.overhang_tools import rc  # noqa: E402
from TCRAFT.Validate import destination_vector, golden_gate_assembly  # noqa: E402

REF = ROOT / "TCRAFT" / "references" / "mouse"
VEC = REF / "vectors"


def feat(a, b, label, ftype="misc_feature", strand=None):
    return SeqFeature(FeatureLocation(a, b, strand=strand), type=ftype, qualifiers={"label": [label]})


def find_orf(seq, motif):
    """(start, end, strand) of the ORF whose protein contains `motif` (either strand)."""
    for strand, s in ((1, seq), (-1, rc(seq))):
        for f in range(3):
            p = str(Seq(s[f:len(s) - ((len(s) - f) % 3)]).translate())
            for m in re.finditer(r"M[^*]*\*", p):
                if motif in m.group():
                    a = f + 3 * m.start()
                    b = a + 3 * len(m.group())
                    return (a, b, 1) if strand == 1 else (len(seq) - b, len(seq) - a, -1)
    return None


def write(path, name, desc, seq, feats, circular):
    r = SeqRecord(Seq(seq), id=name, name=name[:16], description=desc,
                  annotations={"molecule_type": "DNA", "topology": "circular" if circular else "linear"})
    r.features = feats
    SeqIO.write(r, path, "genbank")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--trbv", required=True); ap.add_argument("--trav", required=True)
    ap.add_argument("--step1", required=True); ap.add_argument("--step2", required=True)
    ap.add_argument("--dest-name", default="pKL0123")
    ap.add_argument("--order-sheet", required=True)
    ap.add_argument("--oligo-item", type=int, default=4)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)

    s1 = pd.read_csv(VEC / "Step1_TRBV_plasmids.csv").drop_duplicates("plasmid").set_index("plasmid")
    s2 = pd.read_csv(VEC / "Step2_TRAV_plasmids.csv").drop_duplicates("plasmid").set_index("plasmid")
    vec, donor = s1.loc[a.step1, "Sequence"].upper(), s2.loc[a.step2, "Sequence"].upper()
    oligo = pd.read_csv(a.order_sheet).set_index("Item").loc[a.oligo_item, "Sequence"].upper()
    oh1 = pd.read_csv(REF / "TRBV_TRAC_OHset.csv").set_index("TRBV_name").loc[a.trbv]
    oh2 = pd.read_csv(REF / "TRBC_TRAV_OHset.csv").set_index("TRAV_name").loc[a.trav]
    f1 = pd.read_csv(REF / "TRBV_TRAC_OH_frags.csv").set_index("trbv").loc[a.trbv]
    f2 = pd.read_csv(REF / "TRBC_TRAV_OH_frags.csv").set_index("trav").loc[a.trav]
    oc = json.load(open(REF / "Oligo_Components.json"))
    p2a = open(REF / "RAKR_GSG_P2A.txt").read().strip().upper()
    pool = oh2.set
    mid_name, enz = ("BsmBI-BsaI-BsmBI", BsmBI) if pool == "A" else ("BsaI-BsmBI-BsaI", BsaI)
    mid = (oc["bsmb1"] if pool == "A" else oc["bsa1"]).upper()

    # ---------------- expected products (same code path as Validate.py)
    step1 = golden_gate_assembly(vec, oligo, BbsI.site, oh1.TRBV, oh1.TRAC, 2)
    step2 = golden_gate_assembly(step1, donor, enz.site, oh2.TRBC, oh2.TRAV, 1)
    final = golden_gate_assembly(destination_vector, step2, SapI.site, "ATG", "TGA", 1, oh_len=3)

    # ---------------- segment the oligo
    O = oligo
    seg, i = {}, 0

    def take(n, p):
        nonlocal i
        assert O[i:i + len(p)] == p.upper(), (n, O[i:i + len(p)], p)
        seg[n] = (i, i + len(p)); i += len(p)
    take("fwd", oc["fwd_primer"]); take("bbsL", oc["bbs1"][0]); take("vR", f1.trbv_right_frag)
    k = O.index(f2.trbc_left_frag.upper(), i); seg["cdr3b"] = (i, k); i = k
    take("trbcL", f2.trbc_left_frag); take("mid", mid); take("avR", f2.trav_right_frag)
    k = O.index(f1.trac_left_frag.upper(), i); seg["cdr3a"] = (i, k); i = k
    take("tracL", f1.trac_left_frag); take("bbsR", oc["bbs1"][1]); take("rev", oc["rev_primer"])
    cb, ca = O[slice(*seg["cdr3b"])], O[slice(*seg["cdr3a"])]
    ocl = [("fwd", "forward primer site (Oligo_f)", "primer_bind"), ("bbsL", "BbsI site + spacer", "misc_feature"),
           ("vR", f"{a.trbv} 3' end (overhang {oh1.TRBV} to Cys104)", "misc_feature"),
           ("cdr3b", f"CDR3b + {{}} (new DNA)", "misc_feature"), ("trbcL", f"TRBC1 5' end (to overhang {oh2.TRBC})", "misc_feature"),
           ("mid", f"Step-2 middle site (pool {pool}: {mid_name})", "misc_feature"),
           ("avR", f"{a.trav} 3' end (overhang {oh2.TRAV} to Cys104)", "misc_feature"), ("cdr3a", "CDR3a + J (new DNA)", "misc_feature"),
           ("tracL", f"TRAC 5' end (to overhang {oh1.TRAC})", "misc_feature"), ("bbsR", "BbsI site + spacer", "misc_feature"),
           ("rev", "reverse primer site (Oligo_r)", "primer_bind")]
    feats = []
    for n, lab, t in ocl:
        lab = lab.replace("{}", "J") if "{}" in lab else lab
        feats.append(feat(seg[n][0], seg[n][1], lab, t, 1 if t == "primer_bind" and n == "fwd" else (-1 if t == "primer_bind" else None)))
    write(out / "02_CDR3_oligo_dsDNA.gb", "CDR3_oligo_dsDNA", "CDR3 oligo as double-stranded PCR product (Oligo_f/Oligo_r); linear", O, feats, False)

    # ---------------- backbone / marker features shared by Step-1 and Step-2 products (Kan backbone)
    skelK = "".join(l.strip() for l in open(VEC / "skeleton_KanR_ori.fa") if not l.startswith(">")).upper()
    bb = len(skelK)
    ki = skelK.index("ATGAGCCATATTCAACGGGAAACG"); kl = 3 * len(str(Seq(skelK[ki:ki + 1000]).translate(to_stop=True))) + 3
    base_f = [feat(0, bb, "Kan+ori backbone (pKL0015 block)"), feat(ki, ki + kl, "KanR", "CDS", 1)]

    def cassette(seq, atg, label_prefix=""):
        """Features of the TCR cassette in seq given the index of its ATG."""
        stop_end = atg + 3 * len(str(Seq(seq[atg:atg + 3 * ((len(seq) - atg) // 3)]).translate(to_stop=True))) + 3
        c0 = seq.index(cb); c1 = c0 + len(cb); a0 = seq.index(ca); a1 = a0 + len(ca)
        p0 = seq.index(p2a); p1 = p0 + len(p2a)
        return [feat(atg, stop_end, "TCR ORF: b chain - P2A - a chain", "CDS", 1),
                feat(atg, c0, f"{a.trbv} (leader to Cys104)"), feat(c0, c1, "CDR3b + TRBJ (new DNA)"),
                feat(c1, p0, "TRBC1 (Cys, S57C)"), feat(p0, p1, "RAKR-GSG-P2A"), feat(p1, a0, f"{a.trav} (leader to Cys104)"),
                feat(a0, a1, "CDR3a + TRAJ + J/C residue (new DNA)"), feat(a1, stop_end, "TRAC (Cys, T48C) to stop")], stop_end

    # Step-1 product
    sf = step1.index("GCTCTTCAATG")
    f_ = base_f + [feat(sf, sf + 7, "SapI site", strand=1)]
    c0 = step1.index(cb); a0 = step1.index(ca); m0 = step1.index(mid)
    f_ += [feat(sf + 8, c0, f"{a.trbv} (ATG to Cys104; internal overhang {oh1.TRBV})"), feat(c0, c0 + len(cb), "CDR3b + TRBJ (new DNA)"),
           feat(c0 + len(cb), m0, f"TRBC1 5' end (to overhang {oh2.TRBC})"), feat(m0, m0 + len(mid), f"Step-2 middle site ({mid_name})"),
           feat(m0 + len(mid), a0, f"{a.trav} 3' end (overhang {oh2.TRAV} to Cys104)"), feat(a0, a0 + len(ca), "CDR3a + TRAJ + J/C residue (new DNA)")]
    r0 = step1.index("AGAAGAGC", a0)
    f_ += [feat(a0 + len(ca), r0, f"TRAC (from overhang {oh1.TRAC}) to stop"), feat(r0 + 1, r0 + 8, "SapI site (reverse)", strand=-1)]
    write(out / "05_expected_Step1_product.gb", f"Step1_product_{a.step1}", f"Expected Step-1 product (BbsI): {a.step1} + CDR3 oligo", step1, f_, True)

    # Step-2 product
    sf = step2.index("GCTCTTCAATG")
    cf, _ = cassette(step2, sf + 8)
    r0 = step2.index("AGAAGAGC", sf)
    write(out / "06_expected_Step2_product.gb", f"Step2_product_{a.step2}", f"Expected Step-2 product ({enz.__name__}, pool {pool}): Step-1 product + {a.step2} insert",
          step2, base_f + [feat(sf, sf + 7, "SapI site", strand=1)] + cf + [feat(r0 + 1, r0 + 8, "SapI site (reverse)", strand=-1)], True)

    # Final plasmid (pMSCV)
    kz = final.index("GCCGCCACCATG")
    cf, _ = cassette(final, kz + 9)
    extra = [feat(kz, kz + 9, "Kozak")]
    amp = find_orf(final, "MSIQHFRVALIPFFAAFC")
    if amp:
        extra.append(feat(amp[0], amp[1], "AmpR", "CDS", amp[2]))
    cd8 = find_orf(final, "MALPVTALLLPLALLLHAARP")
    # the first hit may be the TCR ORF's neighbour; take the hit after the cassette
    if cd8:
        extra.append(feat(cd8[0], cd8[1], "hCD8a marker (after IRES)", "CDS", cd8[2]))
    write(out / "07_expected_FINAL_pMSCV_TCR.gb", "pMSCV_TCR_final", "Expected final pMSCV-TCR plasmid after Step 3 (SapI)", final, extra + cf, True)

    # ---------------- ORDER files: exactly the DNA that is purchased / uploaded
    ENZ = {"SapI": "GCTCTTC", "BbsI": "GAAGAC", "BsmBI": "CGTCTC", "BsaI": "GGTCTC", "XhoI": "CTCGAG", "NotI": "GCGGCCGC", "EcoRV": "GATATC"}

    def site_feats(sq):
        fs = []
        for n, site in ENZ.items():
            for st, pat in ((1, site), (-1, rc(site))):
                if st == -1 and rc(site) == site:
                    continue
                fs += [feat(m.start(), m.start() + len(site), f"{n} site", strand=st) for m in re.finditer("(?=%s)" % pat, sq)]
        return fs

    # (a) the oligo to order, single-stranded
    def to_ss(sq, fl):
        r = SeqRecord(Seq(sq), id="CDR3_oligo_ssDNA", name="CDR3_oligo_ssDNA", description="CDR3 oligo to ORDER (single-stranded, 5'->3'); amplify with Oligo_f / Oligo_r before Step 1",
                      annotations={"molecule_type": "ss-DNA", "topology": "linear"})
        r.features = fl
        return r
    SeqIO.write(to_ss(O, feats), out / "00_ORDER_oligo_ssDNA.gb", "genbank")

    # (b) Step-1 DNA (vector insert) and (c) Step-2 DNA (donor insert)
    skelC = "".join(l.strip() for l in open(VEC / "skeleton_CamR_ori.fa") if not l.startswith(">")).upper()
    ins1, ins2 = vec[len(skelK):], donor[len(skelC):]
    cons = open(REF / "TRAC_nt_conserved.txt").read().strip().upper()
    parts1 = [("SapI site + spacer", "GCTCTTCA"), (f"{a.trbv} (ATG to internal overhang {oh1.TRBV})", f1.trbv_left_frag.upper())]
    cass = ins1[sum(len(x) for _, x in parts1):len(ins1) - len(f1.trac_right_frag) - len(cons) - 8]
    parts1 += [("BbsI stuffer (removed in Step 1; BsmBI/BsaI/EcoRV = remnant destruction)", cass),
               (f"TRAC first 30 nt (from overhang {oh1.TRAC})", f1.trac_right_frag.upper()), ("TRAC remainder + TGA stop", cons), ("spacer + SapI site (reverse)", "AGAAGAGC")]
    assert "".join(x for _, x in parts1) == ins1
    pos, f1l = 0, []
    for lab, x in parts1:
        f1l.append(feat(pos, pos + len(x), lab)); pos += len(x)
    rec = SeqRecord(Seq(ins1), id="Step1_DNA", name="Step1_DNA", description=f"Step-1 DNA to UPLOAD ({a.step1}, {a.trbv}-TRAC vector insert); linear",
                    annotations={"molecule_type": "DNA", "topology": "linear"})
    rec.features = f1l + site_feats(ins1)
    SeqIO.write(rec, out / f"00_ORDER_{a.step1}_Step1_DNA.gb", "genbank")

    h = ins2.index(f2.trbc_right_frag.upper()); t0 = h + len(f2.trbc_right_frag)
    parts2 = [("flank (cloning sites)", ins2[:h]), (f"TRBC1 Cys (S57C) from overhang {oh2.TRBC} to end", f2.trbc_right_frag.upper()), ("RAKR-GSG-P2A", p2a),
              (f"{a.trav} leader to internal overhang {oh2.TRAV}", f2.trav_left_frag.upper())]
    parts2 += [("flank (cloning sites)", ins2[sum(len(x) for _, x in parts2):])]
    assert "".join(x for _, x in parts2) == ins2
    pos, f2l = 0, []
    for lab, x in parts2:
        f2l.append(feat(pos, pos + len(x), lab)); pos += len(x)
    rec = SeqRecord(Seq(ins2), id="Step2_DNA", name="Step2_DNA", description=f"Step-2 DNA to UPLOAD ({a.step2}, TRBC1-P2A-{a.trav} donor insert); linear",
                    annotations={"molecule_type": "DNA", "topology": "linear"})
    rec.features = f2l + site_feats(ins2)
    SeqIO.write(rec, out / f"00_ORDER_{a.step2}_Step2_DNA.gb", "genbank")

    # (d) the two primers that make the oligo double-stranded
    f_pr, r_pr = oc["fwd_primer"].upper(), rc(oc["rev_primer"].upper())
    (out / "00_ORDER_oligo_PCR_primers.fa").write_text(f">TCRAFT_Oligo_f (5'->3') {len(f_pr)} nt\n{f_pr}\n>TCRAFT_Oligo_r (5'->3') {len(r_pr)} nt\n{r_pr}\n")
    assert O.startswith(f_pr) and O.endswith(rc(r_pr))
    print(f"ORDER files: oligo {len(O)} nt | Step-1 DNA {len(ins1)} bp | Step-2 DNA {len(ins2)} bp | primers {f_pr} / {r_pr}")

    # inputs from the existing annotated maps
    shutil.copy(VEC / "gb" / f"{a.step1}.gb", out / f"01_{a.step1}_Step1_vector.gb")
    shutil.copy(VEC / "gb" / f"{a.step2}.gb", out / f"03_{a.step2}_Step2_donor.gb")
    shutil.copy(VEC / "gb" / f"{a.dest_name}.gb", out / f"04_{a.dest_name}_destination_pMSCV.gb")

    print(f"inputs : Step-1 vector {len(vec)} bp | oligo {len(oligo)} bp | Step-2 donor {len(donor)} bp | destination {len(destination_vector)} bp")
    print(f"products: Step 1 {len(step1)} bp ({BbsI.__name__}) | Step 2 {len(step2)} bp ({enz.__name__}, pool {pool}) | FINAL {len(final)} bp (SapI)")
    for n in sorted(out.glob("*.gb")):
        r = SeqIO.read(n, "genbank"); print(f"  {n.name:44s} {len(r.seq):5d} bp  {len(r.features):2d} features  {r.annotations['topology']}")


if __name__ == "__main__":
    main()
