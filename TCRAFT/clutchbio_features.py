"""
Feature tables (Name, Sequence, Type, Notes; Type is always "misc") for uploading to ClutchBio so that the DNA features of
assembled TCR plasmids are annotated automatically.

  library_features()  fixed sequences present in every build: the V-gene blocks (TRBV: 22, TRAV: 85 unique blocks for 89
                      names), the invariant parts of the Cys constants and the RAKR / GSG-P2A linker.
  clone_features()    the exact DNA of ONE designed TCR: both V genes, CDR3 and J segments, the full constants and the
                      linker. J and CDR3 nucleotides are generated per TCR (random codons) so they cannot be a fixed
                      library; the constants' first 30 nt are re-coded per V gene, so only their tails are fixed.

Sequences are taken from the same reference tables the pipeline uses (never typed by hand) and checked by translation.
"""
import json
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

REF = Path(__file__).resolve().parent / "references" / "mouse"
WINDOW = 30  # nt of each constant (counted from the first codon after the J/C split residue for TRAC) re-coded per V gene
HEADER = ["Name", "Sequence", "Type", "Notes"]


def _row(name, seq, notes):
    return {"Name": name, "Sequence": seq.upper(), "Type": "misc", "Notes": notes}


def _natkey(s):
    import re
    return [int(t) if t.isdigit() else t for t in re.findall(r"\d+|\D+", s)]


def v_blocks():
    """chain -> {gene: nt}; ATG (leader) to the Cys104 codon, from the *_OH_frags tables (left piece + right piece minus the shared overhang)."""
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


def _consts():
    cys = {r.id.split()[0]: str(r.seq).upper() for r in SeqIO.parse(REF / "mouse_constants_cys_nt.fa", "fasta")}
    trac_full = cys["TRAC_Cys_T48C_no-stop"]   # starts at the J/C split codon (D); the pipeline's TRAC part starts at IQN (index 3)
    trbc_full = cys["TRBC1_Cys_S57C_no-stop"]  # starts at E (GAG)
    return trac_full, trbc_full


def library_features():
    rows = []
    vb = v_blocks()
    ohs = {"TRB": pd.read_csv(REF / "TRBV_TRAC_OHset.csv").set_index("TRBV_name"), "TRA": pd.read_csv(REF / "TRBC_TRAV_OHset.csv").set_index("TRAV_name")}
    for chain, label, ovh_col in (("TRB", "TRBV", "TRBV"), ("TRA", "TRAV", "TRAV")):
        by_nt = {}
        for g, nt in vb[chain].items():
            by_nt.setdefault(nt, []).append(g)
        for nt, genes in sorted(by_nt.items(), key=lambda kv: _natkey(sorted(kv[1], key=_natkey)[0])):
            genes = sorted(genes, key=_natkey)
            oh = ohs[chain].loc[genes[0], ovh_col]
            pool = ohs[chain].loc[genes[0], "set"]
            rows.append(_row("/".join(genes), nt,
                             f"Mouse {label} V region, consensus protein from HAM-07-007-012, mouse codon-optimized; ATG (leader) to the Cys104 codon ({len(nt)} nt); "
                             f"last nt re-coded to carry the {oh} overhang (synonymous only); {'TRAV pool ' + pool if chain == 'TRA' else 'Step-1 TRBV set ' + pool}"
                             + (f"; same sequence for {', '.join(genes)}" if len(genes) > 1 else "")))
    trac, trbc = _consts()
    rows.append(_row("TRBC1_Cys_S57C", trbc[WINDOW:], f"Mouse TRBC1 constant, Cys-engineered (S57C = TGC), codon-optimized, nt {WINDOW + 1}-{len(trbc)} (the first {WINDOW} nt are re-coded per TRAV for its overhang, so they are not in this feature); no LVL; ends ...KRKNS"))
    rows.append(_row("TRAC_Cys_T48C", trac[3 + WINDOW:], f"Mouse TRAC constant, Cys-engineered (T48C = TGC), codon-optimized, nt {WINDOW + 1}-{len(trac) - 3} counted from IQN (the first {WINDOW} nt are re-coded per TRBV for its overhang; the J/C residue is carried by the TRAJ segment); no LVL; ends ...LRLWSS (stop codon TGA follows)"))
    linker = open(REF / "RAKR_GSG_P2A.txt").read().strip().upper()
    assert str(Seq(linker).translate()) == "RAKRGSGATNFSLLKQAGDVEENPGP"
    rows.append(_row("furin_RAKR", linker[:12], "Furin cleavage site RAKR between TRBC1 and GSG-P2A (copied from the supplied pMSCV TCR vector)"))
    rows.append(_row("GSG-P2A", linker[12:], "GSG linker + P2A self-cleaving peptide (GSGATNFSLLKQAGDVEENPGP), codons as in the supplied pMSCV TCR vector"))
    return rows


CELLRANGER = REF / "cellranger_genes" / "refdata-cellranger-vdj-GRCm38-alts-ensembl-7.0.0" / "fasta" / "regions.fa"


def j_germline_features():
    """Germline (Cell Ranger GRCm38 J-REGION) nucleotide core of every J gene we support: the DNA encoding the FR4 protein in
    TRJ_seqs.csv. For TRAJ the table's last residue is the J/C split-codon residue (encoded across the splice, not in the J
    exon), so it is excluded. NOTE: constructs do not contain these codons (J DNA is re-synthesized per TCR with random
    synonymous codons), so these are reference sequences for alignment, not exact matches to built plasmids."""
    trj = pd.read_csv(REF / "TRJ_seqs.csv").set_index("TRJ").seq.to_dict()
    germ = {}
    for r in SeqIO.parse(CELLRANGER, "fasta"):
        f = r.description.split("|")
        if f[3] == "J-REGION":
            germ.setdefault(f[2], []).append(str(r.seq).upper())
    rows = []
    for g in sorted(trj, key=lambda x: (x[:4], _natkey(x))):
        core = trj[g][:-1] if g.startswith("TRAJ") else trj[g]
        hits = set()
        for s_ in germ[g]:
            for fr in range(3):
                pr = str(Seq(s_[fr:len(s_) - ((len(s_) - fr) % 3)]).translate())
                i = pr.find(core)
                if i != -1:
                    hits.add(s_[fr + 3 * i: fr + 3 * i + 3 * len(core)])
        assert len(hits) == 1, f"{g}: FR4 core {core} found {len(hits)} distinct times in the germline J region"
        nt = hits.pop()
        rows.append(_row(f"{g}_germline_FR4", nt, f"Germline {g} nucleotides encoding FR4 {core} (Cell Ranger GRCm38 J-REGION)"
                         + ("; the J/C split-codon residue (" + trj[g][-1] + ") is not in the J exon" if g.startswith("TRAJ") else "")
                         + "; reference only: built constructs use different (random synonymous) codons for J"))
    return rows


def clone_features(t, oligo, p, trj):
    """p = pieces dict from design_clone (oh1, oh2, f1, f2, oc, pool, cons, linker); trj = {J gene: FR4(+J/C residue) protein}."""
    O = oligo.upper()
    oc, f1, f2, pool = p["oc"], p["f1"], p["f2"], p["pool"]
    mid = (oc["bsmb1"] if pool == "A" else oc["bsa1"]).upper()
    i = len(oc["fwd_primer"]) + len(oc["bbs1"][0]) + len(f1.trbv_right_frag)
    k = O.index(f2.trbc_left_frag.upper(), i); seg_b = O[i:k]
    i2 = k + len(f2.trbc_left_frag) + len(mid) + len(f2.trav_right_frag)
    k2 = O.index(f1.trac_left_frag.upper(), i2); seg_a = O[i2:k2]
    rows = []
    vb = v_blocks()
    rows.append(_row(t["trbv"], vb["TRB"][t["trbv"]], f"Mouse {t['trbv']} V region, ATG to Cys104; carries overhang {p['oh1'].TRBV}"))
    for nm, seg, cdr3, jg, tag in (("b", seg_b, t["cdr3b"], t["trbj"], "TRBJ"), ("a", seg_a, t["cdr3a"], t["traj"], "TRAJ")):
        aa = cdr3[1:]
        assert str(Seq(seg).translate()) == aa + trj[jg], f"{tag} segment does not translate to CDR3 + J"
        rows.append(_row(f"CDR3{nm}_{cdr3}", seg[:3 * len(aa)], f"CDR3{'β' if nm == 'b' else 'α'} {cdr3} (junction after Cys104; this construct's codons, random per TCR)"))
        rows.append(_row(f"{jg}_FR4", seg[3 * len(aa):], f"{jg} FR4 {trj[jg]}" + (" (last residue = J/C split-codon residue)" if tag == "TRAJ" else "") + "; this construct's codons"))
    trac, trbc = _consts()
    trbc_full = (f2.trbc_left_frag + f2.trbc_right_frag[4:]).upper()
    trac_full = (f1.trac_left_frag + f1.trac_right_frag[4:]).upper() + p["cons"][:-3]
    assert str(Seq(trbc_full).translate()) == str(Seq(trbc).translate()) and str(Seq(trac_full).translate()) == str(Seq(trac[3:]).translate())
    rows.append(_row("TRBC1_Cys_S57C (this clone)", trbc_full, f"Full TRBC1 Cys constant as built for {t['trav']} (first {WINDOW} nt re-coded for overhang {p['oh2'].TRBC})"))
    rows.append(_row(t["trav"], vb["TRA"][t["trav"]], f"Mouse {t['trav']} V region, ATG to Cys104; carries overhang {p['oh2'].TRAV}"))
    rows.append(_row("TRAC_Cys_T48C (this clone)", trac_full, f"Full TRAC Cys constant (from IQN) as built for {t['trbv']} (first {WINDOW} nt re-coded for overhang {p['oh1'].TRAC}); stop codon TGA follows"))
    lk = p["linker"]
    rows.append(_row("furin_RAKR", lk[:12], "Furin cleavage site RAKR"))
    rows.append(_row("GSG-P2A", lk[12:], "GSG linker + P2A"))
    return rows


def write(rows, path_base):
    df = pd.DataFrame(rows, columns=HEADER)
    df.to_csv(f"{path_base}.csv", index=False)
    df.to_csv(f"{path_base}.tsv", index=False, sep="\t")
    return df
