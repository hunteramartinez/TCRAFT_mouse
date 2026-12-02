#!/usr/bin/env python
"""
Build nucleotide sequences for the Cys-engineered mouse constant regions used by the
mouse TCRAFT cassette (TRBV-TRBC-P2A-TRAV-TRAC), starting at the first full codon after the
J segment (TRAC: D-I-Q..., TRBC: E-D-L...), and report how many 4-nt overhangs can be written
into the N-terminal window of each constant by synonymous recoding.

Engineering (cysteines after Cohen et al. 2007 Cancer Res 67:3898 and Kuball et al. 2007 Blood 109:2331; see docs/;
LVL transmembrane mutation (Haga-Friedman et al. 2012 J Immunol 188:5538) intentionally NOT applied):
  TRAC : T48C   (...DK[T>C]VLDM...)
  TRBC : S57C   (...GV[S>C]TDP...)
Protein output is checked against references/mouse/imgt_genes_aa/IMGT_TRAC_LVL-Cys_aa.fa
(upstream of the TM, where the LVL edits are absent) and IMGT_TRBC1_Cys_aa.fa.

usage: uv run python TCRAFT/scripts/build_mouse_constants.py
"""
import argparse
from itertools import product
from pathlib import Path

from Bio.Data.CodonTable import standard_dna_table
from Bio.Seq import Seq

REF = Path(__file__).resolve().parents[1] / "references" / "mouse"
FWD = standard_dna_table.forward_table
SYN = {}
for cod, aa in FWD.items():
    SYN.setdefault(aa, []).append(cod.lower())


def fasta(path):
    recs, name, seq = [], None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name:
                recs.append((name, "".join(seq)))
            name, seq = line[1:], []
        else:
            seq.append(line)
    if name:
        recs.append((name, "".join(seq)))
    return recs


def rc(s):
    return str(Seq(s).reverse_complement())


def get_constants():
    # TRAC: IMGT nt starts with a partial first codon 'n' -> G (G-AC = Asp)
    trac = [s for n, s in fasta(REF / "imgt_genes_nt" / "IMGT_TRAC_nt.fa") if "|TRAC*01|" in n][0]
    trac = "g" + trac[1:]
    # TRBC1: begin at the E-D-L codons (GAG GAT CTG), dropping the upstream EX0 residues
    trbc = [s for n, s in fasta(REF / "imgt_genes_nt" / "IMGT_TRBC_nt.fa") if "|TRBC1*01|" in n][0]
    trbc = trbc[trbc.index("gaggatctgagaaat"):]
    # trim both to complete codons, drop stop / TM tail not needed for window analysis
    trac = trac[: len(trac) // 3 * 3]
    trbc = trbc[: len(trbc) // 3 * 3]
    return trac, trbc


def apply_cys(nt, motif_aa, pos_in_motif):
    prot = str(Seq(nt).translate())
    i = prot.index(motif_aa) + pos_in_motif
    assert prot[i] in "TS", (prot[i], motif_aa)
    codon_start = i * 3
    return nt[:codon_start] + "tgc" + nt[codon_start + 3:]


def windows_overhangs(nt, n_codons=10):
    """All 4-mers writable by synonymous recoding within the first n_codons codons.
    Returns {4mer: [offsets]} (offset = nt index of the 4-mer start inside the constant)."""
    prot = str(Seq(nt[: n_codons * 3]).translate())
    out = {}
    for s in range(0, n_codons * 3 - 3):
        c0, c1 = s // 3, (s + 3) // 3
        span = range(c0, c1 + 1)
        for combo in product(*[SYN[prot[c]] for c in span]):
            joined = "".join(combo)
            off = s - c0 * 3
            oh = joined[off: off + 4]
            out.setdefault(oh.upper(), set()).add(s)
    return out


def main():
    trac, trbc = get_constants()
    trac_cys = apply_cys(trac, "DKTVLDM", 2)
    trbc_cys = apply_cys(trbc, "GVSTDP", 2)

    # domesticate: remove BsaI/BsmBI/BbsI/SapI/XbaI/EcoRI/XhoI/EcoRV/NotI sites by synonymous swaps
    import json
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from TCRAFT.overhang_tools import clean_nt, count_problems
    from TCRAFT.sgrna_tools import pam_edit, scan, select
    ap = argparse.ArgumentParser()
    ap.add_argument("--sgrna", help="guides to protect the constants from (default: references/mouse/sgrna/selected.txt)")
    sel = select(ap.parse_args().sgrna)
    print("selected guides:", ", ".join(n for n, _ in sel) or "none")
    usage = json.load(open(REF / "mouse_codon_usage.json"))
    for nm, seq in (("TRAC", trac_cys), ("TRBC1", trbc_cys)):
        print(f"{nm}: screened-site hits before domestication: "
              f"{count_problems(seq) - sum(seq.upper().count(h) for h in ('AAAAA','CCCCC','GGGGG','TTTTT'))}")
    trac_cys = clean_nt(trac_cys, usage, sites_only=True)
    trbc_cys = clean_nt(trbc_cys, usage, sites_only=True)

    p_trac, p_trbc = str(Seq(trac_cys).translate()), str(Seq(trbc_cys).translate())
    ref_trac = fasta(REF / "imgt_genes_aa" / "IMGT_TRAC_LVL-Cys_aa.fa")[0][1].replace("X", "D", 1)
    ref_trbc = fasta(REF / "imgt_genes_aa" / "IMGT_TRBC1_Cys_aa.fa")[0][1].replace("X", "E", 1)
    n = 100  # compare upstream of the transmembrane region (LVL edits sit in the TM)
    assert p_trac[:n] == ref_trac[:n], "TRAC protein mismatch vs LVL-Cys reference (N-term)"
    assert p_trbc[: len(ref_trbc)] == ref_trbc, "TRBC1 protein mismatch vs TRBC1_Cys reference"
    print(f"TRAC Cys: {len(p_trac)} aa  starts {p_trac[:12]}  | TRBC1 Cys: {len(p_trbc)} aa  starts {p_trbc[:12]}")

    # unedited (Cys + domesticated) reference, kept for the annotated GenBank files
    hdr = {"TRAC": ">TRAC_Cys_T48C_no-stop  (starts at D codon after J; LVL not applied; domesticated)",
           "TRBC1": ">TRBC1_Cys_S57C_no-stop (starts at E codon after J; domesticated)"}
    with open(REF / "mouse_constants_cys_unedited_nt.fa", "w") as fh:
        fh.write(hdr["TRAC"] + "\n" + trac_cys + "\n" + hdr["TRBC1"] + "\n" + trbc_cys + "\n")

    # synonymous PAM edits so the selected sgRNAs (references/mouse/sgrna/selected.txt, or --sgrna) do not recognise the constants
    consts = {"TRAC": trac_cys.upper(), "TRBC1": trbc_cys.upper()}
    edits = []
    for gid, g in sel:
        for _ in range(3):
            todo = [(nm, h) for nm, seq in consts.items() for h in scan({nm: seq}, {gid: g}) if h[4] == 0 or h[6][1:] == "GG"]
            if not todo:
                break
            nm, h = todo[0]
            e = pam_edit(consts[nm], h, usage, count_problems)
            if e is None:
                raise SystemExit(f"{gid}: recognises {nm} (mm={h[4]}, PAM {h[6]}) and no synonymous change breaks its PAM outside the first 10 codons")
            ci, old, new, pb, pa = e
            consts[nm] = consts[nm][:3 * ci] + new + consts[nm][3 * ci + 3:]
            edits.append(dict(guide=gid, sequence=g, gene=nm, codon=ci + 1, aa=str(Seq(old).translate()), old=old, new=new, pam_before=pb, pam_after=pa))
            print(f"PAM edit for {gid}: {nm} codon {ci + 1} ({edits[-1]['aa']}) {old}>{new}; PAM {pb} -> {pa}")
        for nm, seq in consts.items():
            left = [x for x in scan({nm: seq}, {gid: g}) if x[4] <= 1 and x[6][1:] in ("GG",)]
            if left:
                print(f"WARNING: {gid} still recognises {nm} with {left[0][4]} mismatch(es), PAM {left[0][6]} (not PAM-editable); see check_sgrna.py")
    trac_cys, trbc_cys = consts["TRAC"].lower(), consts["TRBC1"].lower()
    assert str(Seq(trac_cys).translate()) == p_trac and str(Seq(trbc_cys).translate()) == p_trbc, "PAM edit changed a protein"
    json.dump(edits, open(REF / "mouse_constants_pam_edits.json", "w"), indent=1)

    out = REF / "mouse_constants_cys_nt.fa"
    with open(out, "w") as fh:
        for nm, k in (("TRAC", trac_cys), ("TRBC1", trbc_cys)):
            e = [f"{x['gene']} codon {x['codon']} {x['old']}>{x['new']} for {x['guide']}" for x in edits if x["gene"] == nm]
            fh.write(hdr[nm] + (f"; PAM edit: {'; '.join(e)}" if e else "") + "\n" + k + "\n")
    print("wrote", out, f"({len(edits)} PAM edit(s))")

    for name, nt in (("TRAC", trac_cys), ("TRBC1", trbc_cys)):
        ohs = windows_overhangs(nt, n_codons=10)
        nonpal = {o: s for o, s in ohs.items() if o != rc(o).upper()}
        print(f"{name}: {len(ohs)} distinct 4-mers writable in first 10 codons "
              f"({len(nonpal)} non-palindromic) of 256 possible")


if __name__ == "__main__":
    main()
