#!/usr/bin/env python
"""
Annotated protein GenBank files for the mouse TCR constant regions (native, Cys-engineered, LVL), written next to the
IMGT FASTAs in references/mouse/imgt_genes_aa/. For viewing (SnapGene etc.); nothing in the pipeline reads them.

Source sequences (not edited):
  IMGT_TRAC_aa.fa            native TRAC*01
  IMGT_TRAC_LVL-Cys_aa.fa    TRAC with T48C + S112L + G115V (ClutchBio/HDR reference)
  IMGT_TRBC_aa.fa            native TRBC1*01 (taken from the constant domain start, i.e. numbering as in TRBC1_Cys)
  IMGT_TRBC1_Cys_aa.fa       TRBC1 with S57C
Derived in silico from native TRAC*01 (no FASTA exists): TRAC_Cys (T48C only, the form this pipeline uses) and
TRAC_LVL (S112L + G115V only).

Residue numbering counts the first residue (IMGT 'X' = the J/C split-codon residue) as 1, as in Cohen 2007 / Kuball 2007.
Every annotated residue is checked against the sequence; the script stops if a claim is wrong.

usage: uv run python TCRAFT/scripts/build_constant_genbanks.py
"""
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

D = Path(__file__).resolve().parents[1] / "references" / "mouse" / "imgt_genes_aa"
CITE_CYS = "Cohen 2007 Cancer Res 67:3898; Kuball 2007 Blood 109:2331"
CITE_LVL = "Haga-Friedman 2012 J Immunol 188:5538 (defined for the TCR alpha chain)"
# Paper definition (Haga-Friedman 2012, text: "the three LVL mutations (Ser->Leu, Gly->Val, and Phe->Leu)", human F4 TCR alpha).
# TM windows transcribed from Fig. 1A (image): Ha(wt) LSVIGFRILLLKVVGFNLLMT ; a-LVL LLVIVLRILLLKVVGFNLLMT
PAPER_WT, PAPER_LVL = "LSVIGFRILLLKVVGFNLLMT", "LLVIVLRILLLKVVGFNLLMT"
THREE = {"A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe", "G": "Gly", "H": "His", "I": "Ile", "K": "Lys", "L": "Leu", "M": "Met",
         "N": "Asn", "P": "Pro", "Q": "Gln", "R": "Arg", "S": "Ser", "T": "Thr", "V": "Val", "W": "Trp", "X": "Xaa", "Y": "Tyr"}


def read(fn, key=None):
    for r in SeqIO.parse(D / fn, "fasta"):
        if key is None or key in r.id:
            return str(r.seq).upper().replace("*", "")
    raise KeyError(fn)


def mutate(seq, muts):
    s = list(seq)
    for pos, old, new in muts:
        assert s[pos - 1] == old, f"native residue at {pos} is {s[pos - 1]}, not {old}"
        s[pos - 1] = new
    return "".join(s)


def feat(a, b, label, note):
    return SeqFeature(FeatureLocation(a - 1, b), type="misc_feature", qualifiers={"label": [label], "note": [note]})  # a,b 1-based inclusive


def build(name, desc, seq, gene, split_note, features):
    r = SeqRecord(Seq(seq), id=name, name=name[:16], description=desc, annotations={"molecule_type": "protein", "topology": "linear", "organism": "Mus musculus"})
    r.features = [SeqFeature(FeatureLocation(0, len(seq)), type="source", qualifiers={"organism": ["Mus musculus"], "note": [gene]})]
    r.features.append(feat(1, 1, "J/C split-codon residue (X)", split_note))
    r.features += features
    SeqIO.write(r, D / f"{name}.gb", "genbank")
    return r


def check(seq, pos, aa):
    assert seq[pos - 1] == aa, f"{pos}: expected {aa}, found {seq[pos - 1]}"


def mut_feat(seq, pos, old, new, kind, cite):
    check(seq, pos, new)
    return feat(pos, pos, f"{old}{pos}{new}", f"{kind}: {THREE[old]}{pos}->{THREE[new]} ({cite})")


def target_feat(seq, pos, aa, kind, cite):
    check(seq, pos, aa)
    return feat(pos, pos, f"{aa}{pos} (native; target of {kind})", f"native {THREE[aa]}{pos}; replaced in the {kind} versions ({cite})")


def main():
    trac = read("IMGT_TRAC_aa.fa")
    trac_lvlcys = read("IMGT_TRAC_LVL-Cys_aa.fa")
    t1 = read("IMGT_TRBC_aa.fa", "TRBC1*01"); trbc = t1[t1.index("DLRNVTPP") - 1:]  # constant domain start (matches TRBC1_Cys numbering)
    trbc_cys = read("IMGT_TRBC1_Cys_aa.fa")
    assert len(trbc) == len(trbc_cys) == 173 and len(trac) == 137 and len(trac_lvlcys) == 137
    split_trac = "IMGT 'X': residue encoded across the J/C splice, (J last nt)+AC; it is N, D, Y or H depending on the TRAJ gene (TRAC itself continues IQN...)"
    split_trbc = "IMGT 'X': residue encoded across the J/C splice; mouse TRBC begins (G)AG GAT CTG = E-D-L, so X = Glu in TRBC1"

    # LVL as defined by the paper, mapped onto mouse TRAC by aligning the TM windows
    w0 = trac.index("NLSVMGL") + 1                      # 0-based start of the window 'LSVMGL...' in mouse TRAC
    paper_subs = [(w0 + 1 + i, PAPER_WT[i], PAPER_LVL[i]) for i in range(len(PAPER_WT)) if PAPER_WT[i] != PAPER_LVL[i]]
    assert [(a, b) for _, a, b in paper_subs] == [("S", "L"), ("G", "V"), ("F", "L")], "paper substitutions are not Ser->Leu, Gly->Val, Phe->Leu"
    assert [p for p, _, _ in paper_subs] == [112, 115, 116], "mouse positions of the paper's substitutions changed"
    mouse_lvl = list(trac)
    for pos, _old, new in paper_subs:
        mouse_lvl[pos - 1] = new                         # position 116 is already L in mouse: no change
    assert trac[115] == "L", "mouse residue 116 is expected to be Leu already"
    assert "".join(mouse_lvl) == mutate(trac, [(112, "S", "L"), (115, "G", "V")]), "paper-LVL mapped to mouse != S112L+G115V"
    assert mutate(trac, [(48, "T", "C")]).__len__() == len(trac_lvlcys)

    # sanity: the diffs the files imply
    assert mutate(trac, [(48, "T", "C"), (112, "S", "L"), (115, "G", "V")]) == trac_lvlcys, "TRAC LVL-Cys reference differs from native by something other than T48C/S112L/G115V"
    assert mutate(trbc, [(57, "S", "C")])[1:] == trbc_cys[1:], "TRBC1 Cys reference differs from native by something other than S57C"

    cys_t = lambda s: [mut_feat(s, 48, "T", "C", "engineered interchain disulfide", CITE_CYS)]
    lvl_window = lambda s, a, b, note: feat(a, b, "TM region targeted by LVL (112-116)", note)
    phe_leu = lambda s: [feat(116, 116, "L116 (paper's Phe->Leu position: already Leu in mouse)", "human F116 -> Leu in the paper's LVL; mouse already has Leu here, so no change is made (" + CITE_LVL + ")")]
    lvl_tm_note = ("paper's LVL = Ser->Leu, Gly->Val, Phe->Leu in the human TCR alpha TM (wt LSVIGF -> LLVIVL). Mapped to mouse TRAC: S112L, G115V, and the Phe->Leu "
                   "position (116) is already Leu, so mouse LVL = S112L + G115V. Mouse M114 (human I) is NOT mutated in the paper; the supplied pMSCV vector additionally has M114I (NLLVIVLRILL)")

    # ---- TRAC
    build("IMGT_TRAC_aa", "Mouse TRAC*01, native (IMGT M64239); annotated target positions", trac, "TRAC*01 native", split_trac,
          [target_feat(trac, 48, "T", "Cys engineering", CITE_CYS), lvl_window(trac, 112, 116, lvl_tm_note),
           target_feat(trac, 112, "S", "LVL", CITE_LVL), target_feat(trac, 114, "M", "the pMSCV-vector variant only (M114I); NOT mutated in the paper", "supplied pMSCV vector"), target_feat(trac, 115, "G", "LVL", CITE_LVL)] + phe_leu(trac))
    trac_cys = mutate(trac, [(48, "T", "C")])
    build("IMGT_TRAC_Cys_aa", "Mouse TRAC with T48C only (derived in silico from TRAC*01); the form used by this pipeline, no LVL", trac_cys, "TRAC T48C (derived)", split_trac,
          cys_t(trac_cys) + [lvl_window(trac_cys, 112, 116, "native TM; LVL NOT applied in this version")])
    lvl = mutate(trac, [(112, "S", "L"), (115, "G", "V")])
    build("IMGT_TRAC_LVL_aa", "Mouse TRAC with S112L + G115V only, no Cys (derived in silico); NOT used, reference only", lvl, "TRAC LVL (derived)", split_trac,
          [mut_feat(lvl, 112, "S", "L", "LVL transmembrane hydrophobic mutation", CITE_LVL), mut_feat(lvl, 115, "G", "V", "LVL transmembrane hydrophobic mutation", CITE_LVL),
           lvl_window(lvl, 112, 116, lvl_tm_note)] + phe_leu(lvl))
    build("IMGT_TRAC_LVL-Cys_aa", "Mouse TRAC with T48C + S112L + G115V (IMGT_TRAC_LVL-Cys_aa.fa); NOT used, reference only", trac_lvlcys[:137], "TRAC LVL-Cys (reference file)", split_trac,
          cys_t(trac_lvlcys) + [mut_feat(trac_lvlcys, 112, "S", "L", "LVL transmembrane hydrophobic mutation", CITE_LVL),
                                mut_feat(trac_lvlcys, 115, "G", "V", "LVL transmembrane hydrophobic mutation", CITE_LVL), lvl_window(trac_lvlcys, 112, 116, lvl_tm_note)] + phe_leu(trac_lvlcys))

    # ---- TRBC1  (no LVL version exists: LVL is an alpha-chain TM design)
    build("IMGT_TRBC1_aa", "Mouse TRBC1*01, native (from the constant-domain start; upstream EX0 residues omitted); annotated target position", trbc, "TRBC1*01 native", split_trbc,
          [target_feat(trbc, 57, "S", "Cys engineering", CITE_CYS)])
    build("IMGT_TRBC1_Cys_aa", "Mouse TRBC1 with S57C (IMGT_TRBC1_Cys_aa.fa); the form used by this pipeline", trbc_cys, "TRBC1 S57C", split_trbc,
          [mut_feat(trbc_cys, 57, "S", "C", "engineered interchain disulfide", CITE_CYS)])

    for f in sorted(D.glob("IMGT_TR*C*.gb")):
        r = SeqIO.read(f, "genbank")
        print(f"{f.name:28s} {len(r.seq):4d} aa  features: {[x.qualifiers['label'][0] for x in r.features if x.type == 'misc_feature']}")


if __name__ == "__main__":
    main()
