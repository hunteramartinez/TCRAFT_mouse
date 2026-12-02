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
import json
import re
import sys
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from TCRAFT.overhang_tools import SITES, rc  # noqa: E402

REFM = ROOT / "TCRAFT" / "references" / "mouse"
D = REFM / "imgt_genes_aa"
DNT = REFM / "imgt_genes_nt"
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


def nt_files():
    """Nucleotide FASTA + annotated GenBank for native and Cys-engineered TRAC / TRBC1 (the pipeline's real constants).

    Cys sequences are copied from mouse_constants_cys_nt.fa (built by build_mouse_constants.py: Cys codon + synonymous
    removal of BsaI/BsmBI/BbsI/SapI/XbaI/EcoRI/XhoI/EcoRV/NotI sites); native from the IMGT nt FASTAs. Each synonymous
    codon change is annotated with the site it removes; the script stops if a claim does not hold."""
    cys_all = {r.id.split()[0]: str(r.seq).upper() for r in SeqIO.parse(REFM / "mouse_constants_cys_unedited_nt.fa", "fasta")}
    nat_c = {r.id.split("|")[1]: str(r.seq).upper() for r in SeqIO.parse(DNT / "IMGT_TRAC_nt.fa", "fasta")}
    nat_b = {r.id.split("|")[1]: str(r.seq).upper() for r in SeqIO.parse(DNT / "IMGT_TRBC_nt.fa", "fasta")}
    na = "G" + nat_c["TRAC*01"][1:]                      # IMGT 'n' = the J-exon's last nt; (G)AC = Asp in the reference
    na = na[:len(na) // 3 * 3]
    nb = nat_b["TRBC1*01"]; nb = nb[nb.index("GAGGATCTGAGAAAT"):]; nb = nb[:len(nb) // 3 * 3]
    specs = [("TRAC", na, cys_all["TRAC_Cys_T48C_no-stop"], 48, "T", read("IMGT_TRAC_aa.fa"), "TRAC constant region (mouse TRAC*01)", "D"),
             ("TRBC1", nb, cys_all["TRBC1_Cys_S57C_no-stop"], 57, "S", read("IMGT_TRBC_aa.fa", "TRBC1*01"), "TRBC1 constant region (mouse TRBC1*01)", "E")]
    sites = [(n, x) for n, x in SITES_NAMED.items()]
    for gene, nat, cys, cpos, naa, nat_aa_ref, what, first_aa in specs:
        assert len(nat) == len(cys) and len(nat) % 3 == 0
        pn, pc = str(Seq(nat).translate()), str(Seq(cys).translate())
        ref_aa = nat_aa_ref[nat_aa_ref.index("DLRNVTPP") - 1:] if gene == "TRBC1" else nat_aa_ref
        assert pn[0] == pc[0] == first_aa and pn[1:] == ref_aa[1:] and len(pn) == len(ref_aa), f"{gene}: native nucleotide does not translate to the IMGT protein"
        assert [(i + 1, a, b) for i, (a, b) in enumerate(zip(pn, pc)) if a != b] == [(cpos, naa, "C")], f"{gene}: protein differs from native by more than {naa}{cpos}C"
        cod = lambda s, i: s[3 * i:3 * i + 3]
        def hits(seq, site):
            return [m.start() for pat in {site, rc(site)} for m in re.finditer("(?=%s)" % pat, seq)]
        feats_nat, feats_cys = [], []
        for name, site in sites:
            for h in hits(nat, site):
                feats_nat.append(feat(h + 1, h + len(site), f"{name} site (removed in the domesticated version)", f"{name} recognition site at nt {h + 1}-{h + len(site)} of the native IMGT sequence"))
        for name, site in sites:
            assert hits(cys, site) == [], f"{gene}: {name} site still present in the Cys sequence"
        n_syn = 0
        for i in range(len(nat) // 3):
            a, b = cod(nat, i), cod(cys, i)
            if a == b:
                continue
            aa, bb = str(Seq(a).translate()), str(Seq(b).translate())
            lo, hi = 3 * i + 1, 3 * i + 3
            if aa != bb:
                note = f"{THREE[aa]}{i + 1}->{THREE[bb]}: codon {a}->{b} ({CITE_CYS})"
                feats_cys.append(feat(lo, hi, f"{aa}{i + 1}C codon {a}>{b}", note))
            else:
                n_syn += 1
                removed = [name for name, site in sites for h in hits(nat, site) if h < hi and h + len(site) > lo - 1]
                assert removed, f"{gene}: synonymous change at codon {i + 1} does not remove any screened site"
                feats_cys.append(feat(lo, hi, f"syn {a}>{b} (codon {i + 1}, {aa}): removes {'/'.join(sorted(set(removed)))}", "synonymous change; the protein is unchanged"))
        gc = [x for x in feats_cys if "C codon" in x.qualifiers["label"][0]]
        assert len(gc) == 1 and int(gc[0].location.start) == 3 * (cpos - 1), f"{gene}: Cys codon not at residue {cpos}"
        tgt = [feat(3 * (cpos - 1) + 1, 3 * cpos, f"{naa}{cpos} codon {cod(nat, cpos - 1)} (native; target of Cys engineering)", f"native {THREE[naa]}{cpos}; replaced by Cys in the engineered version ({CITE_CYS})")]
        split = feat(1, 1, "J/C split-codon base (first nt)", f"first nucleotide belongs to the J exon's last base; the reference codon is {nat[:3]} = {first_aa}. IMGT 'n'/(G) convention" + ("; it is A/G/T/C -> N/D/Y/H depending on the TRAJ gene" if gene == "TRAC" else ""))
        for tag, seq, extra, desc in (("", nat, tgt + feats_nat, f"Mouse {gene} native IMGT nucleotide sequence (starts at the first codon after J; no stop)"),
                                      ("Cys_", cys, feats_cys, f"Mouse {gene} Cys-engineered, domesticated nucleotide sequence used by this pipeline (no stop; the pipeline adds TGA after TRAC); first 30 nt are re-coded per V gene in the library tables")):
            name = f"IMGT_{gene}_{tag}nt"
            r = SeqRecord(Seq(seq), id=name, name=name[:16], description=desc, annotations={"molecule_type": "DNA", "topology": "linear", "organism": "Mus musculus"})
            r.features = [SeqFeature(FeatureLocation(0, len(seq)), type="source", qualifiers={"organism": ["Mus musculus"]}),
                          SeqFeature(FeatureLocation(0, len(seq)), type="CDS", qualifiers={"label": [what + (" Cys" if tag else "")], "codon_start": ["1"], "translation": [str(Seq(seq).translate())]}),
                          split] + extra
            SeqIO.write(r, DNT / f"{name}.gb", "genbank")
        out = DNT / f"IMGT_{gene}_Cys_nt.fa"
        out.write_text(f">IMGT_{gene}_Cys_nt | {what} Cys-engineered ({naa}{cpos}C), domesticated; copy of mouse_constants_cys_unedited_nt.fa | {len(cys)} nt\n{cys}\n")
        assert "".join(l.strip() for l in open(out) if not l.startswith(">")) == cys
        for e in [x for x in json.load(open(REFM / "mouse_constants_pam_edits.json")) if x["gene"] == gene]:
            ci = e["codon"] - 1
            assert cod(cys, ci) == e["old"] and cod(nat, ci) == e["old"], f"{gene}: PAM-edit codon {e['codon']} differs from {e['old']}"
            ef = feat(3 * ci + 1, 3 * ci + 3, f"PAM edit {e['old']}>{e['new']} (codon {e['codon']}, {e['aa']}), {e['guide']}",
                      f"synonymous; the protein is unchanged. Breaks the PAM of {e['guide']} ({e['sequence']}): minus/plus-strand PAM {e['pam_before']} -> {e['pam_after']} "
                      f"(neither NGG nor NAG), so Cas9 guided by it does not recognise the transgene constant. Endogenous genes keep the PAM. "
                      f"Applied by build_mouse_constants.py; this is the sequence the pipeline uses.")
            for tag, seq0, extra, desc in (("", nat, tgt + feats_nat, f"Mouse {gene} native IMGT nucleotide sequence + PAM edit for {e['guide']}"),
                                           ("Cys_", cys, feats_cys, f"Mouse {gene} Cys-engineered, domesticated + synonymous PAM edit {e['old']}>{e['new']} for {e['guide']}; the form the pipeline uses")):
                s2 = seq0[:3 * ci] + e["new"] + seq0[3 * ci + 3:]
                assert str(Seq(s2).translate()) == str(Seq(seq0).translate())
                name = f"IMGT_{gene}_{tag}PAMmut_nt"
                r = SeqRecord(Seq(s2), id=name, name=name[:16], description=desc, annotations={"molecule_type": "DNA", "topology": "linear", "organism": "Mus musculus"})
                r.features = [SeqFeature(FeatureLocation(0, len(s2)), type="source", qualifiers={"organism": ["Mus musculus"]}),
                              SeqFeature(FeatureLocation(0, len(s2)), type="CDS", qualifiers={"label": [what + (" Cys" if tag else "")], "codon_start": ["1"], "translation": [str(Seq(s2).translate())]}),
                              split] + sorted(extra + [ef], key=lambda f: int(f.location.start))
                SeqIO.write(r, DNT / f"{name}.gb", "genbank")
                (DNT / f"{name}.fa").write_text(f">{name} | {desc} | {len(s2)} nt\n{s2}\n")
                if tag:
                    pipe = next(str(x.seq).upper() for x in SeqIO.parse(REFM / "mouse_constants_cys_nt.fa", "fasta") if x.id.startswith(gene))
                    assert pipe == s2, f"{name} differs from mouse_constants_cys_nt.fa"
                print(f"  {name}: {len(s2)} nt, codon {e['codon']} {e['old']}>{e['new']}")
        print(f"{gene}: native {len(nat)} nt -> Cys {len(cys)} nt | {naa}{cpos}C codon {cod(nat, cpos - 1)}>{cod(cys, cpos - 1)} | {n_syn} synonymous changes, each removing a screened site | {len(feats_nat)} native sites annotated")


SITES_NAMED = {"BsaI": "GGTCTC", "BsmBI": "CGTCTC", "BbsI": "GAAGAC", "SapI": "GCTCTTC", "XbaI": "TCTAGA", "EcoRI": "GAATTC", "XhoI": "CTCGAG", "EcoRV": "GATATC", "NotI": "GCGGCCGC"}


if __name__ == "__main__":
    main()
    nt_files()
