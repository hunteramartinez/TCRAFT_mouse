"""
Shared sgRNA helpers: guide catalog + selection, off-target-style scan, and the PAM-breaking synonymous edit.

Catalog:   references/mouse/sgrna/sgrna_trac_trbc.csv   (Design ID, Sequence, ... Notes)
Selection: references/mouse/sgrna/selected.txt          (one Design ID or 20-nt sequence per line; '#' comments)
           overridden by --sgrna on the scripts (comma list, a file path, or 'all')

A site is a 20-nt protospacer on either strand with <= 4 mismatches + NGG, or <= 3 mismatches + NAG. Mismatch positions are
numbered 1-20 from the PAM-distal end (13-20 = seed).
"""
import csv
from pathlib import Path

import numpy as np
from Bio.Seq import Seq

REF = Path(__file__).resolve().parent / "references" / "mouse"
CATALOG = REF / "sgrna" / "sgrna_trac_trbc.csv"
SELECTED = REF / "sgrna" / "selected.txt"
MAX_MM, MAX_MM_NAG = 4, 3

_T = str.maketrans("ACGTacgt", "TGCAtgca")
rc = lambda s: s.translate(_T)[::-1]  # noqa: E731
_CODE = np.full(256, 4, dtype=np.int8)
for _i, _c in enumerate("ACGT"):
    _CODE[ord(_c)] = _i


def _enc(s):
    return _CODE[np.frombuffer(s.upper().encode(), dtype=np.uint8)]


def catalog_rows(path=CATALOG):
    return list(csv.DictReader(open(path, encoding="utf-8-sig")))


def select(spec=None, rows=None):
    """spec: None -> selected.txt (empty/missing -> []); 'all' -> whole catalog; else comma list or file of Design IDs / sequences.
    -> list of (design_id, 20-nt sequence)"""
    rows = rows if rows is not None else catalog_rows()
    cat = {r["Design ID"]: r["Sequence"].strip().upper() for r in rows}
    if spec == "all":
        return list(cat.items())
    if spec is None:
        if not SELECTED.exists():
            return []
        items = SELECTED.read_text().split("\n")
    else:
        p = Path(spec)
        items = p.read_text().split("\n") if p.exists() else spec.split(",")
    items = [x.split("#")[0].strip() for x in items]
    out = []
    for it in (x for x in items if x):
        if it in cat:
            out.append((it, cat[it]))
        elif it.upper() in cat.values():
            out.append(("|".join(k for k, v in cat.items() if v == it.upper()), it.upper()))
        elif len(it) == 20 and set(it.upper()) <= set("ACGT"):
            out.append((f"custom_{it.upper()}", it.upper()))
        else:
            raise SystemExit(f"sgRNA selection: '{it}' is neither a Design ID in {CATALOG.name} nor a 20-nt sequence")
    return out


def scan(seqs, guides, max_mm=MAX_MM, max_mm_nag=MAX_MM_NAG):
    """seqs {name: dna}, guides {name: 20-nt} -> hits (guide, seqname, strand, pos0, mm, mm_positions, pam); pos0 is on that strand's string"""
    names = list(seqs)
    hits = []
    for strand in "+-":
        parts, starts, pos = [], [], 0
        for n in names:
            s = seqs[n] if strand == "+" else rc(seqs[n])
            parts.append(s); starts.append(pos); pos += len(s) + 25
        big = _enc("".join(p + "N" * 25 for p in parts))
        L = len(big)
        starts = np.array(starts)
        cN = np.concatenate([[0], np.cumsum((big == 4).astype(np.int32))])
        for gname, g in guides.items():
            ge = _enc(g)
            mm = np.zeros(L - 22, dtype=np.int8)
            for k in range(20):
                mm += (big[k:L - 22 + k] != ge[k])
            clean = (cN[23:L + 1] - cN[0:L - 22]) == 0
            ngg = (big[21:L - 1] == 2) & (big[22:L] == 2)
            nag = (big[21:L - 1] == 0) & (big[22:L] == 2)
            ok = clean & (((mm <= max_mm) & ngg) | ((mm <= max_mm_nag) & nag))
            for i in np.nonzero(ok)[0]:
                j = np.searchsorted(starts, i, side="right") - 1
                tgt = "".join("ACGT"[c] for c in big[i:i + 23])
                hits.append((gname, names[j], strand, int(i - starts[j]), int(mm[i]), [k + 1 for k in range(20) if tgt[k] != g[k]], tgt[20:23]))
    return hits


def pam_edit(seq, hit, usage, count_problems, min_codon=10):
    """One synonymous codon change that destroys the PAM of `hit` (a scan() hit on this sequence): the new PAM must be neither NGG
    nor NAG, no screened site / homopolymer may be added, and the codon must not be in the first `min_codon` codons (those carry the
    per-V-gene overhangs). Highest mouse codon usage wins. -> (codon index, old, new, pam_before, pam_after)"""
    seq = seq.upper()
    _, _, strand, i, _, _, pam_before = hit
    flip = strand == "-"
    strand_seq = rc(seq) if flip else seq
    ps = [i + 21, i + 22]                                   # the PAM's two G positions on the strand the guide reads
    fwd = [len(seq) - 1 - p for p in ps] if flip else ps
    best = None
    for pos in fwd:
        ci = pos // 3
        if ci < min_codon:
            continue
        old = seq[3 * ci:3 * ci + 3]
        aa = str(Seq(old).translate())
        for new, freq in usage[aa]:
            if new == old:
                continue
            cand = seq[:3 * ci] + new + seq[3 * ci + 3:]
            cs = rc(cand) if flip else cand
            pam_after = cs[i + 20:i + 23]
            if pam_after[1:] in ("GG", "AG") or count_problems(cand) > count_problems(seq):
                continue
            key = (freq, -sum(x != y for x, y in zip(old, new)))
            if best is None or key > best[0]:
                best = (key, ci, old, new, pam_before, pam_after)
    return None if best is None else best[1:]
