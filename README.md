# TCRAFT — mouse implementation

TCRAFT (**T**CR **R**apid **A**ssembly for **F**unctional **T**esting) is a scalable, low-cost platform for pooled
assembly of synthetic TCR libraries by Golden Gate cloning. This repository is a **direct mouse implementation of
the human TCRAFT design**: the assembly logic, oligo layout, A/B pooling scheme and software interface are the same;
only the sequences (V/J genes, constant regions, codon usage, overhang sets) are mouse.

The software turns a table of TCRs into CDR3 oligonucleotide pools to order, and then simulates the Golden Gate
assembly of those oligos to check that every TCR assembles into exactly the intended protein.

> Original method: Gaglione *et al.*, "Scalable TCR synthesis and screening enable antigen reactivity mapping in
> vitiligo", *Immunity* 2026 (`docs/gaglione_et_al.pdf`). Original human code: Rachit Mukkamala,
> [birnbaumlab/TCRAFT](https://github.com/birnbaumlab/TCRAFT).
> The separate CRISPR-HDR knock-in design for mouse lives on the `mouse-trac-hdr` branch.

## The mouse cassette

```
TRBV ─ CDR3β ─ TRBJ ─ TRBC1(Cys) ─ RAKR ─ GSG-P2A ─ TRAV ─ CDR3α ─ TRAJ(+J/C residue) ─ TRAC(Cys) ─ stop
```

- **Order:** β – P2A – α. The linker between TRBC1 (`…VKRKNS`) and TRAV is **`RAKR` (furin site) + `GSG-P2A`**
  (`RAKRGSGATNFSLLKQAGDVEENPGP`), copied from the supplied pMSCV TCR vector (`references/mouse/RAKR_GSG_P2A.txt`). The human
  TCRAFT linker has no furin site, because human TRBC ends in `…KRKDSRG`; mouse TRBC1 ends at `…KRKNS`, so the site is added.
- **Constants:** Cys-engineered mouse TRBC1 (S57C, `GVSTDP`→`GVCTDP`) and TRAC (T48C, `DKTVLD`→`DKCVLD`) for preferential α/β pairing; positions count
  the J/C split-codon residue as 1 (Cohen *et al.* 2007; Kuball *et al.* 2007; see References). The LVL transmembrane mutation is **not** applied (native TM tails). All TCRs use TRBC1.
- **Oligo layout** (identical to human): `fwd primer | BbsI | TRBV-right | CDR3β-J | TRBC-left | BsmBI-or-BsaI middle
  site | TRAV-right | CDR3α-J | TRAC-left | BbsI | rev primer`.
- **Three Golden Gate steps:** (1) the oligo is ligated into TRBV–TRAC vectors with BbsI; (2) a TRBC1-P2A-TRAV insert is
  placed between the two CDR3s with BsmBI (TRAV pool A) or BsaI (pool B); (3) the finished cassette is cut out with SapI and moved into the pMSCV retroviral destination vector.
- **Overhangs:** each V-gene vector carries a unique pair of 4-nt overhangs written into the gene by synonymous
  recoding only (never changing the protein; Cys104 is always preserved).
- **J–C junction:** the residue between TRAJ and TRAC is encoded by `(last J nucleotide) + AC` and is N, D, Y or H
  depending on the J gene. It is carried by the TRAJ sequence and TRAC starts at `IQN…`, as in the human design.

### Gene coverage

The V genes are those observed in the clonotype table used to build the references
(HAM-07-007-012, 164,646 paired clones): **89 TRAV and 22 TRBV genes** (identical-protein genes share a vector:
85 unique TRAV blocks), and **55 J genes** (43 TRAJ, 12 TRBJ). TCRs that use any other gene are reported in
`Invalid_CDR3_table.csv`. V sequences are per-gene **consensus** proteins (leader → Cys104) taken from the Cell Ranger
`sequence_aa` of every clone using that gene, so they follow your animals' sequences, not IMGT. (IMGT is only the
fallback for genes with <30 clones; several IMGT "N"-gene records are also wrong or truncated.)

### Pools

| Reaction | Vectors | Pools | Model fidelity f1* |
|---|---|---|---|
| Step 1 TRBV–TRAC (BbsI) | 22 | 1 (A) | 1.000 |
| Step 2 TRBC1–TRAV | 85 | 2: A = BsmBI (43), B = BsaI (42) | 0.9987 / 0.9991 |

\*Worst-case predicted correct-assembly score from the NEB 4-nt ligation-fidelity tables, using the scoring function of
Gaglione *et al.* (human sets score 0.63–0.80 under the same function). These are model scores, not measured rates.

**The `Pool` column in the oligo files is the Step-1 (TRBV) pool, so every oligo is in pool A and the "Pool B" files
are empty.** The TRAV A/B split is built into each oligo (middle site BsmBI vs BsaI), so you order one pool and
Step 2 separates it by enzyme.

## Installation

Requires [uv](https://docs.astral.sh/uv/). Python 3.11 and the package versions used are pinned
(`.python-version`, `pyproject.toml`, `uv.lock`).

```bash
git clone https://github.com/hunteramartinez/TCRAFT_mouse.git
cd TCRAFT_mouse
git checkout mouse-tcraft-direct
uv sync
```

Run everything with `uv run` (e.g. `uv run TCRAFT-generate ...`). Dependencies: numpy, pandas, tqdm, biopython.

## Usage

### 1. Prepare the TCR table

CSV with these columns (extra columns are ignored):

| Column | Content |
|---|---|
| `V_alpha`, `V_beta` | mouse V gene, no allele, e.g. `TRAV6D-6`, `TRBV12-1` |
| `J_alpha`, `J_beta` | J gene, no allele, e.g. `TRAJ31`, `TRBJ1-1` |
| `CDR3_alpha`, `CDR3_beta` | junction amino acids, **C … F/W** (the conserved Cys through the J-anchor F/W) |

To convert a paired clonotype table (columns `tra_v_call`, `tra_j_call`, `tra_junction_aa`, and the `trb_*`
equivalents):

```bash
uv run python TCRAFT/scripts/prepare_input_from_clonotypes.py clonotypes.csv tcrs.csv [--sample 2000 --seed 1]
```

### 2. Generate the oligo pools

```bash
uv run TCRAFT-generate tcrs.csv --output_dir out/generate
```
```python
from TCRAFT.Generate import generate_cdr3_oligos
generate_cdr3_oligos("tcrs.csv", output_dir="out/generate")
```

Outputs (in `output_dir`, default `./TCRAFT-generate_<date>`): `All_<N>_CDR3_oligos.csv`,
`Under300_*`/`Over300_*` oligo files (≤300 bp for e.g. Twist, >300 bp for e.g. IDT), `Oligo_Pool_Metadata.csv`
and `Invalid_CDR3_table.csv` (TCRs with an unsupported gene or that failed generation). Codon choice is random, so
repeated runs give different (equivalent) DNA; seed `random`/`numpy` for reproducibility.

### 3. Validate by simulated assembly

```bash
uv run TCRAFT-validate out/generate/All_<N>_CDR3_oligos.csv --output_dir out/validate
```

Simulates all three Golden Gate steps for every oligo on the real cloning plasmids (Step 1 BbsI into the TRBV–TRAC
vector, Step 2 BsmBI/BsaI with the TRBC1-P2A-TRAV donor, Step 3 SapI into the pMSCV destination), translates the ORF in
the final plasmid and requires (a) the exact intended protein, (b) no stray BsmBI/BsaI/BbsI/SapI/XbaI/XhoI/EcoRI/EcoRV/NotI
sites in the cassette and (c) no SapI site left in the final plasmid. Outputs
`Reference_Assembled_TCR_Sequences.csv` (the ATG…TGA cassette of each passing TCR, plus the final plasmid length), `Failed_Assemblies.csv` and
`Assembly_Metadata.csv`.

> Note: the protein check uses the same reference tables as generation, so it tests the assembly mechanics, not
> the biology of the tables themselves. The tables were additionally checked against the source data (below).

## Designing a single clone (ClutchBio route and our own routes)

`TCRAFT/scripts/design_clone.py` designs one TCR for any of three routes. It generates one CDR3 oligo (seeded; or reuse an
existing one with `--oligo-csv`), shares it across the routes, and checks each route in silico.

```bash
uv run python TCRAFT/scripts/design_clone.py --clone-id 9686 --clonotypes input_data/HAM-07-007-012/<clonotypes>.csv \
    --route all --outdir output/clone_9686
# or give the TCR explicitly: --trbv TRBV19 --trav TRAV9-1 --trbj TRBJ2-1 --traj TRAJ40 --cdr3b CASSTGGYAEQFF --cdr3a CAVSANTGNYKYVF
```

ClutchBio part names follow `<p|f>TCR<clone id><0001…>`: `p` plasmid, `f` linear fragment (the CDR3 oligo), then one ascending
counter per clone over the parts and assemblies in sheet order. Clone 9686: `fTCR96860001` oligo, `pTCR96860002` TRBV vector,
`pTCR96860003` TRAV donor, `pTCR96860004` destination, `pTCR96860005`/`…06` Level 1/2 assemblies, `pTCR96860007` final TCR plasmid.
`--part-prefix` changes `TCR`; the clone id must be numeric (`--clone-id`, or a digits-only `--name`).

| `--route` | What it writes (under `--outdir`) | Use |
|---|---|---|
| `clutchbio` | `clutchbio/clone_<id>_clutchbio_inputs.csv` (Level-0 parts + Level 1/2/3 assemblies, same format as `docs/TCRAFT example Genie inputs - 20261117 inputs.csv`) and `clone_<id>_expected_products.fa` | ClutchBio builds the parts and assemblies (BbsI → BsmBI/BsaI → SapI). Parts have no enzyme sites or overhangs in the sequence; the overhangs are in the 5'/3' OH columns. Uses ClutchBio's GFP-PheS destination (`vectors/source/pMSCV_SapI_GFP-PheS_destination_ClutchBio.fa`). |
| `vector` | `vector_plan/clone_<id>_vector_plan_order_list.csv` (the Step-1 KanR and Step-2 CamR plasmids for this TCR, the pMSCV destination, the oligo and the two oligo-PCR primers), Gibson designs for both plasmids (`gibson_pKL*/`: gene fragment with homology arms + backbone primers) and SnapGene maps (`snapgene/`: inputs and expected Step-1/2/3 products) | our own vector plan: hierarchical Golden Gate on cloning vectors that we hold |
| `fragments` | `fragments/clone_<id>_fragments_to_order.csv` + SnapGene maps | no cloning vectors: oligo, Step-1 fragment, Step-2 fragment and the destination only |

- The ClutchBio route reproduces the ClutchBio example exactly for the CDR3 oligo, TRBV-vector and destination parts; the
  TRAV donor part differs only by the `RAKR` block. The TRBV vector part is built the way the example is: TRAC remainder +
  SapI, a 6-nt pad, the native Cam backbone with 2 nt trimmed from each end, a 6-nt pad, then SapI + TRBV.
- Every route finishes with an in-silico check of the final protein (both CDR3s, `RAKR-GSG-P2A` junction, Cys constants,
  no LVL, no SapI left). The `fragments` route also checks real-enzyme sticky ends at every step.
- The oligo must be **PCR-amplified to double-stranded DNA** (primers `ACGCCAGATCCG` / `ACGGTCTGAGTCG`, from the oligo's
  flanks) before Step 1, because BbsI only cuts double-stranded DNA.

### Feature table for ClutchBio auto-annotation

`references/mouse/clutchbio_features/TCRAFT_mouse_library_features.csv` (and `.tsv`; columns `Name, Sequence, Type, Notes`, Type
always `misc`) lists the **TRBV and TRAV nucleotide sequences** (22 TRBV and 85 TRAV blocks covering 89 names; names with identical
sequence share a row), each from the leader ATG to the Cys104 codon. Upload it to ClutchBio so the V genes of assembled plasmids are
annotated. Each block comes from the pipeline's own tables (`TRBV_TRAC_OH_frags.csv`, `TRBC_TRAV_OH_frags.csv`), is checked by
translation, and was verified to occur exactly once in the assembled final plasmid of a pool A clone (9686) and a pool B clone
(15276). Rebuild with `TCRAFT/clutchbio_features.py` (`library_features()` / `write()`).

J segments, CDR3s and constants are deliberately not annotated: J and CDR3 DNA is re-synthesized per TCR with random synonymous
codons, so there is no fixed sequence to match.

## Reference tables (`TCRAFT/references/mouse/`)

The pipeline reads only this folder. The human tables in `TCRAFT/references/` are kept for provenance and are not used.
The files below mirror the human files one-to-one (same schemas):

`TRBV_TRAC_OHset.csv`, `TRBC_TRAV_OHset.csv` (overhang pairs + pool), `TRBV_TRAC_OH_frags.csv`,
`TRBC_TRAV_OH_frags.csv` (oligo-side/vector-side fragments), `TRBV_vector_inserts.csv`, `TRAV_vector_inserts.csv`
(gene blocks), `TRJ_seqs.csv`, `TRAC_protein.txt`, `TRBC1_protein.txt`, `TRAC_nt_conserved.txt`, `RAKR_GSG_P2A.txt`,
`Oligo_Components.json`, `mouse_codon_usage.json`; plus the mouse-specific `V_reference_aa.csv`,
`mouse_V_consensus.csv`, `mouse_J_from_data.csv`, `overhang_sets.json` and `mouse_constants_cys_nt.fa`.
Annotated protein GenBank files of the constant regions (for viewing in SnapGene; not read by the pipeline) are in
`imgt_genes_aa/*.gb`, built by `scripts/build_constant_genbanks.py`: `IMGT_TRAC_aa`, `IMGT_TRAC_Cys_aa` (T48C, the form used),
`IMGT_TRAC_LVL-Cys_aa`, `IMGT_TRAC_LVL_aa` (LVL only; derived), `IMGT_TRBC1_aa`, `IMGT_TRBC1_Cys_aa` (S57C, the form used).
Mutations are annotated with positions counted from the J/C split-codon residue as 1.
The pipeline's actual **nucleotide** constants are in `imgt_genes_nt/`: `IMGT_TRAC_Cys_nt.fa/.gb` and `IMGT_TRBC1_Cys_nt.fa/.gb`
(identical to `mouse_constants_cys_nt.fa`, which the table builders read) plus the native `IMGT_TRAC_nt.gb` / `IMGT_TRBC1_nt.gb`
for comparison. The Cys codons are `ACT`→`TGC` (TRAC T48C) and `AGC`→`TGC` (TRBC1 S57C); each of the three synonymous changes per
constant is annotated with the BsaI/EcoRV/EcoRI site it removes. The first 30 nt of each constant are further re-coded per V
gene in the library tables to carry that gene's overhang. `LVL` nucleotide versions were not built (not used). LVL exists only for TRAC (it is a TCRα
transmembrane design). (`imgt_genes_*` and `mouse_J_FR4.csv` are inputs to the build scripts. `cellranger_genes*`, `mm_*_HDR_sequences.fa`,
`tcr_antibodies/`, the zip files and the human tables in `TCRAFT/references/` are leftovers from the HDR work / human
provenance and are not read by the pipeline. `P2A.txt` is the original human GSG-P2A, superseded by `RAKR_GSG_P2A.txt`.)

## Cloning vectors (`TCRAFT/references/mouse/vectors/`)

Complete plasmid sequences for **our own vector plan** (whole-plasmid synthesis, or Gibson from the two backbone blocks; see
`design_clone.py --route vector`). ClutchBio's part-based route is described under *Designing a single clone*:

| Step | Plasmids | Backbone / marker | Insert |
|---|---|---|---|
| 1 | `Step1_TRBV_plasmids.csv` (22) | Kan + pUC ori (1,763 bp from the ClutchBio plasmid **pKL0015**) | `GCTCTTC·a·ATG-TRBV…OH` – BbsI stuffer – `OH…TRAC…TGA·a·GAAGAGC` |
| 2 | `Step2_TRAV_plasmids.csv` (85 unique, 89 gene rows) | Cam + pUC ori (1,642 bp: cat + ori from the ClutchBio plasmid **pKL0010**, kept native, so it retains one harmless EcoRV site) | pool-specific flank – `OH…TRBC1-RAKR-GSG-P2A-TRAV…OH` – flank |
| 3 | `pMSCV_destination_SapI.fa/.gb` | pMSCV (AmpR) | `…GCCGCCACC·ATG·a·GAAGAGC`–[J23119-RBS-GFP dropout]–`GCTCTTC·a·TGA·GGAATT…` |

- **Plasmid names** (matching the ClutchBio naming) run `pKL0016`–`pKL0123`: Step 1 = pKL0016–pKL0037 (TRBV1 is pKL0016),
  Step 2 = pKL0038–pKL0122 (85 unique donors), destination = pKL0123; `pKL0015` is the KanR source plasmid. Numbers follow
  natural gene order. **`vectors/plasmid_order_list.csv` is the file to order from**: one row per unique plasmid with
  `Client Name`, `Description` (everything in the vector), `Construct map` (5'->3' element map with overhangs, e.g.
  `SapI-[ATG]TRBV1[GACA]-BbsI-BsmBI-BsaI-EcoRV-BsaI-BsmBI-BbsI-[GGTT]TRAC-[TGA]SapI`), `Type` (circular), `Sequence`, length,
  step and genes. The two Step CSVs carry the same `Construct map` column.
- Markers: Step 1 recipient = Kan, Step 2 donors = Cam, Step 3 destination = Amp, so each step's carry-over is counter-selected.
- Step 3 uses SapI with **ATG / TGA** as the 3-nt overhangs; the destination keeps its Kozak (`GCCGCCACC`) and the
  downstream IRES-CD8 marker. GFP-dropout colonies (green) are unrecombined vector.
- The destination differs from the supplied `pMSCV_TCR` vector by (i) removal of the SapI site in the pUC origin
  (`GCTCTTCC`→`GCTCTTTC`, as Gaglione *et al.* did by mutagenesis; **confirm copy number**) and (ii) replacement of the
  existing TCR ORF with the dropout. Grow LTR-containing plasmids in a recombination-deficient strain.
- GenBank maps are in `vectors/gb/`; `vector_QC.csv` lists restriction-site counts per plasmid; `vectors/source/` holds the
  supplied source plasmids.
- The E. coli promoter/RBS of the GFP dropout (BBa_J23119, BBa_B0034) were typed from standard parts, not from a supplied
  sequence: verify by sequencing.

### sgRNAs: keeping the guides off our constructs

The knock-out/knock-in guides you plan to use are listed in `references/mouse/sgrna/selected.txt` (Design IDs from the catalog
`sgrna_trac_trbc.csv`, or 20-nt sequences; `--sgrna` on any script overrides it). They drive two things:

- **PAM edit (`build_mouse_constants.py`).** If a selected guide recognises the TRAC or TRBC1 constant, one synonymous codon change
  breaks its PAM (new PAM neither NGG nor NAG; no screened site added; highest mouse codon usage; never in the first 10 codons,
  which carry the per-V-gene overhangs). Currently `CD.Cas9.FFVW8301.AB`: **TRBC1 Thr28 ACC>ACA** (PAM GGG>GTG). The edits are
  recorded in `mouse_constants_pam_edits.json`; `mouse_constants_cys_nt.fa` is the edited sequence the tables and plasmids use,
  `mouse_constants_cys_unedited_nt.fa` the same without it. Reference files with the edit annotated:
  `imgt_genes_nt/IMGT_TRBC1_PAMmut_nt` (native) and `IMGT_TRBC1_Cys_PAMmut_nt` (Cys). After changing the selection re-run the rebuild
  steps below (overhang sets do not change).
- **Check step (`scripts/check_sgrna.py`, and `design_clone.py` for each clone).** Scans constants, per-V-gene variants, V blocks,
  plasmids, oligos and a clone's outputs on both strands (<= 4 mismatches + NGG, <= 3 + NAG) and exits 1 on any ERROR (NGG with
  <= 2 mismatches, or a perfect NAG). 3-4 mismatch sites are WARNings (positions listed; `--strict` makes them errors). A selected
  guide that finds nothing in the genomic/cDNA control is also warned about. Intron-spanning guides (e.g. TRAC sgRNA1) are safe on
  our cDNA constant because the intronic half of the protospacer is absent.

```bash
uv run python TCRAFT/scripts/check_sgrna.py --oligos output/<run>/All_*_CDR3_oligos.csv   # whole library
uv run python TCRAFT/scripts/design_clone.py ... --sgrna CD.Cas9.FFVW8301.AB                 # one clone (default: selected.txt)
```

### Rebuilding the tables

Run in this order (`clonotypes.csv` is the paired clonotype table):

```bash
uv run python TCRAFT/scripts/build_v_consensus.py clonotypes.csv     # per-gene V consensus (+ IMGT comparison)
uv run python TCRAFT/scripts/build_j_from_data.py clonotypes.csv     # J segments + TRAJ junction residue
uv run python TCRAFT/scripts/build_mouse_constants.py                # Cys constants, domesticated, checked vs IMGT, PAM-edited for the selected sgRNAs
uv run python TCRAFT/scripts/design_overhangs.py                     # overhang-set search → overhang_sets.json
uv run python TCRAFT/scripts/build_mouse_tables.py                   # all CSV/TXT tables above
uv run python TCRAFT/scripts/build_mouse_vectors.py                  # complete plasmids, destination vector, GenBank maps
```

`TCRAFT/overhang_tools.py` holds the fidelity scoring (NEB tables in `references/neb_tables/`), the Metropolis
search and the synonymous-recoding/site-removal helpers. Overhang windows copy the human ranges: the first 10 codons of
each constant and the last 33 nt (TRBV) / 21 nt (TRAV) of each V block.

## Validation so far

Full run on all **164,646** paired clones of HAM-07-007-012 (97% singletons; every clone, expanded or not):

- **Generate:** 164,646 / 164,646 valid oligos, 0 invalid. 296 (0.18%) are >300 bp (mean 262 bp; mean of the >300 bp
  group 304 bp). About 650 oligos needed resampling to clear a junction restriction site.
- **Validate (simulated assembly, all three steps on the real cloning plasmids):** 164,646 / 164,646 assembled through
  Step 1 (BbsI, Kan vectors), Step 2 (90,379 via BsmBI pool A, 74,267 via BsaI pool B, Cam donors) and Step 3 (SapI into
  the pMSCV destination) to the intended protein, with no stray restriction sites and no SapI left in the final plasmid;
  0 failures. Final pMSCV-TCR plasmids average 7,338 bp. (Run time 232 s; re-run after adding the RAKR linker and
  switching the Cam backbone to its native sequence.)
- **Independent check against the source data:** the translated V+CDR3+J of each assembled TCR was compared with that
  clone's own `sequence_aa` in the input file (164,086 unique TCRs): identical for **99.69% of β chains and 98.31% of
  α chains**. The differences are mostly single residues where a clone deviates from its gene's consensus. This
  check is what exposed the J-gene-specific TRAJ/TRAC residue and two wrong J-table rows during development. (It was run
  before the RAKR linker was added; it compares V+CDR3+J only, which the linker does not change, and was not repeated.)

**No wet-lab validation yet.**

## Known placeholders and limitations

- The Step-2 **pool flanks** (XhoI/NotI ends, BsaI/BsmBI sites, `TAAT`/`AAAC`/`GTCA`/`GGGT`) and the Step-1 **BbsI stuffer
  cassette** are still copied unchanged from the human design (they are inside our own vector-plan plasmids; the ClutchBio
  route does not use them). The plasmids themselves are untested; the GFP-dropout promoter/RBS (our destination) and the
  origin SapI point mutation need experimental confirmation.
- **ClutchBio route:** the TRBV vector part trims 2 nt from each end of the Cam backbone, as in ClutchBio's example; this is
  reproduced, not independently justified. The Step-1/Step-2 oligo and fragments are PCR/assembly products we have not
  yet built at the bench; clone 9686 is the first test.
- The `RAKR` furin site is included to match the supplied pMSCV TCR vector; Gaglione *et al.* did not use one (their human TRBC
  tail differs), and it is not required for expression, so it can be removed by editing `RAKR_GSG_P2A.txt` and rebuilding.
- Only genes seen in the source clonotype table are supported (10 further J genes in IMGT have no data and are omitted).
- Step-2 pool B (BsaI) designs were tested in silico only on one extra clone (clone 15276, TRAV14-3).
- Overhang fidelity numbers are model predictions.

## References

- **Constant-region cysteines (T48C in TRAC, S57C in TRBC; an extra interchain disulfide for preferential α/β pairing):**
  - Cohen CJ *et al.* Enhanced antitumor activity of T cells engineered to express T-cell receptors with a second disulfide
    bond. *Cancer Res* 2007;67(8):3898-3903 (`docs/mouse_constant_cysteine_mutation_locations.pdf`). Thr48 of the α chain and
    Ser57 of the β chain were replaced by cysteine.
  - Kuball J *et al.* Facilitating matched pairing and expression of TCR chains introduced into human T cells. *Blood*
    2007;109:2331-2338 (`docs/trbc_cys_mutation_mouse.pdf`). Residue 48 of Cα (Thr→Cys) and residue 57 of Cβ (Ser→Cys).
  - Both papers work in human T cells (human and murine constant domains); we apply the same two positions to the mouse
    constants, where the native residues are `DK`**T**`VLD` (TRAC) and `GV`**S**`TDP` (TRBC), as checked against the sequences.
- **LVL transmembrane mutation (not applied here):** Haga-Friedman A, Horovitz-Fried M, Cohen CJ. Incorporation of
  transmembrane hydrophobic mutations in the TCR enhance its surface expression and T cell functional avidity. *J Immunol*
  188(11):5538-5546 (2012) (`docs/lvl_mutation_tcr_expression.pdf`).
  - **The paper's definition:** three substitutions in the TM region of a *human* TCRα chain: Ser→Leu, Gly→Val, Phe→Leu
    (wt `LSVIGF` → `LLVIVL`, Fig. 1A). It is defined for α only; the β-chain TM mutants lost function.
  - **Mapped to mouse TRAC:** S112L and G115V. The third (Phe→Leu, residue 116) needs no change because mouse already has
    Leu there. This is what `IMGT_TRAC_LVL-Cys_aa.fa` and the `.gb` records contain, so our LVL reference matches the paper
    (`build_constant_genbanks.py` asserts the mapping).
  - **Not the paper's mutations:** the supplied pMSCV TCR vector has `NLLVIVLRILL`, which adds **M114I** (mouse M, human I).
    That reproduces the paper's *resulting* human α-LVL TM sequence rather than its three substitutions.
  - Our constants keep the native TM tails (LVL is not applied).
- TCRAFT method: Gaglione *et al.* *Immunity* 2026 (`docs/gaglione_et_al.pdf`).

## Version
1.1.0+mouse (human TCRAFT 1.1.0 → mouse implementation)

## Authors
Mouse implementation: Hunter Martinez. Original TCRAFT software: [Rachit Mukkamala](mailto:rsmukk@mit.edu).
