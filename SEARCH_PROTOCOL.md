# Searching the raw files for microbial and viral peptides

This removes the limitation that the 2022 search could only find MMTV p14, because p14 was
the only non-host sequence in the database. It needs the raw files and a search engine; it
cannot be run from the PeptidoMatrix databases alone.

## What is in `peptidomatrix_addon.fasta`

| Part | Entries | Header prefix |
|---|---|---|
| 23 cancer-associated bacterial species, 53 reference proteomes | 193,797 | `BACT\|<species>\|<accession>` |
| 20 oncogenic virus types, 54 proteomes | 512 | `VIR\|<type>\|<accession>` |
| MMTV Env signal peptide p14 (residues 1–98 of P10259) | 1 | `VIR\|MMTV\|p14` |
| **Entrapment control**: *Methanocaldococcus jannaschii* (UP000000805), a deep-sea archaeon that cannot be present in a mouse cell culture | 1,786 | `ENTRAP\|...` |

80 MB, UniProt release 2026_04. It holds **no host sequences**: add your own mouse (or human)
FASTA and the contaminant file alongside it.

## Why an entrapment proteome

Adding ~196,000 microbial proteins to a host search roughly doubles the search space, and a
1% peptide FDR computed over the whole space does not bound the error rate *within the small
microbial part*. A reviewer will ask how many microbial identifications are false.

The archaeon answers that directly. Nothing from it can really be in the sample, so every
peptide assigned to it is a false positive. If the search reports *E* entrapment peptides
from a database of *N*<sub>E</sub> entrapment proteins, the expected number of false microbial
peptides is about *E* × (*N*<sub>bact+vir</sub> / *N*<sub>E</sub>). Report that number next to
any microbial claim.

## Two-stage search (recommended)

A single combined search dilutes the host identifications and inflates the microbial FDR.

1. **Stage 1 — host only.** Mouse (or human) + contaminants + p14. This is the 2022 search;
   its results are already in `combined\txt`. Export the unassigned MS/MS spectra.
2. **Stage 2 — unassigned spectra only**, against host + `peptidomatrix_addon.fasta` +
   contaminants. Far fewer spectra, so the microbial part is no longer swamped.
3. **Filter the stage-2 hits with PeptidoMatrix**: keep only peptides that the databases call
   absent from the host (`n_human = 0`, and no hit in the mouse database):

   ```
   python peptidomatrix.py batch stage2_peptides.txt -o stage2_checked.csv
   ```
   Keep rows where `organisms` names only bacteria or viruses and `in_human` is False.

## Acceptance rule for calling an organism present

All four must hold, or the organism is not reported:

1. ≥ 2 distinct peptides that are absent from the host, from ≥ 2 different proteins.
2. Each peptide seen in ≥ 2 of the 3 replicates of a condition.
3. Peptide-level q ≤ 0.01 in stage 2.
4. The expected false count from the entrapment proteome is < 1 for that many peptides.

Rule 1 is the reason MMTV p14 must stay a separate claim: it rests on one peptide
(TSQTPQTSLTLFLALLSVLGPPPVTG, 9 MS/MS spectra).

**The 2022 search could not have found more.** The `P14-Ori` entry did not hold the full
98-residue p14. Its recorded molecular weight, 4.5152 kDa, matches Env residues 57–98 (42
residues) to 0.03 Da, and its description line carried a separate 56-residue string covering
residues 1–56. Only two tryptic peptides can come out of residues 57–98:

| Peptide | Env | 2022 result |
|---|---|---|
| WQHLQALISEAEEVLK | 57–72 | not identified |
| TSQTPQTSLTLFLALLSVLGPPPVTG | 73–98 | identified, 9 MS/MS spectra |

So one of the two possible peptides was found, not one of five. The other p14 peptides were
never in the database and their absence carries no information.

**Re-search the existing raw files first.** `p14_full.fasta` holds the complete 98-residue
sequence in two forms, and adding it to a repeat of the 2022 search costs nothing — the
cheapest way to move p14 from one peptide to several, with no new experiment.

The provenance of the first form is settled. The 56-residue string on the 2022 entry's
description line is identical, over all 56 residues, to the translation of cDNA clone 66B,
which this lab isolated from T-25-Adh cells and deposited as **GenBank AF043689**, and which
was later the template for the recombinant p14 antigen. Translated in full it gives a
98-residue p14 differing from P10259 (strain BR6) at six positions: K3N, D11G, R37K, P44R,
V49D, P50L. Clones 66A (AF043688) and 66C (AF043690) differ from 66B at positions 30 and 37.

So the 2022 entry held the right p14 for these cells; residues 1–56 were simply stranded on
the description line while only 57–98 went into the sequence field, which is what a line-break
error when assembling a FASTA looks like.

Two tryptic peptides of clone 66B, MPNHQSGSPTGSSDLLLSGK (1–20) and MNLDLIK (46–52), differ
from BR6, and PeptidoMatrix reports both as absent from all 109 proteomes it indexes. **That
is true of the reference proteomes and false of UniProt.** Querying Unipept returns, for both,
the TrEMBL entries **O70312, O70314 and Q62366** ("Truncated env", *Mus musculus*, taxon
10090) — UniProt's translations of AF043688, AF043689 and AF043690. O70314's first 98 residues
are exactly clone 66B.

None of the three is in any database built here, **including the 228,903-entry full mouse
reference proteome**: UniProt holds them but excludes these viral sequences from the mouse
reference proteome. A reference proteome is not UniProt, and an index built from reference
proteomes has a blind spot that an index over all of UniProt does not.

All three are now in `p14_full.fasta`. Add them to any repeat of the search. Read a
PeptidoMatrix "absent" as *absent from the 109 proteomes in the manifest*, never as absent
from UniProt.

## Settings to keep from the 2022 run

Trypsin/P, up to 2 missed cleavages, fixed carbamidomethyl (C), variable oxidation (M) and
N-terminal acetylation, PSM and protein FDR 1%, minimum peptide length 7. Raise the minimum
to 9 for the microbial part: short peptides are far more likely to be shared with the host
(at length 7 a median 3.3% of bacterial k-mers are still found in human; at length 8, 0.4%).

## How much is detectable

`detectability_in_host.csv` gives, per organism, how many of its tryptic peptides are absent
from the human and mouse proteomes. The file's `pct_host_free` column was computed over a
7–40 residue window, which counts every 7-residue peptide as a failure because a 7-mer cannot
contain an 8-mer at all; on that basis it reads 85.5–94.9%. Restricted to the window where an
8-mer can exist, 8–40 residues, the figure is **98.9–100%** (median 99.9% for bacteria, 100%
for viruses); peptides of exactly 7 residues are 4.7–14.5% of the wider window. For every one
of the 43 organisms more than 99.8% of its proteins carry at least one host-free peptide.
Failure to detect an organism is therefore a question of abundance and search depth, not of
database ambiguity.

## A caution on comparing across UniProt releases

Compare peptide-to-protein assignments by **UniProt accession, not gene symbol**. Against the
full mouse proteome, PeptidoMatrix (release 2026_04) agrees with the 2022 MaxQuant search on
99.36% of assignments by accession but only 95.0% by gene symbol — and 2,733 of the 2,782
symbol-level differences are the same protein under a renamed symbol (Sept6 → SEPTIN6,
Gcn1l1 → GCN1, Phb → PHB1, Hist2h2ab → H2AC21). The symbols moved between releases; the
assignments did not.
