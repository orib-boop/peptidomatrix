# PeptidoMatrix k-mer databases (UniProt release 2026_04)

Built by `build_kmer_db.py` from the proteomes listed in `manifest.csv`.

## Files
| File | Content |
|---|---|
| `human.sqlite` | Human, Swiss-Prot canonical (20,414 proteins), UP000005640 |
| `mouse.sqlite` | Mouse, Swiss-Prot canonical (17,279 proteins), UP000000589 |
| `bacteria.sqlite` | 23 cancer-associated species, 53 reference proteomes (193,797 proteins) |
| `viruses.sqlite` | Oncogenic viruses: HPV 16/18/31/33/35/39/45/51/52/56/58/59, HBV (human genotypes), HCV (12 genotypes), EBV, KSHV, HTLV-1, HIV-1, MCPyV, MMTV |
| `manifest.csv` | Every proteome used: UP ID, strain, UniProt release, number of proteins |
| `uniqueness_table.csv` | Per organism and k: distinct k-mers, % unique / ≤5 in organism, in the combined database, % absent from human |
| `uniqueness_by_k.png` | Figure of the table |

The SQLite files are zipped (`*_sqlite.zip`). The bacteria archive is split into parts; join them on Windows with
`copy /b bacteria_sqlite.zip.part0 + bacteria_sqlite.zip.part1 bacteria_sqlite.zip`
(list all parts in order), then unzip.

## Definitions
* **k-mer**: every overlapping window of length k = 4–8 (not tryptic peptides). Windows with X/U/B/Z/O/J are skipped.
* **n_in_organism**: number of genes (human, mouse) or proteins (microbes) that contain the k-mer. For species/viruses with several proteomes (strains, genotypes) it is the maximum over proteomes, so one ortholog in 9 *E. coli* strains counts once.
* **n_strains**: how many of the organism's proteomes contain it.
* **n_combined**: sum of n_in_organism over all organisms in all four databases.
* **n_human**: n_in_organism in human (0 = not in the human proteome; useful for detecting microbial peptides in human samples).
* unique = 1, semi-unique = 2–5.

## Tables
```
organisms(org_id, organism, n_proteomes)
proteins(pid, accession, entry_name, gene, org_id, upid, sequence)
kmer_stats(k, kmer, org_id, n_in_organism, n_strains, n_combined, n_human)  -- PRIMARY KEY (k, kmer, org_id)
```
Positions are not stored (they would make the bacteria file ~10 GB); compute them from `proteins.sequence`.

## Example queries
```sql
-- how unique is a pentamer?
SELECT * FROM kmer_stats WHERE k=5 AND kmer='SEYRH';
-- which proteins contain a peptide of any length, and where (1-based)?
SELECT accession, gene, instr(sequence,'SEYRHYCY') AS pos FROM proteins WHERE instr(sequence,'SEYRHYCY')>0;
-- 8-mers of a viral protein that are unique overall and absent from human
SELECT ks.kmer FROM kmer_stats ks WHERE k=8 AND n_combined=1 AND n_human=0 AND org_id=(SELECT org_id FROM organisms WHERE organism='HPV16');
```

## Two mouse databases
| File | Proteins | Use |
|---|---|---|
| `mouse.sqlite` | 17,279 (Swiss-Prot canonical) | Epitope and antibody design: reviewed, experimentally supported proteins only, so "unique" is not lost to predicted entries. |
| `mouse_full.sqlite` | 228,903 (UP000000589 incl. isoforms and TrEMBL, 22,336 genes) | Mass spectrometry: matches the kind of database a search engine uses, so almost every identified peptide finds its protein. |

Both count by **gene**, so isoforms and duplicate entries of one gene count once. Put either (or both) in `db\`; the engine loads whatever `*.sqlite` files it finds there. To use a specific set: `--groups human,mouse_full,bacteria,viruses`.

With the full database, 55,502 of the 55,504 peptides of the 2022 MS run can be assigned, against 53,925 with Swiss-Prot, and the assignment matches MaxQuant for 99.36% of them (99.56% with Swiss-Prot, where 1,579 peptides could not be assigned at all). Uniqueness drops as the price: 91.3% of mouse 7-mers occur in one gene, against 94.3% with Swiss-Prot.

**Compare assignments by UniProt accession, not by gene symbol.** By symbol the same comparison reads 95.0%, and 2,733 of the 2,782 differences are the same protein under a renamed symbol (Sept6 → SEPTIN6, Gcn1l1 → GCN1, Phb → PHB1, Hist2h2ab → H2AC21): the symbols moved between the release MaxQuant used in 2022 and release 2026_04, the assignments did not.

Note: `n_combined` in `human.sqlite`, `bacteria.sqlite` and `viruses.sqlite` was computed against the Swiss-Prot mouse. Counted against the full mouse proteome it falls by up to 2.8 percentage points. `n_in_organism`, `n_strains` and `n_human` do not change.

## Search engine: `peptidomatrix.py`
Unzip the four `.sqlite` files into `db\` next to the script, then:
```
pip install flask numpy
python peptidomatrix.py serve            # opens on http://127.0.0.1:5000
```
Four pages, as in the 2022 site, without Colab/ngrok:
* **Protein**: accession, gene or entry name (NPM1, P03126, Q8RGM7) or a raw sequence. Sequence coloured blue = covered by a unique k-mer, red = semi-unique (2–5); tables of unique and semi-unique k-mers (with the proteins that share them); for a raw sequence, the most likely protein (exact match, else a vote of its unique/semi-unique k-mers). k = 4–8; uniqueness counted within the organism or across all databases.
* **Peptide**: any length. Every protein that contains it, with position, and the uniqueness of its k-mers.
* **Trypsin**: virtual tryptic digest (0–2 missed cleavages). For each tryptic peptide, whether the whole peptide is unique; plus the unique k-mers that trypsin cuts through.
* **Batch file**: upload a list of peptides or MaxQuant `peptides.txt` (any table with a `Sequence` column; modifications such as `_(ac)…(ox)…_` are stripped) → CSV with, per peptide, the proteins, organisms, number of genes and class (unique / semi-unique / common / absent). ~10 s for 1,000–5,000 peptides against all four databases.
* Option **I = L** for MS data (mass spectrometry cannot tell isoleucine from leucine).

Command line (no Flask needed):
```
python peptidomatrix.py batch peptides.txt -o result.csv --groups human
python peptidomatrix.py peptide SEYRHYCY
python peptidomatrix.py trypsin P03126 --groups viruses
python peptidomatrix.py protein NPM1 --groups human --k 6
```
Choose the database that matches the sample: with `all`, a human peptide that is identical in the mouse ortholog counts as semi-unique (human + mouse).

## Rebuild / extend
Add rows to `manifest.csv` (group, organism, upid, filter, strain, fasta) and run
`python build_kmer_db.py manifest.csv OUTDIR --kmin 4 --kmax 8` from the folder that holds `manifest.csv` (Python 3 with numpy and pandas; the full set took ~6 min and under 1 GB of RAM here, plus ~4 GB of disk).
Missing FASTA files are downloaded from UniProt automatically into `fasta/`.

## Relation to UniProt Peptide Search and Unipept

Both answer "which UniProt entries contain this peptide". The differences that matter for this
work:

| | Unipept / UniProt Peptide Search | PeptidoMatrix |
|---|---|---|
| Indexed unit | tryptic peptides (2024 added missed cleavages, semi- and non-tryptic) | every overlapping k-mer, k = 4–8 |
| Returns | UniProt entries, taxonomic LCA, EC/GO/InterPro | per k-mer: count in organism, across strains, across the set, in human |
| Reference set | all of UniProt | a declared, versioned set of 109 proteomes, manifest shipped |
| Entries outside a reference proteome | reached (all of UniProt) | **missed** — see below |
| Sequence in neither | cannot be reached | any FASTA the user supplies |
| Size | 1.3 billion peptides, 1.875 TB, needs ≥ 60 GB RAM | under 1 GB, builds in ~6 min in under 1 GB RAM |

Unipept does things this does not — all of life, and functional annotation — and on one point
it is simply better. **A reference proteome is not UniProt.** We queried Unipept with six MMTV
p14 peptides. It returned hits for all six, including the TrEMBL entries O70312, O70314 and
Q62366 ("Truncated env", *Mus musculus*, from GenBank AF043688/89/90) that carry this lab's own
clone sequences. None of the three is in any database here, including the full mouse proteome,
because UniProt excludes these viral sequences from the mouse reference proteome. They are now
in `p14_full.fasta`.

**So read an "absent" from PeptidoMatrix as absent from the 109 proteomes in `manifest.csv`,
not as absent from UniProt.** What PeptidoMatrix adds is the complementary case: a sequence in
neither — a new assembly, an unpublished strain, a construct — plus k-mer-level uniqueness,
which a tryptic-peptide index cannot give at all (the pentamer epitope question).

References: Mesuere et al. 2016, doi:10.1093/bioinformatics/btw039 · Vande Moortele et al.
2025, doi:10.1021/acs.jproteome.4c00848 · UniProt Consortium 2025, doi:10.1093/nar/gkae1010
