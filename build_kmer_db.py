#!/usr/bin/env python3
"""
build_kmer_db.py - k-mer (peptide) uniqueness databases for human, mouse,
cancer-associated bacteria and oncogenic viruses, from UniProt.

Usage:
    python build_kmer_db.py manifest.csv OUTDIR [--kmin 4] [--kmax 8]

manifest.csv columns: group, organism, upid, filter, strain, fasta
  group    : human | mouse | bacteria | viruses (one SQLite file per group)
  organism : the counting unit for "n_in_organism" (a species / virus type)
  upid     : UniProt proteome ID
  filter   : extra UniProt query (e.g. "reviewed:true"), may be empty
  fasta    : local FASTA path (downloaded with download_fasta() if missing)

Definitions
  k-mer        : every overlapping window of length k (not tryptic peptides);
                 windows with non-standard residues (X, U, B, Z, O, J) skipped.
  unit         : human/mouse -> gene (GN=, else accession), so isoforms and
                 duplicate entries of one gene are not counted twice;
                 bacteria/viruses -> protein entry within one proteome.
  n_in_organism: number of units containing the k-mer in that organism.
                 For organisms with several reference proteomes (strains,
                 isolates, genotypes) = the MAXIMUM over proteomes, so the same
                 ortholog in 9 E. coli strains counts once, not 9 times.
  n_strains    : number of that organism's proteomes containing the k-mer.
  n_combined   : sum of n_in_organism over ALL organisms in the manifest.
  n_human      : n_in_organism in human (0 = absent from the human proteome).
  unique       : n == 1 ; semi-unique : 2 <= n <= 5 (as in the 2022 project).

Output per group: <group>.sqlite with tables
  organisms(org_id, organism, n_proteomes)
  proteins(pid, accession, entry_name, gene, org_id, upid, sequence)
  kmer_stats(k, kmer, org_id, n_in_organism, n_strains, n_combined, n_human)
     PRIMARY KEY (k, kmer, org_id)
Positions are not stored: for a protein, slide over proteins.sequence; for a
peptide of any length, SELECT ... WHERE instr(sequence, :pep) > 0.
"""
import argparse, os, re, sqlite3, sys, time, urllib.parse, urllib.request
import numpy as np
import pandas as pd

AA = "ACDEFGHIKLMNPQRSTVWY"          # sorted -> numeric code order == alphabetical order
LUT = np.full(256, -1, dtype=np.int8)
for i, a in enumerate(AA):
    LUT[ord(a)] = i
B = 20


def download_fasta(upid, flt, fn):
    q = f"proteome:{upid}" + (f" AND {flt}" if flt else "")
    u = "https://rest.uniprot.org/uniprotkb/stream?" + urllib.parse.urlencode({"query": q, "format": "fasta"})
    os.makedirs(os.path.dirname(fn) or ".", exist_ok=True)
    for attempt in range(3):
        try:
            d = urllib.request.urlopen(u, timeout=300)
            data = d.read()
            with open(fn, "wb") as f:
                f.write(data)
            with open(fn + ".rel", "w") as f:
                f.write(str(d.headers.get("X-UniProt-Release")))
            return
        except Exception as e:  # network hiccup
            print("retry", upid, e, file=sys.stderr)
            time.sleep(5)
    raise RuntimeError(f"download failed: {upid}")


def parse_fasta(fn):
    recs, hdr, seq = [], None, []
    with open(fn) as f:
        for line in f:
            if line.startswith(">"):
                if hdr is not None:
                    recs.append((hdr, "".join(seq)))
                hdr, seq = line[1:].strip(), []
            else:
                seq.append(line.strip())
    if hdr is not None:
        recs.append((hdr, "".join(seq)))
    out = []
    for h, s in recs:
        p = h.split("|")
        acc = p[1] if len(p) > 2 else h.split()[0]
        entry = p[2].split()[0] if len(p) > 2 else ""
        m = re.search(r" GN=(\S+)", h)
        out.append((acc, entry, m.group(1) if m else "", s.upper()))
    return out


def proteome_kmer_counts(seqs, units, k):
    """seqs: list of str; units: int array (one per seq).
    Returns (codes, counts): distinct k-mer codes (sorted) and the number of distinct units containing each."""
    if not seqs:
        return np.empty(0, np.int64), np.empty(0, np.int32)
    joined = "\x00".join(seqs) + "\x00"
    enc = LUT[np.frombuffer(joined.encode("ascii", "replace"), dtype=np.uint8)]
    lens = np.fromiter((len(s) + 1 for s in seqs), dtype=np.int64, count=len(seqs))
    unit_pos = np.repeat(np.asarray(units, dtype=np.int64), lens)
    n = enc.size - k + 1
    if n <= 0:
        return np.empty(0, np.int64), np.empty(0, np.int32)
    bad = (enc < 0).astype(np.int32)
    cbad = np.concatenate([[0], np.cumsum(bad)])
    valid = (cbad[k:k + n] - cbad[:n]) == 0
    e = enc.astype(np.int64)
    code = np.zeros(n, dtype=np.int64)
    for j in range(k):
        code = code * B + np.where(e[j:j + n] < 0, 0, e[j:j + n])
    code, u = code[valid], unit_pos[:n][valid]
    key = np.unique(code * (1 << 22) + u)         # distinct (k-mer, unit) pairs; units < 4.2M
    codes, counts = np.unique(key >> 22, return_counts=True)
    return codes, counts.astype(np.int32)


def proteome_kmer_counts_chunked(seqs, units, k, max_res=8_000_000):
    """Same result as proteome_kmer_counts, in batches cut at unit boundaries so a unit is never split."""
    order = np.argsort(np.asarray(units), kind="stable")
    seqs = [seqs[i] for i in order]
    units = np.asarray(units)[order]
    parts, start, used = [], 0, 0
    for i in range(len(seqs) + 1):
        if i == len(seqs) or (used > max_res and units[i] != units[i - 1]):
            parts.append(proteome_kmer_counts(seqs[start:i], units[start:i], k))
            start, used = i, 0
        if i < len(seqs):
            used += len(seqs[i]) + 1
    if len(parts) == 1:
        return parts[0]
    codes = np.concatenate([p[0] for p in parts])
    cnts = np.concatenate([p[1] for p in parts]).astype(np.int64)
    o = np.argsort(codes, kind="stable")
    codes, cnts = codes[o], cnts[o]
    st = np.flatnonzero(np.r_[True, codes[1:] != codes[:-1]])
    return codes[st], np.add.reduceat(cnts, st).astype(np.int32)


def merge_max(parts):
    """parts: list of (codes, counts) per proteome -> (codes, max count, n proteomes)."""
    if len(parts) == 1:
        c, n = parts[0]
        return c, n, np.ones_like(n)
    codes = np.concatenate([p[0] for p in parts])
    cnts = np.concatenate([p[1] for p in parts])
    o = np.argsort(codes, kind="stable")
    codes, cnts = codes[o], cnts[o]
    starts = np.flatnonzero(np.r_[True, codes[1:] != codes[:-1]])
    return codes[starts], np.maximum.reduceat(cnts, starts), np.diff(np.r_[starts, codes.size]).astype(np.int32)


def decode(codes, k):
    out = np.empty((codes.size, k), dtype="S1")
    letters = np.frombuffer(AA.encode(), dtype="S1")
    c = codes.copy()
    for j in range(k - 1, -1, -1):
        out[:, j] = letters[c % B]
        c //= B
    return out.view(f"S{k}").ravel().astype(str)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest")
    ap.add_argument("outdir")
    ap.add_argument("--kmin", type=int, default=4)
    ap.add_argument("--kmax", type=int, default=8)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    man = pd.read_csv(a.manifest, keep_default_na=False)

    # ---- load sequences ----
    orgs = man[["group", "organism"]].drop_duplicates().reset_index(drop=True)
    orgs["org_id"] = np.arange(len(orgs))
    oid = {(r.group, r.organism): r.org_id for r in orgs.itertuples()}
    prot_rows, proteomes = [], []   # proteomes: (org_id, upid, seqs, units)
    for r in man.itertuples():
        if not os.path.exists(r.fasta) or os.path.getsize(r.fasta) == 0:
            download_fasta(r.upid, r.filter, r.fasta)
        recs = parse_fasta(r.fasta)
        o = oid[(r.group, r.organism)]
        if r.group in ("human", "mouse"):
            keys = [g if g else acc for acc, _, g, _ in recs]
        else:
            keys = [acc for acc, _, _, _ in recs]
        kid = {kk: i for i, kk in enumerate(dict.fromkeys(keys))}
        proteomes.append((o, r.upid, [s for *_, s in recs], np.array([kid[kk] for kk in keys])))
        prot_rows += [(acc, ent, g, o, r.upid, s) for acc, ent, g, s in recs]
    orgs["n_proteomes"] = [sum(1 for p in proteomes if p[0] == i) for i in orgs.org_id]
    human_ids = set(orgs.org_id[orgs.group == "human"])

    # ---- open databases ----
    dbs = {}
    for g in orgs.group.unique():
        fn = os.path.join(a.outdir, f"{g}.sqlite")
        if os.path.exists(fn):
            os.remove(fn)
        con = sqlite3.connect(fn)
        con.executescript("""
            PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF;
            CREATE TABLE organisms(org_id INTEGER PRIMARY KEY, organism TEXT, n_proteomes INTEGER);
            CREATE TABLE proteins(pid INTEGER PRIMARY KEY, accession TEXT, entry_name TEXT, gene TEXT,
                                  org_id INTEGER, upid TEXT, sequence TEXT);
            CREATE TABLE kmer_stats(k INTEGER, kmer TEXT, org_id INTEGER, n_in_organism INTEGER,
                                    n_strains INTEGER, n_combined INTEGER, n_human INTEGER,
                                    PRIMARY KEY(k, kmer, org_id)) WITHOUT ROWID;
        """)
        sub = orgs[orgs.group == g]
        con.executemany("INSERT INTO organisms VALUES (?,?,?)",
                        [(int(r.org_id), r.organism, int(r.n_proteomes)) for r in sub.itertuples()])
        ids = set(sub.org_id)
        con.executemany("INSERT INTO proteins(accession,entry_name,gene,org_id,upid,sequence) VALUES (?,?,?,?,?,?)",
                        [p for p in prot_rows if p[3] in ids])
        con.execute("CREATE INDEX proteins_acc ON proteins(accession)")
        con.execute("CREATE INDEX proteins_gene ON proteins(gene)")
        con.commit()
        dbs[g] = con

    # ---- per k ----
    stats = []
    for k in range(a.kmin, a.kmax + 1):
        t0 = time.time()
        per_org = {}
        for o in orgs.org_id:
            parts = [proteome_kmer_counts_chunked(s, u, k) for (oo, _, s, u) in proteomes if oo == o]
            per_org[o] = merge_max(parts)
        allc = np.concatenate([per_org[o][0] for o in orgs.org_id])
        alln = np.concatenate([per_org[o][1] for o in orgs.org_id]).astype(np.int64)
        o_ = np.argsort(allc, kind="stable")
        allc, alln = allc[o_], alln[o_]
        st = np.flatnonzero(np.r_[True, allc[1:] != allc[:-1]])
        comb_codes, comb_n = allc[st], np.add.reduceat(alln, st)
        del allc, alln, o_
        hum = [per_org[o] for o in human_ids]
        for o in orgs.org_id:
            codes, n_org, n_str = per_org[o]
            n_comb = comb_n[np.searchsorted(comb_codes, codes)]
            if hum:
                hc, hn, _ = hum[0]
                idx = np.clip(np.searchsorted(hc, codes), 0, max(hc.size - 1, 0))
                n_h = np.where((hc.size > 0) & (hc[idx] == codes), hn[idx], 0) if hc.size else np.zeros_like(n_org)
            else:
                n_h = np.zeros_like(n_org)
            g = orgs.group[o]
            con = dbs[g]
            CH = 2_000_000
            for i in range(0, codes.size, CH):
                sl = slice(i, i + CH)
                km = decode(codes[sl], k)
                con.executemany("INSERT INTO kmer_stats VALUES (?,?,?,?,?,?,?)",
                                zip([k] * len(km), km, [int(o)] * len(km), n_org[sl].tolist(),
                                    n_str[sl].tolist(), n_comb[sl].tolist(), n_h[sl].tolist()))
            con.commit()
            npos = sum(max(len(x) - k + 1, 0) for (oo, _, ss, _) in proteomes if oo == o for x in ss)
            stats.append(dict(group=g, organism=orgs.organism[o], k=k, windows=npos, distinct_kmers=int(codes.size),
                              unique_in_organism=int((n_org == 1).sum()),
                              upto5_in_organism=int((n_org <= 5).sum()),
                              unique_combined=int((n_comb == 1).sum()),
                              upto5_combined=int((n_comb <= 5).sum()),
                              absent_from_human=int((n_h == 0).sum()),
                              over500_in_organism=int((n_org > 500).sum())))
        print(f"k={k} done in {time.time() - t0:.0f}s", flush=True)
    for con in dbs.values():
        con.close()
    s = pd.DataFrame(stats)
    for c in ("unique_in_organism", "upto5_in_organism", "unique_combined", "upto5_combined", "absent_from_human"):
        s["pct_" + c] = (100 * s[c] / s.distinct_kmers).round(1)
    s.to_csv(os.path.join(a.outdir, "uniqueness_table.csv"), index=False)
    return s


if __name__ == "__main__":
    main()
