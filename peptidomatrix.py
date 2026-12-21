#!/usr/bin/env python3
"""
peptidomatrix.py - search engine for the PeptidoMatrix k-mer databases
(human / mouse / bacteria / viruses .sqlite built by build_kmer_db.py).

Re-implements the 2022 search engine (Oriya Demlich's project) on the new
databases, without ngrok or Colab:

  1. Protein search   - accession / gene / entry name, or a raw sequence;
                        the sequence is coloured by k-mer uniqueness and the
                        most likely source protein is reported.
  2. Peptide search   - a peptide of ANY length: every protein that contains
                        it (exact match) and the uniqueness of its k-mers.
  3. Trypsin search   - virtual tryptic digest of a protein; for each peptide,
                        whether the whole peptide is unique and which of its
                        k-mers are.
  4. Batch            - a file of peptides (one per line, or MaxQuant
                        peptides.txt / any table with a "Sequence" column)
                        -> one CSV row per peptide with its proteins and class.

Usage
  python peptidomatrix.py serve  --db DBDIR [--port 5000] [--host 127.0.0.1]
  python peptidomatrix.py batch  --db DBDIR peptides.txt -o results.csv [--groups human,viruses] [--il]
  python peptidomatrix.py protein --db DBDIR NPM1 [--group human] [--k 5]
  python peptidomatrix.py peptide --db DBDIR SEYRHYCY

Requires Python 3.8+ and Flask (pip install flask) for `serve`; the other
commands need only the standard library.

Uniqueness classes (as in 2022): unique = 1, semi-unique = 2-5, common > 5.
Scope "organism" counts within the protein's own organism (n_in_organism);
scope "combined" counts across all four databases (n_combined).
"""
import argparse, bisect, csv, io, os, re, sqlite3, sys, time
from collections import defaultdict, Counter

GROUPS = ("human", "mouse", "bacteria", "viruses")
AA_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWYXUBZOJ]+$")
SEMI_MAX = 5


def clean_peptide(s):
    """Strip MaxQuant-style modifications and flanks: _(ac)PEPT(ox)IDE_ -> PEPTIDE; K.PEPTIDER.A -> PEPTIDER."""
    s = s.strip()
    if re.match(r"^[A-Z-]\.[A-Z]+\.[A-Z-]$", s):
        s = s.split(".")[1]
    s = re.sub(r"\(.*?\)|\[.*?\]", "", s)
    return re.sub(r"[^A-Za-z]", "", s).upper()


def classify(n):
    if n is None or n == 0:
        return "absent"
    if n == 1:
        return "unique"
    if n <= SEMI_MAX:
        return "semi-unique"
    return "common"


def tryptic_digest(seq, missed=0, min_len=6, max_len=40):
    """Cleave after K/R, not before P. Returns [(start0, peptide)]."""
    sites = [i + 1 for i in range(len(seq) - 1) if seq[i] in "KR" and seq[i + 1] != "P"]
    bounds = [0] + sites + [len(seq)]
    out = []
    for i in range(len(bounds) - 1):
        for m in range(missed + 1):
            j = i + 1 + m
            if j >= len(bounds):
                break
            p = seq[bounds[i]:bounds[j]]
            if min_len <= len(p) <= max_len:
                out.append((bounds[i], p))
    return out


class Group:
    """One database (human/mouse/bacteria/viruses): sequences held in memory for exact search."""

    def __init__(self, name, path):
        self.name = name
        self.con = sqlite3.connect(f"file:{path}?mode=ro", uri=True, check_same_thread=False)
        self.orgs = dict(self.con.execute("SELECT org_id, organism FROM organisms"))
        rows = self.con.execute("SELECT accession, entry_name, gene, org_id, upid, sequence FROM proteins ORDER BY pid").fetchall()
        self.acc = [r[0] for r in rows]
        self.entry = [r[1] for r in rows]
        self.gene = [r[2] for r in rows]
        self.org = [r[3] for r in rows]
        self.upid = [r[4] for r in rows]
        seqs = [r[5] for r in rows]
        self.seq = seqs
        self.offsets, pos = [], 0
        for s in seqs:
            self.offsets.append(pos)
            pos += len(s) + 1
        self.big = "\x00".join(seqs) + "\x00"
        self._big_il = None
        self.index = defaultdict(list)
        for i, (a, e, g) in enumerate(zip(self.acc, self.entry, self.gene)):
            for key in {a.upper(), (e or "").upper(), (g or "").upper()}:
                if key:
                    self.index[key].append(i)

    def big_il(self):
        if self._big_il is None:
            self._big_il = self.big.replace("I", "L")
        return self._big_il

    def unit(self, i):
        """Counting unit: the gene within its organism when known, else the accession.
        Isoforms and duplicate entries of one gene count once, and so does the same
        protein (e.g. MMTV env) present in several strain proteomes of one organism."""
        if self.gene[i]:
            return (self.org[i], self.gene[i].upper())
        return (self.org[i], self.acc[i])

    def may_contain(self, pep):
        """Prefilter with the k-mer index: False if a k-mer of the peptide is absent from this database."""
        k = min(len(pep), 8)
        if k < 4:
            return True
        probes = {pep[:k], pep[-k:], pep[(len(pep) - k) // 2:(len(pep) - k) // 2 + k]}
        for km in probes:
            if self.con.execute("SELECT 1 FROM kmer_stats WHERE k=? AND kmer=? LIMIT 1", (k, km)).fetchone() is None:
                return False
        return True

    def find(self, pep, il=False, limit=100000):
        """All exact occurrences: [(protein_index, pos1)]."""
        if not il and not self.may_contain(pep):
            return []
        hay = self.big_il() if il else self.big
        if il:
            pep = pep.replace("I", "L")
        out, start = [], 0
        while len(out) < limit:
            j = hay.find(pep, start)
            if j < 0:
                break
            i = bisect.bisect_right(self.offsets, j) - 1
            out.append((i, j - self.offsets[i] + 1))
            start = j + 1
        return out

    def find_many(self, peps, il=False, chunk=8_000_000):
        """Exact occurrences of many peptides in one vectorised pass (numpy).
        Anchors each peptide on its first min(len, 6) residues, then verifies the full match."""
        import numpy as np
        lut = np.full(256, 255, dtype=np.uint8)
        for c, a in enumerate("ACDEFGHIKLMNPQRSTVWY"):
            lut[ord(a)] = c
        if il:
            lut[ord("I")] = lut[ord("L")]
        hay = self.big_il() if il else self.big
        norm = (lambda p: p.replace("I", "L")) if il else (lambda p: p)
        res = {p: [] for p in peps}
        by_k = defaultdict(list)
        for p in peps:
            if len(p) >= 4 and all(lut[ord(c)] != 255 for c in p if ord(c) < 256):
                by_k[min(len(p), 6)].append(p)
            else:
                res[p] = self.find(p, il=il)
        raw = np.frombuffer(hay.encode("ascii", "replace"), dtype=np.uint8)
        for k, plist in by_k.items():
            anchors = defaultdict(list)
            for p in plist:
                code = 0
                for c in norm(p)[:k]:
                    code = code * 20 + int(lut[ord(c)])
                anchors[code].append(p)
            keys = np.array(sorted(anchors), dtype=np.int64)
            for s in range(0, raw.size, chunk):
                e8 = lut[raw[s:s + chunk + k - 1]].astype(np.int64)
                n = e8.size - k + 1
                if n <= 0:
                    break
                bad = (e8 == 255).astype(np.int32)
                cb = np.concatenate([[0], np.cumsum(bad)])
                code = np.zeros(n, dtype=np.int64)
                for j in range(k):
                    code = code * 20 + np.where(e8[j:j + n] == 255, 0, e8[j:j + n])
                idx = np.minimum(np.searchsorted(keys, code), keys.size - 1)
                ok = ((cb[k:k + n] - cb[:n]) == 0) & (keys[idx] == code)
                for off in np.flatnonzero(ok):
                    j = s + int(off)
                    for p in anchors[int(code[off])]:
                        if hay.startswith(norm(p), j):
                            i = bisect.bisect_right(self.offsets, j) - 1
                            res[p].append((i, j - self.offsets[i] + 1))
        return res

    def kmer_rows(self, k, kmers):
        """{kmer: {org_id: (n_in_organism, n_strains, n_combined, n_human)}}"""
        res = defaultdict(dict)
        kmers = list(set(kmers))
        for a in range(0, len(kmers), 500):
            chunk = kmers[a:a + 500]
            q = f"SELECT kmer, org_id, n_in_organism, n_strains, n_combined, n_human FROM kmer_stats WHERE k=? AND kmer IN ({','.join('?' * len(chunk))})"
            for km, o, n, ns, nc, nh in self.con.execute(q, [k] + chunk):
                res[km][o] = (n, ns, nc, nh)
        return res

    def describe(self, i):
        return dict(accession=self.acc[i], entry=self.entry[i], gene=self.gene[i],
                    organism=self.orgs[self.org[i]], db=self.name, length=len(self.seq[i]))


class PeptidoMatrix:
    def __init__(self, dbdir, groups=None):
        self.g = {}
        if groups is None:
            found = sorted(f[:-7] for f in os.listdir(dbdir) if f.endswith(".sqlite"))
            groups = [x for x in GROUPS if x in found] + [x for x in found if x not in GROUPS]
        for name in groups:
            p = os.path.join(dbdir, f"{name}.sqlite")
            if os.path.exists(p):
                t = time.time()
                self.g[name] = Group(name, p)
                print(f"loaded {name}: {len(self.g[name].acc):,} proteins ({time.time() - t:.1f}s)", file=sys.stderr)
        if not self.g:
            raise SystemExit(f"no .sqlite databases found in {dbdir}")

    def sel(self, groups):
        if not groups or groups == "all":
            return list(self.g)
        if isinstance(groups, str):
            groups = groups.split(",")
        return [x for x in groups if x in self.g]

    # ---------- k-mer statistics ----------
    def kmer_stats(self, k, kmers, groups):
        """Per k-mer: n_combined, n_human and per-organism counts, merged over the chosen databases."""
        out = {km: dict(n_combined=0, n_human=0, by_org={}) for km in kmers}
        for gname in self.g:  # n_combined / n_human are global: read them from any database that has the k-mer
            rows = self.g[gname].kmer_rows(k, kmers)
            for km, d in rows.items():
                for o, (n, ns, nc, nh) in d.items():
                    out[km]["n_combined"] = max(out[km]["n_combined"], nc)
                    out[km]["n_human"] = max(out[km]["n_human"], nh)
                    if gname in groups:
                        out[km]["by_org"][(gname, o)] = n
        return out

    def occurrences(self, pep, groups, il=False):
        hits = []
        for gname in self.sel(groups):
            g = self.g[gname]
            for i, pos in g.find(pep, il=il):
                hits.append((gname, i, pos))
        return hits

    def units(self, hits):
        return {(gname,) + self.g[gname].unit(i) for gname, i, _ in hits}

    # ---------- 1. protein ----------
    def resolve(self, query, groups):
        q = query.strip()
        found = []
        for gname in self.sel(groups):
            for i in self.g[gname].index.get(q.upper(), []):
                found.append((gname, i))
        if found:
            return found, None
        seq = re.sub(r"\s|\d", "", q).upper()
        if seq and AA_RE.match(seq):
            return [], seq
        return [], None

    def color(self, seq, k, groups, scope="organism", own=None):
        """Per-window classes and per-residue colours. own=(group, org_id) of a known protein."""
        wins = [(p, seq[p:p + k]) for p in range(len(seq) - k + 1)]
        stats = self.kmer_stats(k, [w for _, w in wins], self.sel(groups))
        win = []
        for p, w in wins:
            s = stats[w]
            if scope == "combined":
                n = s["n_combined"]
            elif own is not None:
                n = s["by_org"].get(own, 0)
            else:
                n = sum(s["by_org"].values())
            win.append(dict(pos=p + 1, kmer=w, n=n, n_combined=s["n_combined"], n_human=s["n_human"], cls=classify(n)))
        res = ["none"] * len(seq)
        for w in win:
            for j in range(w["pos"] - 1, w["pos"] - 1 + k):
                if w["cls"] == "unique":
                    res[j] = "unique"
                elif w["cls"] == "semi-unique" and res[j] != "unique":
                    res[j] = "semi"
        return win, res

    def guess(self, seq, k, groups, win):
        """Exact match of the whole sequence first; otherwise vote by unique/semi-unique k-mers (weight 1/n)."""
        exact = self.occurrences(seq, groups)
        if exact:
            return "exact", [(self.g[gn].describe(i), pos, 1.0) for gn, i, pos in exact[:20]]
        votes = Counter()
        for w in win:
            if w["cls"] in ("unique", "semi-unique"):
                for gn, i, _ in self.occurrences(w["kmer"], groups):
                    votes[(gn, i)] += 1.0 / max(w["n"], 1)
        tot = sum(1 for w in win if w["cls"] in ("unique", "semi-unique")) or 1
        return "k-mer vote", [(self.g[gn].describe(i), None, round(v / tot, 3)) for (gn, i), v in votes.most_common(10)]

    def protein_search(self, query, groups="all", k=5, scope="organism"):
        found, seq = self.resolve(query, groups)
        if found:
            gname, i = found[0]
            g = self.g[gname]
            seq, own, info = g.seq[i], (gname, g.org[i]), g.describe(i)
            others = [self.g[gn].describe(j) for gn, j in found[1:20]]
        elif seq and len(seq) >= k:
            own, info, others = None, None, []
        else:
            return dict(error=f"'{query}' is not an accession, gene, entry name or amino-acid sequence in the selected databases")
        win, res = self.color(seq, k, groups if own is None else [own[0]], scope, own)
        out = dict(query=query, seq=seq, k=k, scope=scope, protein=info, other_matches=others, windows=win, residues=res)
        out["unique"] = [w for w in win if w["cls"] == "unique"]
        semi = [w for w in win if w["cls"] == "semi-unique"]
        for w in semi:
            hits = self.occurrences(w["kmer"], "all" if scope == "combined" else (groups if own is None else [own[0]]))
            w["proteins"] = sorted({(self.g[gn].gene[i] or self.g[gn].acc[i]) + f" ({self.g[gn].orgs[self.g[gn].org[i]]})" for gn, i, _ in hits})[:12]
        out["semi"] = semi
        if own is None:
            out["guess_method"], out["guess"] = self.guess(seq, k, groups, win)
        return out

    # ---------- 2. peptide ----------
    def peptide_search(self, pep, groups="all", il=False, k=None):
        pep = clean_peptide(pep)
        if not pep:
            return dict(error="empty peptide")
        hits = self.occurrences(pep, groups, il)
        units = self.units(hits)
        rows = [dict(self.g[gn].describe(i), pos=pos) for gn, i, pos in hits[:500]]
        out = dict(peptide=pep, n_hits=len(hits), n_units=len(units), cls=classify(len(units)), hits=rows, il=il)
        if len(pep) >= 4:
            kk = k or min(len(pep), 8)
            kk = max(4, min(kk, 8, len(pep)))
            wins = [pep[p:p + kk] for p in range(len(pep) - kk + 1)]
            st = self.kmer_stats(kk, wins, self.sel(groups))
            out["k"] = kk
            out["windows"] = [dict(pos=p + 1, kmer=w, n_combined=st[w]["n_combined"], n_human=st[w]["n_human"],
                                   cls=classify(st[w]["n_combined"])) for p, w in enumerate(wins)]
        return out

    # ---------- 3. trypsin ----------
    def trypsin_search(self, query, groups="all", k=5, missed=0, min_len=6, scope="organism"):
        base = self.protein_search(query, groups, k, scope)
        if "error" in base:
            return base
        seq = base["seq"]
        wclass = {w["pos"]: w for w in base["windows"]}
        peps = []
        for start, p in tryptic_digest(seq, missed, min_len):
            hits = self.occurrences(p, groups if scope != "combined" else "all")
            units = self.units(hits)
            inside = [wclass.get(start + 1 + j) for j in range(len(p) - k + 1)]
            inside = [w for w in inside if w]
            peps.append(dict(start=start + 1, end=start + len(p), peptide=p, n_units=len(units), cls=classify(len(units)),
                             n_unique_kmers=sum(w["cls"] == "unique" for w in inside),
                             n_semi_kmers=sum(w["cls"] == "semi-unique" for w in inside),
                             proteins=sorted({(self.g[gn].gene[i] or self.g[gn].acc[i]) for gn, i, _ in hits})[:8]))
        # unique k-mers of the intact protein that trypsin cuts through
        cut = set()
        for s, p in tryptic_digest(seq, 0, 1, 10 ** 6):
            cut.add(s)
        lost = [w for w in base["unique"] if any(w["pos"] - 1 < c < w["pos"] - 1 + k for c in cut)]
        base.update(peptides=peps, unique_kmers_cut=lost, missed=missed, min_len=min_len)
        return base

    # ---------- 4. batch ----------
    def batch(self, peptides, groups="all", il=False):
        out = []
        cache = {}
        distinct = sorted({clean_peptide(r) for r in peptides} - {""})
        allhits = defaultdict(list)
        try:
            for gname in self.sel(groups):
                for p, hs in self.g[gname].find_many(distinct, il).items():
                    allhits[p] += [(gname, i, pos) for i, pos in hs]
        except ImportError:  # no numpy: one search per peptide
            for p in distinct:
                allhits[p] = self.occurrences(p, groups, il)
        for raw in peptides:
            pep = clean_peptide(raw)
            if not pep:
                continue
            if pep not in cache:
                hits = allhits[pep]
                units = self.units(hits)
                orgs = sorted({self.g[gn].orgs[self.g[gn].org[i]] for gn, i, _ in hits})
                prots = sorted({f"{self.g[gn].acc[i]}|{self.g[gn].gene[i] or self.g[gn].entry[i]}" for gn, i, _ in hits})
                genes = sorted({(self.g[gn].gene[i] or self.g[gn].entry[i]).upper() for gn, i, _ in hits})
                cls = classify(len(units))
                cache[pep] = dict(n_proteins=len(prots), n_units=len(units), cls=cls,
                                  identified_as=(genes[0] if len(set(genes)) == 1 and genes else ""),
                                  organisms=";".join(orgs), in_human=any(gn == "human" for gn, _, _ in hits),
                                  proteins=";".join(prots[:30]) + (";..." if len(prots) > 30 else ""))
            out.append(dict(input=raw.strip(), peptide=pep, length=len(pep), **cache[pep]))
        return out


def read_peptides(text):
    """One peptide per line, or a delimited table with a 'Sequence' (MaxQuant) / 'peptide' column."""
    lines = [l for l in text.splitlines() if l.strip()]
    if not lines:
        return []
    head = lines[0]
    for delim in ("\t", ",", ";"):
        cols = [c.strip().strip('"') for c in head.split(delim)]
        low = [c.lower() for c in cols]
        for name in ("sequence", "peptide", "modified sequence", "peptide sequence"):
            if len(cols) > 1 and name in low:
                j = low.index(name)
                rdr = csv.reader(io.StringIO("\n".join(lines[1:])), delimiter=delim)
                return [r[j] for r in rdr if len(r) > j and r[j].strip()]
    return [l.split()[0] for l in lines]


# ======================= web interface =======================
PAGE = """<!doctype html><html><head><meta charset="utf-8"><title>PeptidoMatrix</title>
<style>
body{font-family:system-ui,Arial,sans-serif;margin:24px;max-width:1100px;color:#222}
h1{font-size:22px;margin:0 0 4px} nav a{margin-right:16px}
form{background:#f5f6f8;padding:12px 16px;border-radius:8px;margin:12px 0}
label{margin-right:14px} input[type=text],textarea{font-family:monospace;width:100%;box-sizing:border-box;padding:6px}
table{border-collapse:collapse;margin:8px 0;font-size:13px} td,th{border:1px solid #ddd;padding:3px 8px;text-align:left;vertical-align:top}
th{background:#eef0f4} .seq{font-family:monospace;font-size:14px;line-height:1.7;word-break:break-all;background:#fff;border:1px solid #ddd;padding:10px}
.u{background:#1F4E9C;color:#fff} .s{color:#C0392B;font-weight:bold} .n{color:#333}
.unique{color:#1F4E9C;font-weight:bold} .semi-unique{color:#C0392B;font-weight:bold} .common,.absent{color:#666}
.note{color:#555;font-size:13px} .err{color:#C0392B}
#spin{display:none;color:#555}
</style></head><body>
<h1>PeptidoMatrix</h1><div class="note">Unique-peptide search · databases: {{dbs}}</div>
<nav><a href="/">Protein</a><a href="/peptide">Peptide</a><a href="/trypsin">Trypsin</a><a href="/batch">Batch file</a></nav>
<form method="{{'post' if mode=='batch' else 'get'}}" action="/{{'' if mode=='protein' else mode}}" enctype="multipart/form-data" onsubmit="document.getElementById('spin').style.display='inline'">
{% if mode=='batch' %}
 <p>File of peptides: one per line, or MaxQuant <code>peptides.txt</code> / any table with a <code>Sequence</code> column.</p>
 <input type="file" name="file"> or paste:<textarea name="text" rows="6">{{text or ''}}</textarea>
{% else %}
 <input type="text" name="q" value="{{q or ''}}" placeholder="{{ 'accession, gene or entry name (e.g. NPM1, P03126) or an amino-acid sequence' if mode!='peptide' else 'peptide of any length, e.g. SEYRHYCY' }}">
{% endif %}
<p>Database:
 <select name="db"><option value="all">all</option>{% for d in dblist %}<option value="{{d}}" {{'selected' if d==db else ''}}>{{d}}</option>{% endfor %}</select>
 {% if mode in ('protein','trypsin') %}
 <label>k <select name="k">{% for kk in [4,5,6,7,8] %}<option {{'selected' if kk==k else ''}}>{{kk}}</option>{% endfor %}</select></label>
 <label>uniqueness counted <select name="scope"><option value="organism" {{'selected' if scope=='organism' else ''}}>within organism</option><option value="combined" {{'selected' if scope=='combined' else ''}}>across all databases</option></select></label>
 {% endif %}
 {% if mode=='trypsin' %}<label>missed cleavages <select name="missed">{% for m in [0,1,2] %}<option {{'selected' if m==missed else ''}}>{{m}}</option>{% endfor %}</select></label>{% endif %}
 {% if mode in ('peptide','batch') %}<label><input type="checkbox" name="il" value="1" {{'checked' if il else ''}}> treat I = L (MS cannot tell them apart)</label>{% endif %}
 <button>Search</button> <span id="spin">searching…</span></p>
</form>
{% if r and r.error %}<p class="err">{{r.error}}</p>{% endif %}
{{body|safe}}
</body></html>"""


def html_seq(seq, res):
    out, cur, buf = [], None, []
    cls = {"unique": "u", "semi": "s", "none": "n"}
    for i, (a, c) in enumerate(zip(seq, res)):
        if c != cur and buf:
            out.append(f'<span class="{cls[cur]}">{"".join(buf)}</span>')
            buf = []
        cur = c
        buf.append(a)
        if (i + 1) % 10 == 0:
            buf.append(" ")
    if buf:
        out.append(f'<span class="{cls[cur]}">{"".join(buf)}</span>')
    return '<div class="seq">' + "".join(out) + "</div>"


def table(rows, cols, cap=None):
    if not rows:
        return "<p class='note'>none</p>"
    h = "<table><tr>" + "".join(f"<th>{c}</th>" for c in cols) + "</tr>"
    for r in rows[:cap] if cap else rows:
        h += "<tr>" + "".join(
            f"<td class='{r.get(c) if c == 'cls' else ''}'>{', '.join(r[c]) if isinstance(r.get(c), list) else r.get(c, '')}</td>" for c in cols) + "</tr>"
    h += "</table>"
    if cap and len(rows) > cap:
        h += f"<p class='note'>showing {cap} of {len(rows)}</p>"
    return h


def render_protein(r):
    if not r or "error" in r:
        return ""
    h = ""
    if r.get("protein"):
        p = r["protein"]
        h += f"<h3>{p['gene'] or p['entry']} · {p['accession']} · {p['organism']} · {p['length']} aa</h3>"
        if r["other_matches"]:
            h += "<p class='note'>Same name also matches: " + ", ".join(f"{m['accession']} ({m['organism']})" for m in r["other_matches"]) + "</p>"
    nu, ns = len(r["unique"]), len(r["semi"])
    h += (f"<p><span class='u'>&nbsp;blue&nbsp;</span> = covered by a unique {r['k']}-mer · <span class='s'>red</span> = semi-unique (2–5) · "
          f"counted {'within the organism' if r['scope'] == 'organism' else 'across all databases'}. "
          f"{nu} unique and {ns} semi-unique {r['k']}-mers of {len(r['windows'])}.</p>")
    h += html_seq(r["seq"], r["residues"])
    if "guess" in r:
        h += f"<h3>Most likely protein ({r['guess_method']})</h3>"
        h += table([dict(g[0], pos=g[1], score=g[2]) for g in r["guess"]], ["accession", "gene", "entry", "organism", "db", "pos", "score"])
    h += f"<h3>Unique {r['k']}-mers</h3>" + table(r["unique"], ["pos", "kmer", "n", "n_combined", "n_human"], 300)
    h += f"<h3>Semi-unique {r['k']}-mers</h3>" + table(r["semi"], ["pos", "kmer", "n", "n_combined", "proteins"], 300)
    return h


def render_peptide(r):
    if not r or "error" in r:
        return ""
    h = (f"<h3>{r['peptide']} ({len(r['peptide'])} aa): <span class='{r['cls']}'>{r['cls']}</span> — "
         f"found in {r['n_units']} gene/protein unit(s), {r['n_hits']} occurrence(s){' (I = L)' if r['il'] else ''}</h3>")
    h += table(r["hits"], ["accession", "gene", "entry", "organism", "db", "pos", "length"], 200)
    if r.get("windows"):
        h += f"<h3>{r['k']}-mers of the peptide (counted across all databases)</h3>" + table(r["windows"], ["pos", "kmer", "n_combined", "n_human", "cls"])
    return h


def render_trypsin(r):
    if not r or "error" in r:
        return ""
    h = render_protein({**r, "unique": r["unique"], "semi": []}).split("<h3>Unique")[0]
    h += (f"<h3>Tryptic peptides (≥{r['min_len']} aa, {r['missed']} missed cleavage(s))</h3>"
          "<p class='note'>cls = whether the whole peptide occurs in one gene/protein unit only — what matters for MS identification.</p>")
    h += table(r["peptides"], ["start", "end", "peptide", "cls", "n_units", "n_unique_kmers", "n_semi_kmers", "proteins"])
    h += f"<h3>Unique {r['k']}-mers cut by trypsin ({len(r['unique_kmers_cut'])} of {len(r['unique'])})</h3>"
    h += table(r["unique_kmers_cut"], ["pos", "kmer", "n"], 200)
    return h


def serve(pm, host, port):
    from flask import Flask, request, render_template_string, Response
    app = Flask(__name__)
    dblist = list(pm.g)

    def args():
        a = request.values
        return dict(q=a.get("q", ""), db=a.get("db", "all"), k=int(a.get("k", 5)), scope=a.get("scope", "organism"),
                    missed=int(a.get("missed", 0)), il=bool(a.get("il")))

    def page(mode, r, body, **a):
        return render_template_string(PAGE, mode=mode, r=r, body=body, dbs=", ".join(dblist), dblist=dblist, **a)

    @app.route("/")
    def protein():
        a = args()
        r = pm.protein_search(a["q"], a["db"], a["k"], a["scope"]) if a["q"] else None
        return page("protein", r, render_protein(r), **a)

    @app.route("/peptide")
    def peptide():
        a = args()
        r = pm.peptide_search(a["q"], a["db"], a["il"]) if a["q"] else None
        return page("peptide", r, render_peptide(r), **a)

    @app.route("/trypsin")
    def trypsin():
        a = args()
        r = pm.trypsin_search(a["q"], a["db"], a["k"], a["missed"], scope=a["scope"]) if a["q"] else None
        return page("trypsin", r, render_trypsin(r), **a)

    @app.route("/batch", methods=["GET", "POST"])
    def batch():
        a = args()
        text = request.values.get("text", "")
        f = request.files.get("file")
        if f and f.filename:
            text = f.read().decode("utf-8", "replace")
        if request.method == "POST" and text.strip():
            rows = pm.batch(read_peptides(text), a["db"], a["il"])
            buf = io.StringIO()
            w = csv.DictWriter(buf, fieldnames=list(rows[0]) if rows else ["input"])
            w.writeheader()
            w.writerows(rows)
            return Response(buf.getvalue(), mimetype="text/csv",
                            headers={"Content-Disposition": "attachment; filename=peptidomatrix_batch.csv"})
        return page("batch", None, "", text=text, **a)

    print(f"PeptidoMatrix running at http://{host}:{port}", file=sys.stderr)
    app.run(host=host, port=port, debug=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["serve", "batch", "protein", "peptide", "trypsin"])
    ap.add_argument("query", nargs="?")
    ap.add_argument("--db", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "db"))
    ap.add_argument("--groups", default="all", help="comma list of human,mouse,bacteria,viruses (default all)")
    ap.add_argument("--k", type=int, default=5)
    ap.add_argument("--scope", default="organism", choices=["organism", "combined"])
    ap.add_argument("--il", action="store_true", help="treat I and L as identical")
    ap.add_argument("-o", "--out", help="CSV output for batch")
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=5000)
    a = ap.parse_args()
    load = None if a.cmd == "serve" or a.groups == "all" else a.groups.split(",")
    pm = PeptidoMatrix(a.db, load)
    if a.cmd == "serve":
        serve(pm, a.host, a.port)
    elif a.cmd == "batch":
        with open(a.query, encoding="utf-8", errors="replace") as f:
            rows = pm.batch(read_peptides(f.read()), a.groups, a.il)
        out = open(a.out, "w", newline="") if a.out else sys.stdout
        w = csv.DictWriter(out, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
        if a.out:
            out.close()
            c = Counter(r["cls"] for r in rows)
            print(f"{len(rows)} peptides -> {a.out}: " + ", ".join(f"{k} {v}" for k, v in c.items()), file=sys.stderr)
    elif a.cmd == "protein":
        r = pm.protein_search(a.query, a.groups, a.k, a.scope)
        if "error" in r:
            raise SystemExit(r["error"])
        print(r.get("protein") or "raw sequence", f"\n{len(r['unique'])} unique, {len(r['semi'])} semi-unique {a.k}-mers of {len(r['windows'])}")
        for g in r.get("guess", [])[:5]:
            print("guess:", g)
    elif a.cmd == "peptide":
        r = pm.peptide_search(a.query, a.groups, a.il)
        print(f"{r['peptide']}: {r['cls']} ({r['n_units']} units, {r['n_hits']} hits)")
        for h in r["hits"][:20]:
            print(" ", h["accession"], h["gene"], h["organism"], "pos", h["pos"])
    elif a.cmd == "trypsin":
        r = pm.trypsin_search(a.query, a.groups, a.k, scope=a.scope)
        for p in r["peptides"]:
            print(p["start"], p["peptide"], p["cls"], p["n_units"], ",".join(p["proteins"][:4]))


if __name__ == "__main__":
    main()
