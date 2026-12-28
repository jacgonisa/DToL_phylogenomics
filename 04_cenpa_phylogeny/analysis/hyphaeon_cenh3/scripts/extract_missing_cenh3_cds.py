#!/usr/bin/env python3
"""Extract CDS for CENP-A/CENH3 protein IDs that have no CDS in the existing
HPC sets (CDS_onlyCenpA_Feb2024 / Apr2025). Stdlib only.

Per ID: find the species' Helixer GFF(s) and genome(s) by filename prefix,
locate the protein ID in the GFF, take its transcript, keep the CDS/exon lines
whose Parent is that transcript, and run gffread -x. IDs with no Helixer hit
(e.g. miniprot 'rescue' loci) are reported, not guessed.
"""
import os, re, shutil, subprocess, tempfile, collections
from pathlib import Path

HOME = Path.home()
RDS = HOME / "rds/rds-darwin_tol-0qnJWliPEjo"
OUT = HOME / "rds/hpc-work/cenh3_cds_missing_20261228"
IDS = OUT / "ids_missing_cds.txt"
GFF_ROOTS = [RDS/"002Helixer", RDS/"002Helixer_REVIEW", RDS/"002Helixer_REVIEW_notmatching"]
GEN_ROOTS = [(RDS/"ALL_GENOMES", None), (RDS/"001Genomes", 3)]   # (root, maxdepth)
GFFREAD = shutil.which("gffread") or str(HOME/"miniforge3/bin/gffread")
CDS_TYPES = {"CDS", "exon", "five_prime_UTR", "three_prime_UTR"}

def walk(roots, exts):
    out = []
    for root, maxdepth in roots:
        if not root.exists(): continue
        base = len(root.parts)
        for dp, dn, fn in os.walk(root):
            if maxdepth is not None and len(Path(dp).parts) - base > maxdepth:
                dn[:] = []; continue
            out += [Path(dp)/f for f in fn if f.endswith(exts)]
    return out

def attr(s, key):
    m = re.search(rf"(?:^|;){key}=([^;]+)", s)
    return m.group(1) if m else None

def read_fasta(p):
    recs, name, buf = [], None, []
    for ln in open(p):
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            if name is not None: recs.append((name, "".join(buf)))
            name, buf = ln[1:].split()[0], []
        else: buf.append(ln.strip())
    if name is not None: recs.append((name, "".join(buf)))
    return recs

def species_pat(sp):
    # 'caAndHook' matches caAndHook_helixer.gff and caAndHook4.1.fasta; 'bTaeGut1' matches bTaeGut1.4.fa
    return re.compile(r"^" + re.escape(sp) + r"\d*[._]")

def gff_subset(gff, ids):
    """Return {id: list_of_gff_lines} for the IDs found in this GFF."""
    lines = [l for l in open(gff, errors="replace") if not l.startswith("#")]
    by_parent = collections.defaultdict(list)
    for l in lines:
        c = l.rstrip("\n").split("\t")
        if len(c) >= 9 and c[2] in CDS_TYPES:
            p = attr(c[8], "Parent")
            if p: by_parent[p].append(l)
    res = {}
    for i in ids:
        hit = [l for l in lines if i in l]
        if not hit: continue
        tids = set()
        for l in hit:
            c = l.rstrip("\n").split("\t")
            if len(c) >= 9 and c[2] in ("mRNA", "transcript"):
                t = attr(c[8], "ID")
                if t: tids.add(t)
        if not tids: tids = {i}
        keep = list(hit)
        for t in tids: keep += by_parent.get(t, [])
        res[i] = list(dict.fromkeys(keep))
    return res

def main():
    ids = [l.strip() for l in open(IDS) if l.strip()]
    gffs = walk([(r, None) for r in GFF_ROOTS], (".gff", ".gff3"))
    gens = walk(GEN_ROOTS, (".fa", ".fasta", ".fna"))
    print(f"{len(ids)} IDs | {len(gffs)} GFFs | {len(gens)} genome files | gffread={GFFREAD}", flush=True)

    by_sp = collections.defaultdict(list)
    for i in ids: by_sp[i.split("_")[0]].append(i)

    rows, fa_out = [], []
    tmp = Path(tempfile.mkdtemp(prefix="cenh3cds_", dir=OUT if OUT.exists() else None))
    for sp, sp_ids in sorted(by_sp.items()):
        pat = species_pat(sp)
        sp_gffs = sorted(f for f in gffs if pat.match(f.name))
        sp_gens = sorted((g for g in gens if pat.match(g.name)),
                         key=lambda g: ("chunk" in g.name or "unknown" in g.name, g.name))
        found = {}
        for g in sp_gffs:
            for i, l in gff_subset(g, [x for x in sp_ids if x not in found]).items():
                found[i] = (g, l)
        for i in sp_ids:
            row = dict(id=i, species=sp, status="", gff="", genome="", cds_len="", mod3="", atg="", stop="", note="")
            if i not in found:
                row["status"] = "no_helixer_match"
                rows.append(row); continue
            g, lines = found[i]; row["gff"] = g.name
            if not sp_gens:
                row["status"] = "no_genome"; rows.append(row); continue
            sub = tmp/f"{len(rows)}.gff"
            sub.write_text("##gff-version 3\n" + "".join(lines))
            best, status = None, "gffread_failed"
            for gen in sp_gens:
                fa = tmp/f"{len(rows)}_{gen.stem}.fa"
                r = subprocess.run([GFFREAD, "-g", str(gen), "-x", str(fa), str(sub)],
                                   capture_output=True, text=True)
                if r.returncode != 0 or not fa.exists() or fa.stat().st_size == 0:
                    row["note"] = (r.stderr.strip().splitlines() or [""])[-1][:120]
                    continue
                recs = read_fasta(fa)
                if not recs: continue
                row["genome"] = gen.name
                ok = [x for x in recs if len(x[1]) % 3 == 0 and x[1].upper().startswith("ATG")]
                pick = ok[0] if ok else recs[0]
                if best is None or (ok and not best[2]):
                    best = (pick[0], pick[1], bool(ok), gen.name)
                if ok: break
            if best is None:
                row["status"] = status; rows.append(row); continue
            _, seq, _, gname = best
            seq = seq.upper()
            row.update(status="ok", genome=gname, cds_len=len(seq), mod3=int(len(seq) % 3 == 0),
                       atg=int(seq.startswith("ATG")), stop=int(seq[-3:] in ("TAA", "TAG", "TGA")))
            fa_out.append((i, seq))
            rows.append(row)

    shutil.rmtree(tmp, ignore_errors=True)
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT/"cenh3_missing_cds.fa", "w") as fh:
        for i, s in fa_out:
            fh.write(f">{i}\n")
            for k in range(0, len(s), 60): fh.write(s[k:k+60] + "\n")
    cols = ["id","species","status","gff","genome","cds_len","mod3","atg","stop","note"]
    with open(OUT/"cenh3_missing_cds_report.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows: fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    st = collections.Counter(r["status"] for r in rows)
    print("status counts:", dict(st), flush=True)
    print(f"wrote {len(fa_out)} CDS -> {OUT/'cenh3_missing_cds.fa'}", flush=True)

if __name__ == "__main__":
    main()
