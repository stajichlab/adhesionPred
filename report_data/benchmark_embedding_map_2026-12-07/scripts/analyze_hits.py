import csv, gzip, glob, sys
from pathlib import Path
from collections import defaultdict
run = Path(sys.argv[1]); sdir = run/"search_unmatched"
BFD = Path("/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD")
SIG = {}
for p in (BFD/"results/function/signalp").glob("*/*.signalp.gff3.gz"):
    SIG[p.name.split(".")[0]] = p
def sp_cleave(prefix, cache={}):
    if prefix not in cache:
        out = {}
        if prefix in SIG:
            with gzip.open(SIG[prefix], "rt") as fh:
                for line in fh:
                    if line.startswith("#"): continue
                    f = line.rstrip("\n").split("\t")
                    if len(f) >= 5 and f[2] == "signal_peptide":
                        out[f[0].split()[0]] = int(f[4])
        cache[prefix] = out
    return cache[prefix]
emb = set()
for c in glob.glob(str(run/"chunks/chunk_*.cleavage.tsv")):
    with open(c) as fh:
        next(fh)
        for line in fh: emb.add(line.split("\t")[0])
searched = {r["accession"] for r in csv.DictReader(open(sdir/"unmatched.tsv"), delimiter="\t") if r["searched"] == "yes"}
cols = "qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qcovhsp scovhsp".split()
best = {}
nhits = defaultdict(int)
for line in open(sdir/"hits.tsv"):
    f = dict(zip(cols, line.rstrip("\n").split("\t")))
    q = f["qseqid"]
    if float(f["pident"]) < 90 or float(f["qcovhsp"]) < 90: continue
    nhits[q] += 1
    key = (float(f["qcovhsp"]), float(f["pident"]), float(f["bitscore"]))
    if q not in best or key > best[q][0]: best[q] = (key, f)
want = {f[1]["sseqid"] for f in best.values()}
emb = set()
for c in sorted(glob.glob(str(run/"chunks/chunk_*.cleavage.tsv"))):
    with open(c) as fh:
        next(fh)
        for line in fh:
            i = line.split("\t")[0]
            if i in want: emb.add(i)
rows = []
for q in sorted(searched):
    if q not in best:
        rows.append([q, "no_hit", "", "", "", "", "", "", "", ""]); continue
    f = best[q][1]; s = f["sseqid"]
    if s in emb:
        status = "embedded"; sig = "embedded"
    else:
        cl = sp_cleave(s.split("|")[1].split("_")[0]).get(s.split("|")[1])
        status = "not_embedded"; sig = str(cl) if cl is not None else "no_SP_call"
    rows.append([q, status, f["sseqid"], f["pident"], f["qcovhsp"], f["scovhsp"], f["evalue"], nhits[q], sig, ""])
with open(sdir/"mapping.tsv", "w") as fh:
    fh.write("accession\tstatus\tbest_hit\tpident\tqcov\tscov\tevalue\tn_hits_90_90\tsignalp_cleavage_or_call\tnote\n")
    for r in rows: fh.write("\t".join(map(str, r[:10])) + "\n")
from collections import Counter
print("searched", len(searched), "with >=90/90 hit", len(best))
print(Counter(r[1] for r in rows))
print("not embedded, signal call:", Counter("SP" if r[8].isdigit() else r[8] for r in rows if r[1]=="not_embedded"))
