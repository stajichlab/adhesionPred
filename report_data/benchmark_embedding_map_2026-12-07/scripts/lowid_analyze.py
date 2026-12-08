import csv, glob, sys
from pathlib import Path
from collections import defaultdict
RUN=Path(sys.argv[1]); LOW=RUN/"search_lowid"
BFD=Path("/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD")
SIG={p.name.split(".")[0]: p for p in (BFD/"results/function/signalp").glob("*/*.signalp.gff3.gz")}
cols="qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qcovhsp scovhsp".split()
hits=defaultdict(list)
for line in open(LOW/"hits.tsv"):
    f=dict(zip(cols,line.rstrip("\n").split("\t")))
    hits[f["qseqid"]].append(f)
top={}
for q,hs in hits.items():
    hs.sort(key=lambda f:(-float(f["qcovhsp"]), -float(f["bitscore"])))
    top[q]=hs[:5]
want={f["sseqid"] for hs in top.values() for f in hs}
emb=set()
for c in sorted(glob.glob(str(RUN/"chunks/chunk_*.cleavage.tsv")))+sorted(glob.glob(str(RUN.parent/"embed_extra_2026-12-07/chunks/chunk_*.cleavage.tsv"))):
    with open(c) as fh:
        next(fh)
        for line in fh:
            i=line.split("\t")[0]
            if i in want: emb.add(i)
def sp_call(sid):
    stem,pid=sid.split("|",1)
    p=SIG.get(pid.split("_")[0])
    if p is None: return "no_SignalP_file"
    with __import__("gzip").open(p,"rt") as fh:
        for line in fh:
            if line.startswith("#"): continue
            f=line.rstrip("\n").split("\t")
            if len(f)>=5 and f[0].split()[0]==pid and f[2]=="signal_peptide": return "SP_end_"+f[4]
    return "no_SP_call"
for q in sorted(top):
    print("##", q, "hits", len(hits[q]))
    for f in top[q]:
        s=f["sseqid"]
        st="embedded" if s in emb else "not_embedded"
        print(f"  {s}\tid={f['pident']}\tqcov={f['qcovhsp']}\tscov={f['scovhsp']}\te={f['evalue']}\t{st}\t{sp_call(s) if st=='not_embedded' else '-'}")
print("queries with no alignment:", [q for q in ["A0A2H1A5L3","C1G842","Q96WV6"] if q not in top])
