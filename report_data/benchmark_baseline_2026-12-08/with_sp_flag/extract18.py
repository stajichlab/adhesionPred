import csv, gzip
from pathlib import Path
BFD=Path("/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD/input/pep")
rows=list(csv.DictReader(open("/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/embed_nonsec_2026-12-08/neg18.tsv"),delimiter="\t"))
by={}
for r in rows: by.setdefault(r["bfd_id"].split("|")[0], set()).add(r["bfd_id"])
out=open("/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/embed_nonsec_2026-12-08/nonsec.faa","w")
n=0
for stem, ids in sorted(by.items()):
    pids={i.split("|",1)[1] for i in ids}
    cur=None; seq=[]
    def emit():
        global n
        if cur in pids:
            out.write(f">{stem}|{cur}\n"+"".join(seq)+"\n"); n+=1
    with gzip.open(BFD/(stem+".proteins.fa.gz"),"rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None: emit()
                cur=line[1:].split()[0]; seq=[]
            else: seq.append(line.strip())
        if cur is not None: emit()
out.close()
print("written", n, "of", len(rows))
