import csv, gzip, json, sys
from pathlib import Path
run = Path(sys.argv[1])
BFD = Path("/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD/input/pep")
SUF = ".proteins.fa.gz"
def sp(stem): return "_".join(stem.split("_")[:2])
man = list(csv.DictReader(open(run/"data/manifest.tsv"), delimiter="\t"))
ok = [r for r in man if r["status"] == "ok"]
emb_sp = {sp(r["proteome"]) for r in ok}
bench_org = {r["accession"]: r["organism"] for r in csv.DictReader(open(run/"bench_proteins.tsv"), delimiter="\t", quoting=csv.QUOTE_NONE)}
seqs, pid = {}, None
for line in open(run/"bench_v3_sequences.faa"):
    line = line.rstrip()
    if line.startswith(">"):
        pid = line[1:].split()[0]; seqs[pid] = []
    else:
        seqs[pid].append(line)
matches = json.load(open(run/"bench_v3_matches.json"))
unm = [a for a in seqs if a not in matches]
rows, qsp = [], set()
for a in unm:
    org = bench_org.get(a, "")
    s = "_".join(org.split()[:2])
    inscope = bool(s) and s in emb_sp
    rows.append((a, org, s, "yes" if inscope else "no"))
    if inscope: qsp.add(s)
with open(run/"search_unmatched/unmatched.tsv", "w") as fh:
    fh.write("accession\torganism\tspecies\tsearched\n")
    for r in rows: fh.write("\t".join(r) + "\n")
with open(run/"search_unmatched/query.faa", "w") as fh:
    for a in unm:
        if any(r[0] == a and r[3] == "yes" for r in rows):
            fh.write(f">{a}\n" + "".join(seqs[a]) + "\n")
targets = sorted(p for p in BFD.iterdir() if p.name.endswith(SUF) and sp(p.name[:-len(SUF)]) in qsp)
(run/"search_unmatched/targets.txt").write_text("\n".join(str(p) for p in targets) + "\n")
# format check: BFD ids for one embedded proteome vs the cleavage ids of chunk_000
chunk_ids = [l.split("\t")[0] for l in open(run/"chunks/chunk_000.cleavage.tsv")][1:]
stem = sorted({i.split("|")[0] for i in chunk_ids})[0]
emb_ids = {i for i in chunk_ids if i.startswith(stem + "|")}
bfd_ids = set()
with gzip.open(BFD/(stem+SUF), "rt") as fh:
    for line in fh:
        if line.startswith(">"): bfd_ids.add(line[1:].split()[0])
bfd_ids = {stem+"|"+i for i in bfd_ids}
print("bench unmatched", len(unm), "in scope", len(qsp) and sum(1 for r in rows if r[3]=="yes"), "species", len(qsp), "targets", len(targets), "embedded species", len(emb_sp))
print("format check", stem, "embedded", len(emb_ids), "in BFD", len(emb_ids & bfd_ids), "of", len(bfd_ids))
print("sample emb", sorted(emb_ids)[:2], "sample bfd", sorted(bfd_ids)[:2])
