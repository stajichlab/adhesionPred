import csv
rows=[r for r in csv.DictReader(open('/private/tmp/claude-501/-Users-jstajich-projects-adhesionPred/64418a5d-1b1e-4792-bec3-a303225f3a61/scratchpad/mapping.tsv'),delimiter='\t')]
prot=sorted({r['best_hit'].split('|')[0] for r in rows if r['status']=='not_embedded' and r['signalp_cleavage_or_call'].isdigit()})
open('/private/tmp/claude-501/-Users-jstajich-projects-adhesionPred/64418a5d-1b1e-4792-bec3-a303225f3a61/scratchpad/proteomes47.txt','w').write(''.join(p+'.proteins.fa.gz\n' for p in prot))
print(len(prot))
