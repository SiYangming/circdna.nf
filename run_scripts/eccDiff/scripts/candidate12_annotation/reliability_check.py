#!/usr/bin/env python3
# 判断各候选环调用是否受重复序列/多重比对影响
import re, subprocess, os
BASE="/home/siyangming/PlanteccDNADB/eccDiff"
ST="/home/siyangming/miniforge3/envs/eccEvolution/bin/samtools"
BAM="/home/siyangming/PlanteccDNADB/eccDNA_results"+"/Oryza_sativa/markduplicates/bam"
OUT=BASE+"/candidate12_annotation/candidate12_reliability.tsv"
FA=BASE+"/out/results/report_tables/validation_candidate_ring_intervals.fa"
def read_fa(p):
    d,h={},None
    for line in open(p):
        line=line.rstrip()
        if line.startswith(">"): h=line[1:]; d[h]=[]
        elif h is not None: d[h].append(line)
    return d
IV=[]; seen=set()
for k,v in read_fa(FA).items():
    if "CE2_junction_interval" not in k: continue
    loc=k.split("|")[0]
    if loc in seen: continue
    seen.add(loc)
    m=re.match(r"([^:]+):([0-9,]+)-([0-9,]+)",k.split("|")[2])
    IV.append((loc,m.group(1),int(m.group(2).replace(",","")),int(m.group(3).replace(",","")),len("".join(v))))

def view_stats(sample,ch,s,e):
    p=subprocess.run([ST,"view","%s/%s.md.bam"%(BAM,sample),"%s:%d-%d"%(ch,s,e)],capture_output=True,text=True)
    n=z=xa=0
    for ln in p.stdout.splitlines():
        f=ln.split("\t")
        if len(f)<11: continue
        n+=1
        if f[4]=="0": z+=1
        if any(x.startswith("XA:Z:") for x in f[11:]): xa+=1
    return n,z,xa
def depth_stats(sample,ch,s,e):
    p=subprocess.run([ST,"depth","-a","-r","%s:%d-%d"%(ch,s,e),"%s/%s.md.bam"%(BAM,sample)],capture_output=True,text=True)
    nz=n=0; tot=0
    for ln in p.stdout.splitlines():
        f=ln.split("\t")
        if len(f)<3: continue
        n+=1; d=int(f[2]); tot+=d
        if d>0: nz+=1
    return n,nz,(tot/n if n else 0)

rows=[]
for loc,ch,S,E,L in IV:
    W=min(300,(E-S)//3)
    a=view_stats("ecc-dt4-L1",ch,S,S+W); b=view_stats("ecc-dt4-L1",ch,E-W,E)
    c=view_stats("ecc-dt4-L2",ch,S,S+W); d=view_stats("ecc-dt4-L2",ch,E-W,E)
    xn,xi,imean=depth_stats("ecc-dt4-L1",ch,S+W+1,E-W-1)
    rows.append([loc,ch,S,E,L,
        "%d/%.0f%%"%(a[0],100.0*a[1]/a[0] if a[0] else 0),
        "%d/%.0f%%"%(b[0],100.0*b[1]/b[0] if b[0] else 0),
        "%d/%.0f%%"%(c[0],100.0*c[1]/c[0] if c[0] else 0),
        "%d/%.0f%%"%(d[0],100.0*d[1]/d[0] if d[0] else 0),
        round(100.0*xi/xn,1) if xn else 0, round(imean,1)])
with open(OUT,"w") as fh:
    fh.write("\t".join(["locus","chrom","start","end","len_bp",
        "L1_left(reads/MAPQ0%)","L1_right(reads/MAPQ0%)","L2_left","L2_right",
        "interior_pos_covered%","interior_mean_depth"])+"\n")
    for r in rows: fh.write("\t".join(map(str,r))+"\n")
print("done",len(rows))
