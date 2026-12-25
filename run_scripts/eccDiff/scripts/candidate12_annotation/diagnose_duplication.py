#!/usr/bin/env python3
# 汇总诊断: 末端重复 + 重复拷贝位置间距 + 边界多重比对 + 真实覆盖块 -> 判定调用可靠性
import re, subprocess
BASE="/home/siyangming/PlanteccDNADB/eccDiff"
ST="/home/siyangming/miniforge3/envs/eccEvolution/bin/samtools"
BAM="/home/siyangming/PlanteccDNADB/eccDNA_results"+"/Oryza_sativa/markduplicates/bam"
FA=BASE+"/out/results/report_tables/validation_candidate_ring_intervals.fa"
GFA="/home/siyangming/PublicDB/reference/Oryza_sativa/Oryza_sativa.IRGSP-1.0.dna.fa"
OUT=BASE+"/candidate12_annotation/candidate12_duplication_diagnosis.tsv"
def read_fa(p):
    d,h={},None
    for line in open(p):
        line=line.rstrip()
        if line.startswith(">"): h=line[1:]; d[h]=[]
        elif h is not None: d[h].append(line)
    return {k:"".join(v).upper() for k,v in d.items()}
def ident(a,b):
    n=min(len(a),len(b)); m=sum(1 for x,y in zip(a[:n],b[:n]) if x==y)
    return 100.0*m/n if n else 0.0
IV=[]; seen=set()
for k in read_fa(FA):
    if "CE2_junction_interval" not in k: continue
    loc=k.split("|")[0]
    if loc in seen: continue
    seen.add(loc)
    m=re.match(r"([^:]+):([0-9,]+)-([0-9,]+)",k.split("|")[2])
    IV.append((loc,m.group(1),int(m.group(2).replace(",","")),int(m.group(3).replace(",",""))))
CH=sorted({x[1] for x in IV})
seq={}; nm=None; buf=[]
for line in open(GFA):
    line=line.rstrip()
    if line.startswith(">"):
        if nm in CH: seq[nm]="".join(buf).upper()
        nm=line[1:].split()[0]; buf=[]
    elif nm in CH: buf.append(line)
if nm in CH: seq[nm]="".join(buf).upper()
def view_bnd(sample,ch,pos,w=300):
    s=max(1,pos-w); e=pos+w
    p=subprocess.run([ST,"view","%s/%s.md.bam"%(BAM,sample),"%s:%d-%d"%(ch,s,e)],capture_output=True,text=True)
    n=z=xs=0
    for ln in p.stdout.splitlines():
        f=ln.split("\t")
        if len(f)<11: continue
        n+=1
        if f[4]=="0": z+=1
        if any(x.startswith("XA:Z:") for x in f[11:]): xs+=1
    return n,(100.0*z/n if n else 0),(100.0*xs/n if n else 0)
def cov_block(sample,ch,S,E,flank=1500,thr=5,gap=100):
    s=max(1,S-flank); e=E+flank
    p=subprocess.run([ST,"depth","-a","-r","%s:%d-%d"%(ch,s,e),"%s/%s.md.bam"%(BAM,sample)],capture_output=True,text=True)
    pos=[];dep=[]
    for ln in p.stdout.splitlines():
        f=ln.split("\t")
        if len(f)<3: continue
        pos.append(int(f[1])); dep.append(int(f[2]))
    best=None;i=0
    while i<len(pos):
        if dep[i]>=thr:
            j=i;last=i;tot=0;cnt=0
            while j<len(pos):
                if dep[j]>=thr: last=j;tot+=dep[j];cnt+=1;j+=1
                elif j-last<=gap: j+=1
                else: break
            run=(pos[last]-pos[i]+1,pos[i],pos[last],tot/cnt)
            if best is None or run[0]>best[0]: best=run
            i=j+1
        else: i+=1
    return best
rows=[]
for loc,ch,S,E in IV:
    s=seq[ch][S-1:E]; L=len(s)
    # 末端重复(>=95% identity 的前后缀最长长度)
    kbest=0
    for k in range(20,min(600,L//2)+1):
        if ident(s[:k],s[-k:])>=95: kbest=k
    rp="%d"%kbest if kbest else "none"
    # 该重复块在基因组中的精确拷贝位置
    copies="-"
    if kbest:
        blk=s[:min(120,kbest)]
        hits=[]
        for c,cs in seq.items():
            i=cs.find(blk)
            while i>=0:
                hits.append("%s:%d"%(c,i+1)); i=cs.find(blk,i+1)
        hits.sort()
        copies=";".join(hits[:5])+" (n=%d)"%len(hits)
    bl=view_bnd("ecc-dt4-L1",ch,S); br=view_bnd("ecc-dt4-L1",ch,E)
    b1=cov_block("ecc-dt4-L1",ch,S,E); b2=cov_block("ecc-dt4-L2",ch,S,E)
    def fd(b): return ("%d bp@%dx (%d-%d)"%(b[0],round(b[3]),b[1],b[2])) if b else "none"
    verdict="SUSPECT_duplication" if (kbest and max(bl[1],br[1])>50) else ("check" if (b1 and b1[0]<0.2*L) else "ok")
    rows.append([loc,ch,S,E,L,rp,copies,
        "%d/%.0f%%"%(bl[0],bl[1]),"%d/%.0f%%"%(br[0],br[1]),
        fd(b1),fd(b2),verdict])
with open(OUT,"w") as fh:
    fh.write("\t".join(["locus","chrom","start","end","called_bp","terminal_repeat_bp(>=95%)",
        "repeat_copy_positions","L1_left(reads/MAPQ0%)","L1_right(reads/MAPQ0%)",
        "L1_real_covered_block","L2_real_covered_block","verdict"])+"\n")
    for r in rows: fh.write("\t".join(map(str,r))+"\n")
print("done")
