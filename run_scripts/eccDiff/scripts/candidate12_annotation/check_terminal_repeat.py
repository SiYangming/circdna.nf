#!/usr/bin/env python3
# 检查各候选环序列两端的同源程度 / 参考基因组中该末端块是否重复 -> 判断环化调用的可靠性
import re

BASE="/home/siyangming/PlanteccDNADB/eccDiff"
GFA="/home/siyangming/PublicDB/reference/Oryza_sativa/Oryza_sativa.IRGSP-1.0.dna.fa"
FA=BASE+"/out/results/report_tables/validation_candidate_ring_intervals.fa"
OUT=BASE+"/candidate12_annotation/terminal_repeat_check.tsv"

def rc(s): return s.translate(str.maketrans("ACGTN","TGCAN"))[::-1]

# 1) 读区间(只用 CE2 区间, 与注释一致)
IV=[]; seen=set()
for line in open(FA):
    if not line.startswith(">"): continue
    p=line[1:].strip().split("|")
    locus,typ=p[0],p[1]
    if typ!="CE2_junction_interval": continue
    if locus in seen: continue
    seen.add(locus)
    m=re.match(r"([^:]+):([0-9,]+)-([0-9,]+)",p[2])
    IV.append((locus,m.group(1),int(m.group(2).replace(",","")),int(m.group(3).replace(",",""))))
CH=sorted({x[1] for x in IV})

# 2) 读基因组(仅需要的染色体)
seq={}; nm=None; buf=[]
for line in open(GFA):
    line=line.rstrip()
    if line.startswith(">"):
        if nm in CH: seq[nm]="".join(buf).upper()
        nm=line[1:].split()[0]; buf=[]
    elif nm in CH: buf.append(line)
if nm in CH: seq[nm]="".join(buf).upper()
G="N"*200+("N"*200).join(seq[c] for c in CH)+"N"*200   # 仅用于计数
OFF={}
acc=0
for c in CH:
    OFF[c]=acc; acc+=len(seq[c])+200

def ident(a,b):
    n=min(len(a),len(b))
    if n==0: return 0.0
    m=sum(1 for x,y in zip(a[:n],b[:n]) if x==y)
    return 100.0*m/n

def find_copies(block,chrom=None,limit=200000):
    # 用多个 40-mer 种子在基因组(+/-链)中定位候选拷贝, 再全块比对身份
    seeds=[]
    for st in (0, max(0,len(block)//2-20), max(0,len(block)-40)):
        s=block[st:st+40]
        if len(s)==40: seeds.append((st,s))
    cand=set()
    for st,s in seeds:
        for q in (s, rc(s)):
            i=G.find(q)
            while i>=0:
                cand.add(i-st); i=G.find(q,i+1)
                if len(cand)>limit: break
    res=[]
    for i in cand:
        # 反推染色体与坐标
        for c in CH:
            a=OFF[c]; b=a+len(seq[c])
            if a<=i<b:
                p=i-a+1
                w=seq[c][max(0,p-1):p-1+len(block)]
                idp=ident(block,w); idr=ident(block,rc(seq[c][max(0,p-1-0):p-1+len(block)]))
                # 反向: 取 revcomp 比对
                wrc=seq[c][max(0,p-1):p-1+len(block)].translate(str.maketrans("ACGTN","TGCAN"))[::-1]
                res.append((c,int(p),round(idp,1),round(ident(block,wrc),1)))
                break
    return res

rows=[]
for locus,ch,S,E in IV:
    L=E-S+1
    s=seq[ch][S-1:E]
    gc=100.0*(s.count("G")+s.count("C"))/L
    maxk=min(1000,L//2)
    exact=0
    for k in range(20,maxk+1):
        if s[:k]==s[-k:]: exact=k
    # 近同源: 前 300 与后 300 的最佳比对
    a=s[:300]; b=s[-300:]
    id300p=ident(a,b)
    id300r=ident(a,rc(b))
    best=(id300p,"same")
    if id300r>id300p: best=(id300r,"inverted")
    # 末端块在基因组中的拷贝数
    block=s[:250]
    copies=find_copies(block)
    good=[c for c in copies if c[2]>=90 or c[3]>=90]
    near=[]; far=[]; others=[]
    for c in good:
        d=c[1]-S
        (near if abs(d)<5000 else (others if 5000<=abs(d)<=40000 else far)).append((c[0],c[1],c[2],c[3],d))
    rows.append([locus,ch,S,E,L,round(gc,1),exact,round(id300p,1),round(id300r,1),best[1],
                 len(good),";".join("%s:%d(+%.0f%%/-%.0f%%,d=%+d)"%(a2,b2,c2,d2,e2) for a2,b2,c2,d2,e2 in sorted(good,key=lambda x:abs(x[4]))[:6]) or "-"])

with open(OUT,"w") as fh:
    fh.write("\t".join(["locus","chrom","start","end","len_bp","GC%","exact_terminal_repeat_bp",
        "first300_vs_last300_identity%","first300_vs_revcomp_last300_identity%","terminal_orientation",
        "n_genome_copies_block250(>=90%)","copies_detail(chr:pos(+fwd%/-rev%),d=dist_to_circle_start)"])+"\n")
    for r in rows: fh.write("\t".join(map(str,r))+"\n")
print("rows:",len(rows))
