#!/usr/bin/env python3
# 对 12 个候选位点(CM 与 CE2 两套区间)做基因/重复元件精确 overlap 注释
import gzip, os, re

BASE="/home/siyangming/PlanteccDNADB/eccDiff"
GFF="/home/siyangming/PublicDB/reference/Oryza_sativa/Oryza_sativa.IRGSP-1.0.62.gff3.gz"
GENOME="/home/siyangming/PublicDB/reference/Oryza_sativa/Oryza_sativa.IRGSP-1.0.dna.fa"
RM=BASE+"/in/annotation/Oryza_sativa.IRGSP-1.0.rm.out"
FA=BASE+"/out/results/report_tables/validation_candidate_ring_intervals.fa"
OUTDIR=BASE+"/candidate12_annotation"
T=chr(9); N=chr(10)

IV=[]
seen=set()
for line in open(FA):
    if not line.startswith(">"): continue
    p=line[1:].strip().split("|")
    locus,typ=p[0],p[1]
    m=re.match(r"([^:]+):([0-9,]+)-([0-9,]+)",p[2])
    ch=m.group(1); s=int(m.group(2).replace(",","")); e=int(m.group(3).replace(",",""))
    if (locus,typ) in seen: continue
    seen.add((locus,typ)); IV.append((locus,typ,ch,s,e))
CH=sorted({x[2] for x in IV})
print("chroms:",CH,"intervals:",len(IV))

def attrs(s):
    d={}
    for kv in s.strip().split(";"):
        if "=" in kv: k,v=kv.split("=",1); d[k]=v
    return d
def union(iv):
    out=[]
    for s,e in sorted(iv):
        if out and s<=out[-1][1]+1: out[-1][1]=max(out[-1][1],e)
        else: out.append([s,e])
    return [tuple(x) for x in out]
def ilen(ivs,S,E):
    t=0
    for s,e in ivs:
        a=max(s,S); b=min(e,E)
        if b>=a: t+=b-a+1
    return t

genes={}; tx2gene={}; tx_span={}; tx_feat={}
with gzip.open(GFF,"rt") as fh:
    for line in fh:
        if line.startswith("#"): continue
        f=line.rstrip(N).split(T)
        if len(f)<9 or f[0] not in CH: continue
        ch,_,typ,st,en,_,strand,_,at=f
        a=attrs(at)
        if typ in ("gene","ncRNA_gene"):
            gid=a.get("gene_id") or a.get("ID","").replace("gene:","")
            genes[gid]=dict(ch=ch,start=int(st),end=int(en),strand=strand,
                biotype=a.get("biotype",""),name=a.get("Name",""))
        elif typ in ("mRNA","ncRNA","rRNA","tRNA","snoRNA","snRNA","pre_miRNA","lnc_RNA","miRNA"):
            tid=a.get("transcript_id") or a.get("ID","").replace("transcript:","")
            tx2gene[tid]=(a.get("Parent","") or "").replace("gene:","")
            tx_span[tid]=(int(st),int(en)); tx_feat.setdefault(tid,{})
        elif typ in ("exon","CDS","five_prime_UTR","three_prime_UTR"):
            for p in (a.get("Parent","") or "").split(","):
                p=p.replace("transcript:","").strip()
                if p: tx_feat.setdefault(p,{}).setdefault(typ,[]).append((int(st),int(en)))

def gene_feats(gid):
    exons=[];cds=[];u5=[];u3=[];introns=[];ntx=0
    for tid,g in tx2gene.items():
        if g!=gid: continue
        ntx+=1; d=tx_feat.get(tid,{}); ex=d.get("exon",[])
        exons+=ex; cds+=d.get("CDS",[]); u5+=d.get("five_prime_UTR",[]); u3+=d.get("three_prime_UTR",[])
        if ex:
            ue=union(ex); ts,te=tx_span.get(tid,(min(x[0] for x in ex),max(x[1] for x in ex)))
            prev=ts
            for s,e in ue:
                if s-1>=prev: introns.append((prev,s-1))
                prev=max(prev,e+1)
    return dict(exon=union(exons),CDS=union(cds),u5=union(u5),u3=union(u3),intron=union(introns),n_tx=ntx)

seq={}; nm=None; buf=[]
for line in open(GENOME):
    line=line.rstrip(N)
    if line.startswith(">"):
        if nm in CH: seq[nm]="".join(buf).upper()
        nm=line[1:].split()[0]; buf=[]
    elif nm in CH: buf.append(line)
if nm in CH: seq[nm]="".join(buf).upper()

rm={}
for line in open(RM):
    f=line.split()
    if len(f)<11: continue
    ch=f[4]
    if ch not in CH: continue
    try: b,e=int(f[5]),int(f[6])
    except: continue
    rm.setdefault(ch,[]).append((b,e,f[9],f[10],f[8] if len(f)>8 else "",f[14] if len(f)>14 else ""))

grows=[]; srows=[]
for locus,typ,ch,S,E in IV:
    L=E-S+1
    gc=seq[ch][S-1:E]
    gcp=100.0*(gc.count("G")+gc.count("C"))/L
    hit=[]
    for gid,g in genes.items():
        if g["ch"]!=ch: continue
        ov=max(0,min(g["end"],E)-max(g["start"],S)+1)
        if ov>0: hit.append((gid,g,ov))
    cat={"CDS":0,"UTR":0,"exon":0,"intron":0,"prom":0}
    for gid,g,ov in hit:
        F=gene_feats(gid)
        c=ilen(F["CDS"],S,E); u=ilen(F["u5"],S,E)+ilen(F["u3"],S,E); e2=ilen(F["exon"],S,E); i=ilen(F["intron"],S,E)
        tss=g["start"] if g["strand"]=="+" else g["end"]
        pv=(tss-2000,tss-1) if g["strand"]=="+" else (tss+1,tss+2000)
        pr=ilen([pv],S,E)
        cat["CDS"]+=c; cat["UTR"]+=u; cat["exon"]+=e2; cat["intron"]+=i; cat["prom"]+=pr
        rel="gene_inside_circle" if (g["start"]>=S and g["end"]<=E) else ("circle_inside_gene" if (g["start"]<=S and g["end"]>=E) else "partial_overlap")
        mainc="CDS" if c>0 else ("UTR" if u>0 else ("Exon" if e2>0 else ("Intron" if i>0 else ("Promoter" if pr>0 else "Intergenic"))))
        grows.append([locus,typ,ch,gid,g["name"] or "-",g["biotype"],g["strand"],g["start"],g["end"],
            g["end"]-g["start"]+1,ov,round(100.0*ov/(g["end"]-g["start"]+1),2),round(100.0*ov/L,2),rel,
            F["n_tx"],c,u,e2,i,pr,mainc,tss])
    riv=[]; rcls={}
    for b,e,name,cls,strand,rid in rm.get(ch,[]):
        if e<S or b>E: continue
        a=max(b,S); z=min(e,E); riv.append((a,z))
        rcls[cls]=rcls.get(cls,0)+(z-a+1)
    rbp=ilen(union(riv),S,E)
    main="CDS" if cat["CDS"]>0 else ("UTR" if cat["UTR"]>0 else ("Exon" if cat["exon"]>0 else ("Intron" if cat["intron"]>0 else ("Promoter" if cat["prom"]>0 else "Intergenic"))))
    allg=[(gid,g) for gid,g in genes.items() if g["ch"]==ch]
    up=sorted([(S-g["end"],gid) for gid,g in allg if g["end"]<S])
    dn=sorted([(g["start"]-E,gid) for gid,g in allg if g["start"]>E])
    srows.append([locus,typ,ch,S,E,L,round(gcp,1),len(hit),";".join(x[0] for x in hit) or "-",
        "ONE_GENE" if len(hit)==1 else ("NONE" if len(hit)==0 else "MULTI"),
        main,cat["CDS"],cat["UTR"],cat["exon"],cat["intron"],cat["prom"],
        rbp,round(100.0*rbp/L,1),
        "; ".join("%s:%dbp"%(k,v) for k,v in sorted(rcls.items(),key=lambda x:-x[1])[:4]) or "-",
        ("%s:%dbp"%(up[0][1],up[0][0])) if up else "-",
        ("%s:%dbp"%(dn[0][1],dn[0][0])) if dn else "-"])

with open(OUTDIR+"/candidate12_annotation_summary.tsv","w") as fh:
    fh.write(T.join(["locus","interval","chrom","start","end","length_bp","GC%","n_genes_overlap","genes","gene_count_class",
        "main_category","CDS_bp","UTR_bp","exon_bp","intron_bp","promoter_bp","repeat_bp","repeat_pct",
        "top_repeat_classes","nearest_up_gene","nearest_down_gene"])+N)
    for r in srows: fh.write(T.join(map(str,r))+N)
with open(OUTDIR+"/candidate12_annotation_genes.tsv","w") as fh:
    fh.write(T.join(["locus","interval","chrom","gene_id","gene_name","biotype","strand","gene_start","gene_end","gene_len",
        "overlap_bp","pct_gene_in_circle","pct_circle_in_gene","relation","n_transcripts","CDS_bp","UTR_bp","exon_bp",
        "intron_bp","promoter_bp","main_category","TSS"])+N)
    for r in grows: fh.write(T.join(map(str,r))+N)
print("summary rows:",len(srows),"gene rows:",len(grows))
