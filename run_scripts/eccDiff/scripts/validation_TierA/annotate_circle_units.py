#!/usr/bin/env python3
# 对 Tier A 环单元区间做基因/重复元件的精确 overlap 注释 (IRGSP-1.0.62 RAP-DB)
import gzip, os
T=chr(9); N=chr(10)

BASE="/home/siyangming/PlanteccDNADB/eccDiff"
GFF="/home/siyangming/PublicDB/reference/Oryza_sativa/Oryza_sativa.IRGSP-1.0.62.gff3.gz"
GENOME="/home/siyangming/PublicDB/reference/Oryza_sativa/Oryza_sativa.IRGSP-1.0.dna.fa"
RM=BASE+"/in/annotation/Oryza_sativa.IRGSP-1.0.rm.out"
OUTDIR=BASE+"/validation_TierA"

LOCI=[("2:211804-212581","2",211791,212547),
      ("2:30787846-30799471","2",30787848,30799536),
      ("6:3702414-3707791","6",3702417,3707671)]
CH={"2","6"}

def attrs(s):
    d={}
    for kv in s.strip().split(";"):
        if "=" in kv:
            k,v=kv.split("=",1); d[k]=v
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
        f=line.rstrip("\n").split("\t")
        if len(f)<9 or f[0] not in CH: continue
        ch,_,typ,st,en,_,strand,_,at=f
        a=attrs(at)
        if typ in ("gene","ncRNA_gene"):
            gid=a.get("gene_id") or a.get("ID","").replace("gene:","")
            genes[gid]=dict(ch=ch,start=int(st),end=int(en),strand=strand,
                biotype=a.get("biotype",""),name=a.get("Name",""),logic=a.get("logic_name",""))
        elif typ in ("mRNA","ncRNA","rRNA","tRNA","snoRNA","snRNA","pre_miRNA","lnc_RNA","miRNA"):
            tid=a.get("transcript_id") or a.get("ID","").replace("transcript:","")
            gid=(a.get("Parent","") or "").replace("gene:","")
            tx2gene[tid]=gid; tx_span[tid]=(int(st),int(en)); tx_feat.setdefault(tid,{})
        elif typ in ("exon","CDS","five_prime_UTR","three_prime_UTR"):
            for p in (a.get("Parent","") or "").split(","):
                p=p.replace("transcript:","").strip()
                if p: tx_feat.setdefault(p,{}).setdefault(typ,[]).append((int(st),int(en)))

def gene_feats(gid):
    exons=[]; cds=[]; u5=[]; u3=[]; introns=[]; ntx=0
    for tid,g in tx2gene.items():
        if g!=gid: continue
        ntx+=1
        d=tx_feat.get(tid,{})
        ex=d.get("exon",[])
        exons+=ex; cds+=d.get("CDS",[]); u5+=d.get("five_prime_UTR",[]); u3+=d.get("three_prime_UTR",[])
        if ex:
            ue=union(ex); ts,te=tx_span.get(tid,(min(x[0] for x in ex),max(x[1] for x in ex)))
            prev=ts
            for s,e in ue:
                if s-1>=prev: introns.append((prev,s-1))
                prev=max(prev,e+1)
    return dict(exon=union(exons),CDS=union(cds),five_prime_UTR=union(u5),
                three_prime_UTR=union(u3),intron=union(introns),n_tx=ntx)

# 基因组序列(仅 2/6 号染色体) 用于 GC
seq={}; nm=None; buf=[]
for line in open(GENOME):
    line=line.rstrip("\n")
    if line.startswith(">"):
        if nm in CH: seq[nm]="".join(buf).upper()
        nm=line[1:].split()[0]; buf=[]
    elif nm in CH: buf.append(line)
if nm in CH: seq[nm]="".join(buf).upper()

# RepeatMasker 记录
rm={}
for line in open(RM):
    f=line.split()
    if len(f)<11 or f[0]=="SW": 
        if len(f)<11: continue
    ch=f[4]
    if ch not in CH: continue
    try: b,e=int(f[5]),int(f[6])
    except: continue
    rep=f[9]; cls=f[10]
    g8=f[8] if len(f)>8 else ""; rid=f[14] if len(f)>14 else (f[-1] if f else ""); rm.setdefault(ch,[]).append((b,e,rep,cls,g8,rid))

rows=[]; summ=[]
for locus,ch,S,E in LOCI:
    L=E-S+1
    gc=seq[ch][S-1:E]
    gc_pct=100.0*(gc.count("G")+gc.count("C"))/L
    hit=[]; prom_only=[]
    for gid,g in genes.items():
        if g["ch"]!=ch: continue
        ov=max(0,min(g["end"],E)-max(g["start"],S)+1)
        tss = g["start"] if g["strand"]=="+" else g["end"]
        pv = (tss-2000,tss-1) if g["strand"]=="+" else (tss+1,tss+2000)
        pov=ilen([pv],S,E)
        if ov==0 and pov>0: prom_only.append(gid)
        if ov>0: hit.append((gid,g,ov,pov))
    cat_cds=cat_utr=cat_exon=cat_intron=0
    for gid,g,ov,pov in hit:
        F=gene_feats(gid)
        c=ilen(F["CDS"],S,E); u=ilen(F["five_prime_UTR"],S,E)+ilen(F["three_prime_UTR"],S,E)
        e=ilen(F["exon"],S,E); i=ilen(F["intron"],S,E); pr=pov
        cat_cds+=c; cat_utr+=u; cat_exon+=e; cat_intron+=i
        if g["start"]>=S and g["end"]<=E: rel="gene_inside_circle"
        elif g["start"]<=S and g["end"]>=E: rel="circle_inside_gene"
        else: rel="partial_overlap"
        mainc = "CDS" if c>0 else ("UTR" if u>0 else ("Exon" if e>0 else ("Intron" if i>0 else ("Promoter" if pr>0 else "Intergenic"))))
        rows.append([locus,ch,gid,g.get("name","") or "-",g["biotype"],g["strand"],g["start"],g["end"],
            g["end"]-g["start"]+1,ov,round(100.0*ov/(g["end"]-g["start"]+1),2),round(100.0*ov/L,2),rel,
            F["n_tx"],c,u,e,i,pr,mainc,(g["start"] if g["strand"]=="+" else g["end"])])
    rep_iv=[]; rep_cls={}
    for b,e,rep,cls,strand,rid in rm.get(ch,[]):
        if e<S or b>E: continue
        a=max(b,S); z=min(e,E)
        rep_iv.append((a,z))
        rep_cls.setdefault(cls,0)
        rep_cls[cls]+=z-a+1
    repbp=ilen(union(rep_iv),S,E)
    main = "CDS" if cat_cds>0 else ("UTR" if cat_utr>0 else ("Exon" if cat_exon>0 else ("Intron" if cat_intron>0 else ("Promoter" if (hit and any(r[18]>0 for r in rows if r[0]==locus)) or prom_only else "Intergenic"))))
    top_rep="; ".join("%s:%dbp"%(k,v) for k,v in sorted(rep_cls.items(),key=lambda x:-x[1])[:4]) or "-"
    allg=[(gid,g) for gid,g in genes.items() if g["ch"]==ch]
    up=sorted([(S-g["end"],gid) for gid,g in allg if g["end"]<S])
    dn=sorted([(g["start"]-E,gid) for gid,g in allg if g["start"]>E])
    nu=("%s:%dbp"%(up[0][1],up[0][0])) if up else "-"
    nd=("%s:%dbp"%(dn[0][1],dn[0][0])) if dn else "-"
    summ.append([locus,ch,S,E,L,round(gc_pct,1),len(hit),";".join(r[2] for r in rows if r[0]==locus) or "-",nu,nd,
        main,cat_cds,cat_utr,cat_exon,cat_intron,repbp,round(100.0*repbp/L,1),top_rep,
        ";".join(prom_only) or "-",
        "promoter_overlap_bp="+str(sum(r[18] for r in rows if r[0]==locus))])

with open(OUTDIR+"/TierA_circle_units_genes.tsv","w") as fh:
    fh.write("circle_region\tchrom\tgene_id\tgene_name\tbiotype\tstrand\tgene_start\tgene_end\tgene_len\t"
             "overlap_bp\tpct_gene_in_circle\tpct_circle_in_gene\trelation\tn_transcripts\t"
             "CDS_bp\tUTR_bp\texon_bp\tintron_bp\tpromoter_bp\tmain_category\tTSS\n")
    for r in rows: fh.write("\t".join(map(str,r))+"\n")
with open(OUTDIR+"/TierA_circle_units_annotation_summary.tsv","w") as fh:
    fh.write("circle_region\tchrom\tstart\tend\tlength_bp\tGC%\tn_genes_overlap\tgenes\tnearest_up_gene\tnearest_down_gene\tmain_category\t"
             "CDS_bp\tUTR_bp\texon_bp\tintron_bp\trepeat_bp\trepeat_pct\ttop_repeat_classes\tpromoter_only_genes\tpromoter_bp\n")
    for r in summ: fh.write("\t".join(map(str,r))+"\n")
print("genes rows:",len(rows),"summary rows:",len(summ))


# ---- 重复元件明细表 ----
with open(OUTDIR+"/TierA_circle_units_repeats.tsv","w") as fh:
    fh.write("circle_region\tchrom\telem_start\telem_end\telem_len\toverlap_bp\trepeat_name\trepeat_class\tstrand_in_rm\trm_record_id\tposition_in_circle\n")
    for locus,ch,S,E in LOCI:
        for b,e,rep,cls,strand,rid in sorted(rm.get(ch,[])):
            if e<S or b>E: continue
            a=max(b,S); z=min(e,E)
            pos="inside" if (b>=S and e<=E) else ("spans_start" if b<S and e<=E else ("spans_end" if b>=S and e>E else "spans_whole"))
            fh.write(T.join(map(str,[locus,ch,b,e,e-b+1,z-a+1,rep,cls,strand,rid,pos]))+N)
print("repeats table written")
