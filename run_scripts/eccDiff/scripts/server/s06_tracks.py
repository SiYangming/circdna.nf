#!/usr/bin/env python3
# s09_tracks.py —— 候选位点的 ATAC bigWig / gene / exon 数据导出（供 Gviz）
import os, numpy as np, pandas as pd, pyBigWig

OUT = os.environ.get("OUT", "/home/siyangming/PlanteccDNADB/eccDiff/work/_eccDiff_stage/tracks")
os.makedirs(OUT, exist_ok=True)
BW = "/data2/users/lvkaixia/Thesis_topic/Huazhan/Raw_data/ATAC/liu_atac/msu7"
SAMPLES = [f"ATAC_{t}_{r}{i}" for t in ("ct","dt4") for r in ("L","R") for i in (1,2)]
ANN = "/home/siyangming/PlanteccDNADB/eccDiff/out/results/annotation/annot_beds"
cand = pd.read_csv("/home/siyangming/PlanteccDNADB/eccDiff/work/_eccDiff_stage/enrich/track_candidates.tsv", sep="\t")
PAD, BIN = 5000, 50

gene = pd.read_csv(f"{ANN}/gene.bed", sep="\t", header=None, names=["chrom","start","end"])
exon = pd.read_csv(f"{ANN}/exon.bed", sep="\t", header=None, usecols=[0,1,2], names=["chrom","start","end"])
gene["chrom"] = gene.chrom.astype(str).map(lambda x: x if x.startswith("chr") else "chr"+x)
exon["chrom"] = exon.chrom.astype(str).map(lambda x: x if x.startswith("chr") else "chr"+x)
trk, gs, es = [], [], []
for r in cand.itertuples():
    c = f"chr{r.chrom}" if not str(r.chrom).startswith("chr") else r.chrom
    a, b = max(0, int(r.start)-PAD), int(r.end)+PAD
    g = gene[(gene.chrom == c) & (gene.end > a) & (gene.start < b)].copy()
    g["gene"] = ["G%d" % i for i in range(1, len(g)+1)]
    gs.append(g.assign(locus_id=r.locus_id))
    ex = exon[(exon.chrom == c) & (exon.end > a) & (exon.start < b)].copy()
    es.append(ex.assign(locus_id=r.locus_id))
    for smp in SAMPLES:
        bw = pyBigWig.open(f"{BW}/{smp}_msu7.bw")
        cmap = {k.lower(): k for k in bw.chroms()}
        key = c.lower(); key = key if key.startswith("chr") else "chr"+key
        bc = cmap.get(key)
        if bc is None:
            bw.close(); continue
        L = bw.chroms(bc)
        for pos in range(a, min(b, L), BIN):
            v = bw.stats(bc, pos, min(pos+BIN, L), type="mean", exact=False)[0]
            if v is not None and np.isfinite(v):
                trk.append((r.locus_id, smp, pos, float(v)))
        bw.close()

pd.DataFrame(trk, columns=["locus_id","sample","pos","value"]).to_csv(f"{OUT}/tracks.tsv", sep="\t", index=False)
pd.concat(gs).to_csv(f"{OUT}/genes.tsv", sep="\t", index=False)
pd.concat(es).to_csv(f"{OUT}/exons.tsv", sep="\t", header=False, index=False)
print("tracks", len(trk), "genes", sum(len(x) for x in gs), "exons", sum(len(x) for x in es))
