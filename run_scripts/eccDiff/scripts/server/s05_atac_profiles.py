#!/usr/bin/env python3
# s07_atac_profiles.py —— 断点 ±2 kb ATAC 平均 profile（抽样位点，pyBigWig）
import os, numpy as np, pandas as pd, pyBigWig

OUT = os.environ.get("OUT", "/home/siyangming/PlanteccDNADB/eccDiff/work/_eccDiff_stage/enrich")
BW = "/data2/users/lvkaixia/Thesis_topic/Huazhan/Raw_data/ATAC/liu_atac/msu7"
SAMPLES = [f"ATAC_{t}_{r}{i}" for t in ("ct","dt4") for r in ("L","R") for i in (1,2)]
BINS, FLANK = 20, 2000
NSAMPLE = 200

rt = pd.read_csv(os.path.join(OUT, "region_table.tsv"), sep="\t")
rt = rt[(rt.organelle == "nuclear") & (rt["size"] <= 1_000_000)].copy()
lf = pd.read_csv(os.path.join(OUT, "new_DB_Leaf_drought.tsv"), sep="\t")
rf = pd.read_csv(os.path.join(OUT, "new_DB_Root_drought.tsv"), sep="\t")

sets = {"core": rt.loc[rt.n_engines >= 2, "region_id"]}
for name, df in [("Leaf", lf), ("Root", rf)]:
    for st in ("Induced","Lost","Shared"):
        sets[f"{name}_{st}"] = df.loc[df.status == st, "region_id"]

rng = np.random.default_rng(7)
rows = []
bws = {smp: pyBigWig.open(os.path.join(BW, f"{smp}_msu7.bw")) for smp in SAMPLES}
for smp, bw in bws.items():
    cmap = {k.lower(): k for k in bw.chroms()}
    for sname, ids in sets.items():
        sub = rt.set_index("region_id").loc[ids]
        for r in sub.itertuples():
            key = str(r.chrom).lower()
            key = key if key.startswith("chr") else "chr" + key
            c = cmap.get(key)
            if c is None:
                continue
            L = bw.chroms(c)
            for ep, pos in (("start", int(r.start)), ("end", int(r.end))):
                a, b = max(0, pos - FLANK), min(L, pos + FLANK)
                if b - a < 100:
                    continue
                v = bw.stats(c, a, b, nBins=BINS, type="mean", exact=False)
                if not v:
                    continue
                for i, x in enumerate(v):
                    if x is not None:
                        rows.append((sname, ep, i, smp, x))
    bw.close()
    print("done", smp, len(rows), flush=True)

df = pd.DataFrame(rows, columns=["set","endpoint","bin","sample","signal"])
df.to_csv(os.path.join(OUT, "atac_profiles.tsv"), sep="\t", index=False)
print("rows", len(df))
