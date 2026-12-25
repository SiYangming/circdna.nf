#!/usr/bin/env python3
# s06_te_breakpoint.py —— TE 超家族（位点/断点窗口）+ 断点序列特征
import os, re, gzip, subprocess, numpy as np, pandas as pd

OUT = os.environ.get("OUT", "/home/siyangming/PlanteccDNADB/eccDiff/work/_eccDiff_stage/enrich")
RM = "/home/siyangming/PlanteccDNADB/eccDiff/in/annotation/Oryza_sativa.IRGSP-1.0.rm.out"
FA = "/home/siyangming/PublicDB/reference/Oryza_sativa/Oryza_sativa.IRGSP-1.0.dna.fa.gz"
BT = "/home/siyangming/miniforge3/envs/eccEvolution/bin/bedtools"
if not os.path.exists(BT): BT = "bedtools"

def sf(cls):
    c = cls.upper()
    if c.startswith("LTR"): return "LTR"
    if c == "DNA" or any(k in c for k in ("TIR","MITE","HAT","TC1","MARINER","MUTATOR","PIF")): return "TIR"
    if c == "RC" or "HELITRON" in c: return "Helitron"
    if c.startswith("LINE") or c == "PLE": return "LINE"
    if c.startswith("SINE"): return "SINE"
    if "SATELLITE" in c or "SIMPLE" in c or "LOW_COMPLEXITY" in c: return "Repeat"
    return "Other"

te = []
with open(RM) as fh:
    for i, ln in enumerate(fh):
        if i < 3: continue
        t = ln.split()
        if len(t) < 11: continue
        m = re.fullmatch(r"(?:chr|Chr)?0?(\d{1,2})", t[4])
        if not m or not (1 <= int(m.group(1)) <= 12): continue
        cls = t[10].split("/")[0]
        te.append((f"chr{int(m.group(1))}", int(t[5])-1, int(t[6]), cls, sf(cls)))
te = pd.DataFrame(te, columns=["chrom","start","end","class","sf"])
te.to_csv(os.path.join(OUT, "te.bed"), sep="\t", header=False, index=False)
print("TE", len(te), te.sf.value_counts().to_dict(), flush=True)

loci = pd.read_csv(os.path.join(OUT, "loci_chr.bed"), sep="\t", header=None,
                   names=["chrom","start","end","locus_id"])
loci["chrom"] = loci.chrom.astype(str).map(lambda x: x if x.startswith("chr") else "chr"+x)

# 位点内部 TE bp（按超家族）
parts = []
for s in te.sf.unique():
    bed = os.path.join(OUT, f"_te_{s}.bed")
    te[te.sf == s][["chrom","start","end"]].to_csv(bed, sep="\t", header=False, index=False)
    cov = subprocess.run([BT, "coverage", "-a", os.path.join(OUT,"loci_chr.bed"),
                          "-b", bed, "-nonamecheck"],
                         capture_output=True, text=True).stdout.strip().split("\n")
    rows = [x.split("\t") for x in cov if x]
    parts.append(pd.DataFrame({"locus_id":[r[3] for r in rows],
                               f"te_{s}":[int(r[5]) for r in rows]}).set_index("locus_id"))
temat = pd.concat(parts, axis=1).fillna(0).astype(int).reset_index()
temat.to_csv(os.path.join(OUT, "te_locus.tsv"), sep="\t", index=False)

# 断点窗口 ±500/±1 kb
win = []
for r in loci.itertuples():
    for ep, pos in (("start", int(r.start)), ("end", int(r.end))):
        for w in (500, 1000):
            win.append((r.chrom, max(0, pos-w), pos+w, f"{r.locus_id}|{ep}|{w}"))
win = pd.DataFrame(win, columns=["chrom","start","end","wid"])
win.to_csv(os.path.join(OUT, "bp_windows.bed"), sep="\t", header=False, index=False)
rows = []
for s in te.sf.unique():
    bed = os.path.join(OUT, f"_te_{s}.bed")
    out = subprocess.run([BT, "intersect", "-c", "-a", os.path.join(OUT,"bp_windows.bed"),
                          "-b", bed, "-nonamecheck"], capture_output=True, text=True).stdout.strip().split("\n")
    for x in out:
        if not x: continue
        p = x.split("\t")
        rows.append((p[3], f"te_{s}", int(p[-1])))
bp = pd.DataFrame(rows, columns=["wid","feature","n"]).pivot_table(index="wid", columns="feature", values="n", fill_value=0)
bp = bp.reset_index()
bp[["locus_id","endpoint","window"]] = bp.wid.str.split(r"\|", expand=True)
bp.to_csv(os.path.join(OUT, "te_breakpoint.tsv"), sep="\t", index=False)

# 断点序列特征（抽样 3000 个位点）
seqs = {}
with gzip.open(FA, "rt") as fh:
    name, buf = None, []
    for ln in fh:
        if ln.startswith(">"):
            if name: seqs[name] = "".join(buf).upper()
            name = re.sub(r"^(?:chr|Chr)?0?(\d{1,2}).*$", r"chr\1", ln[1:].split()[0]); buf = []
        else: buf.append(ln.strip())
    if name: seqs[name] = "".join(buf).upper()

comp = str.maketrans("ACGT","TGCA")
def rc(s): return s.translate(comp)[::-1]
def mh(a, b, k=10):
    for L in range(k, 3, -1):
        if a[-L:] == rc(b[:L]): return L
    return 0
def longest_ir(left, right, k=10):
    for L in range(k, 3, -1):
        for i in range(len(left)-L+1):
            if rc(left[i:i+L]) in right: return L
    return 0

rng = np.random.default_rng(9)
samp = loci.sample(min(3000, len(loci)), random_state=9)
rows = []
for r in samp.itertuples():
    sq = seqs.get(r.chrom)
    if not sq or r.end >= len(sq): continue
    L = sq[max(0, r.start-50):r.start].upper(); R = sq[r.end:r.end+50].upper()
    winseq = sq[max(0, r.start-50):min(len(sq), r.end+50)].upper()
    rows.append((r.locus_id, r.chrom, int(r.start), int(r.end), mh(L,R),
                 longest_ir(L,R), 100*(winseq.count("G")+winseq.count("C"))/max(1,len(winseq)),
                 max((len(x) for x in re.findall(r"G+", winseq)), default=0)))
bs = pd.DataFrame(rows, columns=["locus_id","chrom","start","end","microhomology","IR_len","GC_pct","G_run"])
bs["type"] = "locus"
# 随机对照：同染色体、同尺寸
rr = []
for r in samp.itertuples():
    sq = seqs.get(r.chrom)
    if not sq: continue
    size = max(50, int(r.end - r.start))
    pos = int(rng.integers(1000, max(2000, len(sq)-size-1000)))
    e = pos + size
    L = sq[max(0, pos-50):pos].upper(); R = sq[e:e+50].upper()
    winseq = sq[max(0, pos-50):min(len(sq), e+50)].upper()
    rr.append((f"rand_{r.locus_id}", r.chrom, pos, e, mh(L,R), longest_ir(L,R),
               100*(winseq.count("G")+winseq.count("C"))/max(1,len(winseq)),
               max((len(x) for x in re.findall(r"G+", winseq)), default=0)))
rd = pd.DataFrame(rr, columns=["locus_id","chrom","start","end","microhomology","IR_len","GC_pct","G_run"])
rd["type"] = "random"
pd.concat([bs, rd]).to_csv(os.path.join(OUT, "breakpoint_seq.tsv"), sep="\t", index=False)
print("done: te_locus, te_breakpoint, breakpoint_seq", len(bs))
