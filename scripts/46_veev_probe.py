# -*- coding: utf-8 -*-
"""VEEV (GSE145815, viscRNA-Seq, U87) probe: HMGB1 and 12-gene panel vs per-cell viral load.
Outputs: per-plate slopes (all cells / load>0 only), pooled plate-FE slope with cluster-robust SE (t, df=k-1).
"""
import gzip, csv, math, os
import numpy as np
from scipy import stats

ROOT = os.environ.get('VEEV_DIR', os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'data', 'veev'))
CNT = os.path.join(ROOT, 'GSE145815_table_count_VEEV.tsv.gz')
META = os.path.join(ROOT, 'GSE145815_table_cellmetadata_VEEV.tsv.gz')
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'tables',
                   'x_veev_probe.tsv')

TARGETS = ['HMGB1', 'HERPUD1', 'TRIB3', 'DDIT3', 'ATF3', 'RELB',
           'ISG15', 'SOCS2', 'CXCL10', 'NFKB2', 'NFKB1', 'NFKBIA', 'TNFAIP3']

meta = {}
with gzip.open(META, 'rt') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        meta[r['']] = r

with gzip.open(CNT, 'rt') as f:
    cells = f.readline().rstrip('\n').split('\t')[1:]
    n = len(cells)
    lib = np.zeros(n)
    got = {}
    for line in f:
        i = line.index('\t')
        g = line[:i]
        v = np.fromstring(line[i + 1:], sep='\t')
        if v.size != n:
            continue
        lib += v
        if g in TARGETS:
            got[g] = v.copy()

pl = np.array([meta.get(c, {}).get('plate', 'NA') for c in cells])
tm = np.array([meta.get(c, {}).get('time [h]', 'NA') for c in cells])
cov = np.array([float(meta.get(c, {}).get('coverage', 0) or 0) for c in cells])
v5 = np.array([float(meta.get(c, {}).get("vRNA_5' [cpm]", 0) or 0) for c in cells])
v3 = np.array([float(meta.get(c, {}).get("vRNA_3' [cpm]", 0) or 0) for c in cells])
load = np.log1p(np.clip(np.maximum(v5, v3), 0, None))
keep = (cov > 0) & (lib > 0) & np.isfinite(load)


def cpm(g):
    return np.log1p(got[g] / lib * 1e6)


def ols(x, y):
    n = len(x)
    mx, my = x.mean(), y.mean()
    sxx = ((x - mx) ** 2).sum()
    if sxx <= 1e-12 or n < 4:
        return None
    b = ((x - mx) * (y - my)).sum() / sxx
    resid = y - my - b * (x - mx)
    se = math.sqrt((resid ** 2).sum() / (n - 2) / sxx)
    p = 2 * stats.t.sf(abs(b / se), n - 2)
    return b, se, p, n


def pooled(gene, positive_only):
    y = cpm(gene)
    per = []
    sxx_t = sxy_t = 0.0
    for p_ in sorted(set(pl[keep])):
        m = keep & (pl == p_)
        if positive_only:
            m = m & (load > 0)
        if m.sum() < 6:
            continue
        x, yv = load[m], y[m]
        mx, my = x.mean(), yv.mean()
        sxx = ((x - mx) ** 2).sum()
        if sxx <= 1e-12:
            continue
        per.append((m, mx, my, sxx))
        sxx_t += sxx
        sxy_t += ((x - mx) * (yv - my)).sum()
    K = len(per)
    if K < 2 or sxx_t <= 0:
        return None
    b = sxy_t / sxx_t
    meat = 0.0
    for m, mx, my, sxx in per:
        x, yv = load[m], y[m]
        meat += (((x - mx) * (yv - my - b * (x - mx))).sum()) ** 2
    se = math.sqrt(meat / sxx_t ** 2 * K / (K - 1))
    t = b / se
    return b, se, t, 2 * stats.t.sf(abs(t), K - 1), K, int(sum(m.sum() for m, _, _, _ in per))


print('cells: %d, kept: %d, genes found: %d' % (n, keep.sum(), len(got)))
print('\n--- HMGB1 per plate (all cells) ---')
yH = cpm('HMGB1')
per_rows = []
for p_ in sorted(set(pl[keep])):
    m = keep & (pl == p_)
    r = ols(load[m], yH[m])
    m2 = m & (load > 0)
    r2 = ols(load[m2], yH[m2])
    tstr = '%s' % tm[m][0]
    s1 = 'n=%3d pos=%3d  slope=%7.4f se=%6.4f p=%.4f' % (m.sum(), int((load[m] > 0).sum()), r[0], r[1], r[2]) if r else \
         'n=%3d pos=%3d  slope=NA' % (m.sum(), int((load[m] > 0).sum()))
    s2 = '  | load>0: n=%3d slope=%7.4f se=%6.4f p=%.4f' % (r2[3], r2[0], r2[1], r2[2]) if r2 else ''
    print('%s t=%-4s %s%s' % (p_, tstr, s1, s2))
    if r:
        per_rows.append((p_, tstr, r[3], int((load[m] > 0).sum()), r[0], r[1], r[2],
                         r2[0] if r2 else float('nan'), r2[1] if r2 else float('nan'),
                         r2[2] if r2 else float('nan'), r2[3] if r2 else 0))

print('\n--- pooled (plate FE, cluster-robust, t df=k-1) ---')
print('gene       all cells: b        se      p     k   n   | load>0: b       se      p     k   n')
res = []
for g in TARGETS:
    if g not in got:
        continue
    a = pooled(g, False)
    b0 = pooled(g, True)
    fmt = lambda r: '%7.4f %7.4f %6.4f %2d %4d' % (r[0], r[1], r[3], r[4], r[5]) if r else '     NA      NA     NA  -    -'
    print('%-9s %s | %s' % (g, fmt(a), fmt(b0)))
    res.append((g, a, b0))

with open(OUT, 'w', encoding='utf-8') as f:
    f.write('plate\ttime\tn\tpos\tslope_all\tse_all\tp_all\tslope_pos\tse_pos\tp_pos\tn_pos\n')
    for row in per_rows:
        f.write('\t'.join(str(x) for x in row) + '\n')
    f.write('\n# pooled\ngene\tslope_all\tse_all\tp_all\tk\tn\tslope_pos\tse_pos\tp_pos\tk_pos\tn_pos\n')
    for g, a, b0 in res:
        f.write('%s\t%s\t%s\n' % (g,
                                  '\t'.join('%.6f' % x if isinstance(x, float) else str(x) for x in a) if a else 'NA\tNA\tNA\tNA\tNA',
                                  '\t'.join('%.6f' % x if isinstance(x, float) else str(x) for x in b0) if b0 else 'NA\tNA\tNA\tNA\tNA'))
print('\nsaved: %s' % OUT)
