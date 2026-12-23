# -*- coding: utf-8 -*-
"""VEEV (GSE145815) strict-QC analysis.

QC applied here (as stated in the paper): coverage > 300 000 and genes detected > 500,
both taken from the per-cell metadata (`coverage` column) of the original study.
Two differences from the original cell set arise: the published count table has no
ERCC rows, so the ERCC < 0.05 filter cannot be applied, and because that table holds
host genes only, the detected-gene threshold is evaluated on a smaller feature set
(column sums are below the metadata read totals). Together these give 1 930 cells
rather than the 2 004 reported in the original study.

Input: data/veev/GSE145815_table_count_VEEV.tsv.gz,
       data/veev/GSE145815_table_cellmetadata_VEEV.tsv.gz
Outputs: tables/x_veev_strict.tsv (per-plate and pooled, HMGB1 + 12-gene panel)
"""
import gzip, csv, math, os
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.environ.get('VEEV_DIR', os.path.join(HERE, 'data', 'veev'))
CNT = os.path.join(DATA, 'GSE145815_table_count_VEEV.tsv.gz')
META = os.path.join(DATA, 'GSE145815_table_cellmetadata_VEEV.tsv.gz')
OUT = os.path.join(HERE, 'tables', 'x_veev_strict.tsv')

TARGETS = ['HMGB1', 'HERPUD1', 'TRIB3', 'DDIT3', 'ATF3', 'RELB',
           'ISG15', 'SOCS2', 'CXCL10', 'NFKB2', 'NFKB1', 'NFKBIA', 'TNFAIP3']

MIN_READS, MIN_GENES = 3e5, 500

meta = {}
with gzip.open(META, 'rt') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        meta[r['']] = r

with gzip.open(CNT, 'rt') as f:
    cells = f.readline().rstrip('\n').split('\t')[1:]
    n = len(cells)
    lib = np.zeros(n)
    ngenes = np.zeros(n, dtype=int)
    got = {}
    for line in f:
        i = line.index('\t')
        g = line[:i]
        v = np.fromstring(line[i + 1:], sep='\t')
        if v.size != n:
            continue
        lib += v
        ngenes += (v > 0)
        if g in TARGETS:
            got[g] = v.copy()

pl = np.array([meta.get(c, {}).get('plate', 'NA') for c in cells])
tm = np.array([meta.get(c, {}).get('time [h]', 'NA') for c in cells])
v5 = np.array([float(meta.get(c, {}).get("vRNA_5' [cpm]", 0) or 0) for c in cells])
v3 = np.array([float(meta.get(c, {}).get("vRNA_3' [cpm]", 0) or 0) for c in cells])
load_raw = np.maximum(v5, v3)
load = np.log1p(np.clip(load_raw, 0, None))

keep_strict = (np.array([float(meta.get(c, {}).get('coverage', 0) or 0) for c in cells]) > MIN_READS) \
              & (ngenes > MIN_GENES)
keep_loose = np.array([float(meta.get(c, {}).get('coverage', 0) or 0) for c in cells]) > 0

print('cells %d | strict %d | loose %d | overlap %d'
      % (n, keep_strict.sum(), keep_loose.sum(), (keep_strict & keep_loose).sum()))


def cpm(g):
    return np.log1p(got[g] / lib * 1e6)


def ols(x, y):
    nn = len(x)
    mx, my = x.mean(), y.mean()
    sxx = ((x - mx) ** 2).sum()
    if sxx <= 1e-12 or nn < 4:
        return None
    b = ((x - mx) * (y - my)).sum() / sxx
    resid = y - my - b * (x - mx)
    se = math.sqrt((resid ** 2).sum() / (nn - 2) / sxx)
    return b, se, 2 * stats.t.sf(abs(b / se), nn - 2), nn


def pooled(y, keep, positive_only):
    per, sxx_t, sxy_t = [], 0.0, 0.0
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
    meat = sum((((load[m] - mx) * (y[m] - my - b * (load[m] - mx))).sum()) ** 2
               for m, mx, my, sxx in per)
    se = math.sqrt(meat / sxx_t ** 2 * K / (K - 1))
    return b, se, 2 * stats.t.sf(abs(b / se), K - 1), K, int(sum(m.sum() for m, _, _, _ in per))


rows = []
print('\n--- HMGB1 per plate (strict QC) ---')
yH = cpm('HMGB1')
for p_ in sorted(set(pl[keep_strict])):
    m = keep_strict & (pl == p_)
    r_all = ols(load[m], yH[m])
    m2 = m & (load > 0)
    r_pos = ols(load[m2], yH[m2])
    print('%s t=%-4s n=%3d pos=%3d | all: %s | pos: %s'
          % (p_, tm[m][0], m.sum(), int((load[m] > 0).sum()),
             ('b=%7.4f se=%6.4f p=%.4f' % (r_all[0], r_all[1], r_all[2])) if r_all else 'NA',
             ('b=%7.4f se=%6.4f p=%.4f' % (r_pos[0], r_pos[1], r_pos[2])) if r_pos else 'NA'))
    rows.append(('plate', p_, tm[m][0], int(m.sum()), int((load[m] > 0).sum()),
                 r_all[0] if r_all else float('nan'), r_all[1] if r_all else float('nan'),
                 r_all[2] if r_all else float('nan'),
                 r_pos[0] if r_pos else float('nan'), r_pos[1] if r_pos else float('nan'),
                 r_pos[2] if r_pos else float('nan')))

print('\n--- pooled HMGB1 (plate FE, cluster-robust, t df=k-1) ---')
for lab, pos in (('all', False), ('pos', True)):
    r = pooled(yH, keep_strict, pos)
    print('%-4s b=%7.4f se=%6.4f p=%.4f k=%d n=%d' % (lab, r[0], r[1], r[2], r[3], r[4]))
    rows.append(('pooled_HMGB1_' + lab, '', '', '', '', r[0], r[1], r[2], '', '', ''))

print('\n--- 12-gene panel, load>0 cells, plate FE ---')
for g in TARGETS:
    if g not in got:
        continue
    r = pooled(cpm(g), keep_strict, True)
    print('%-9s b=%7.4f se=%6.4f p=%.4f k=%d n=%d' % (g, r[0], r[1], r[2], r[3], r[4]))
    rows.append(('gene_' + g, '', '', '', '', r[0], r[1], r[2], '', r[3], r[4]))

with open(OUT, 'w', encoding='utf-8') as f:
    f.write('kind\tplate_or_gene\ttime\tn\tpos\tb_all\tse_all\tp_all\tb_pos\tse_pos\tp_pos\n')
    for r in rows:
        f.write('\t'.join((('%.6f' % x) if isinstance(x, float) else str(x)) for x in r) + '\n')
print('\nsaved: %s' % OUT)