#!/usr/bin/env python3
# ATLAS inclusive-jet R_CP of 0-20 and 20-50% over a 50-80% baseline (2026-11-01, user; copy of
# makeATLAS_PLB790_RCP.py, which has the 10% classes over 60-80%), built from PLB 790 (2019) 108
# (arXiv:1805.05635, HEPData ins1673184 v1; anti-kt R = 0.4, |y| < 2.8), for
# plotInclRCP_ATLASCent_vsATLAS_PF.C. ATLAS published no R_CP for
# this baseline; this is a DERIVED quantity.
#
# Input: rootFiles/HEPData/HEPData-ins1673184-v1-yaml/
#   jetYields_c<k>_y0.yaml   (1/<T_AA>)(1/N_evt) d2N/dpT dy per 10% class k = 0..7 (Fig. 3)
#   Npart_Taa.yaml           <T_AA> and its uncertainty per class (Table 1)
# All eight classes share the yields' pT bins (79-100, 100-126, 126-158, ...).
#
# R_CP(c) = Yhat_c / Yhat_50-80, Yhat = the T_AA-normalized yield. Every merged class
#   is its 10% members with equal event counts: Yhat = sum T_k Yhat_k / sum T_k.
# Uncertainties, relative:
#   stat.  quadrature of the class and the baseline (60-70 / 70-80 in quadrature)
#   sys.   quadrature of the class and the baseline, the baseline's two members
#          linear (as mergeATLAS_PLB790_RAA.py). The record gives no sys. breakdown
#          or centrality correlations, so the parts that cancel in an R_CP (most of
#          the JES / JER) cannot be removed: CONSERVATIVE.
#   norm.  <T_AA> of the class (+) of the baseline (members linear), the box at
#          unity; no luminosity term (the same PbPb data on both sides).
# Output: a header with the layout of ATLAS_inclJetRAA_PLB790_10pct.h (namespace
#   atlasInclPLB790_RCP50to80, field raa = R_CP, normLumi = 0), classes 0-20, 20-50%.
#
# Usage: python3 -I tools/makeATLAS_PLB790_RCP.py rootFiles/HEPData/HEPData-ins1673184-v1-yaml headers/publishedData/ATLAS_inclJetRCP_PLB790_50to80.h
import sys, re, math

def parse(path):
    """values with their errors, and the bins of the first independent variable
    (copied from mergeATLAS_PLB790_RAA.py, which runs on import)"""
    lines = open(path).read().split('\n')
    dep, ind, cur, mode = [], [], None, None
    for ln in lines:
        if ln.startswith('dependent_variables'): mode = 'dep'; continue
        if ln.startswith('independent_variables'): mode = 'ind'; continue
        if mode == 'dep':
            if re.match(r'^- header', ln): dep.append([]); continue
            if re.match(r'^  - errors:', ln) or re.match(r'^  - value:', ln):
                cur = {'err': {}}; dep[-1].append(cur)
            m = re.search(r"asymerror: \{minus: ([-0-9.eE]+), plus: ([-0-9.eE]+)\}", ln)
            if m: cur['_asym'] = (float(m.group(1)), float(m.group(2))); continue
            m = re.search(r"label: (.+)$", ln)
            if m and '_asym' in cur and 'symerror' not in ln:
                cur['err'][m.group(1).strip()] = cur.pop('_asym'); continue
            m = re.search(r"\{label: ([^,]+), symerror: ([-0-9.eE]+)\}", ln)
            if m: cur['err'][m.group(1).strip()] = float(m.group(2)); continue
            m = re.search(r"\{symerror: ([-0-9.eE]+)\}", ln)
            if m: cur['err']['sym'] = float(m.group(1)); continue
            m = re.match(r"^\s+value: ([-0-9.eE]+)", ln)
            if m: cur['v'] = float(m.group(1))
        elif mode == 'ind':
            m = re.search(r"high: ([0-9.]+), low: ([0-9.]+)", ln)
            if m: ind.append((float(m.group(2)), float(m.group(1))))
    return dep, ind

d = sys.argv[1]
taaDep = parse(f'{d}/Npart_Taa.yaml')[0][0]
T = [p['v'] for p in taaDep]; dT = [p['err']['sym'] for p in taaDep]
Y = []   # per class: {(lo, hi): (v, stat, sysHi, sysLo)}
for k in range(8):
    dep, ind = parse(f'{d}/jetYields_c{k}_y0.yaml')
    m = {}
    for (lo, hi), p in zip(ind, dep[0]):
        mi, pl = p['err']['sys']
        m[(round(lo), round(hi))] = (p['v'], p['err']['stat'], pl, -mi)
    Y.append(m)

# merged class = <T_AA>-weighted mean of its 10% members (equal event counts)
def merge(ks):
    w = sum(T[k] for k in ks); m = {}
    for b in Y[ks[0]]:
        if any(b not in Y[k] for k in ks): continue
        v = sum(T[k]*Y[k][b][0] for k in ks)/w
        st = math.sqrt(sum((T[k]*Y[k][b][1])**2 for k in ks))/w
        m[b] = (v, st, sum(T[k]*Y[k][b][2] for k in ks)/w, sum(T[k]*Y[k][b][3] for k in ks)/w)
    return m, sum(dT[k] for k in ks)/w

base, normBase = merge([5, 6, 7])   # 50-80%
labels = ['0-20%', '20-50%']
out = []
for k, ks in enumerate([[0, 1], [2, 3, 4]]):
    m, nC = merge(ks)
    rows = []
    normRel = math.hypot(nC, normBase)
    for b in sorted(m):
        if b not in base or b[1] > 631: continue
        c, p = m[b], base[b]
        if c[0] <= 0 or p[0] <= 0: continue
        r = c[0]/p[0]
        rows.append((b[0], b[1], r, r*math.hypot(c[1]/c[0], p[1]/p[0]),
                     r*math.hypot(c[2]/c[0], p[2]/p[0]), r*math.hypot(c[3]/c[0], p[3]/p[0]), r*normRel))
    out.append(rows)
    print(labels[k], f'norm {100*normRel:.1f}%')
    for a, b, r, st, sh, sl, n in rows:
        print(f'  {a:4.0f}-{b:4.0f}  R_CP {r:.3f}  stat {st:.3f}  sys +{sh:.3f} -{sl:.3f}')

nMax = max(len(r) for r in out)
with open(sys.argv[2], 'w') as h:
    h.write(f'''#pragma once
// ATLAS inclusive-jet R_CP over 50-80%, DERIVED from PLB 790 (2019) 108
// (arXiv:1805.05635), HEPData ins1673184 v1, anti-kt R = 0.4, |y| < 2.8: the
// T_AA-normalized jet yields (Fig. 3) of 0-20 and 20-50% over 50-80% (10% classes
// T_AA-weighted). GENERATED by tools/makeATLAS_PLB790_RCP50.py (2026-11-01);
// read its header for the uncertainties (stat. / sys. in quadrature between class
// and baseline: conservative, no sys. correlations published). Field raa = R_CP;
// normTAA = <T_AA> class (+) baseline, absolute; normLumi = 0.

namespace atlasInclPLB790_RCP50to80 {{

const int nCls = {len(out)};
const char *clsLabel[nCls] = {{{', '.join(f'"{l}"' for l in labels)}}};
const int nPt[nCls] = {{{', '.join(str(len(r)) for r in out)}}};
const int nPtMax = {nMax};
''')
    def block(name, f, pad, fmt):
        h.write(f'const double {name}[nCls][nPtMax{" + 1" if pad else ""}] = {{\n')
        lines = []
        for rows in out:
            vals = [f(r) for r in rows]
            if pad: vals.append(rows[-1][1])
            vals += [0.]*(nMax + (1 if pad else 0) - len(vals))
            lines.append('  {' + ', '.join(fmt % v for v in vals) + '}')
        h.write(',\n'.join(lines) + '};\n')
    block('ptEdges', lambda r: r[0], True, '%.0f')
    block('raa', lambda r: r[2], False, '%.4f')
    block('stat', lambda r: r[3], False, '%.4f')
    block('sysHi', lambda r: r[4], False, '%.4f')
    block('sysLo', lambda r: r[5], False, '%.4f')
    block('normTAA', lambda r: r[6], False, '%.4f')
    block('normLumi', lambda r: 0., False, '%.4f')
    h.write('\n}\n')
print('wrote', sys.argv[2])
