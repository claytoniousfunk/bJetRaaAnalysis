#!/usr/bin/env python3
# ATLAS inclusive-jet R_AA (PLB 790 (2019) 108, arXiv:1805.05635, HEPData ins1673184
# v1; anti-kt R = 0.4, |y| < 2.8) merged from its eight 10% classes into the
# 0-20 / 20-50 / 50-80% classes of the ATLAS b-jet paper (arXiv:2204.13530), for
# plotInclRZ_ATLASCent_vsATLAS_PF.C. Written 2026-10-09; output
# headers/publishedData/ATLAS_inclJetRAA_PLB790_mergedCent.h.
#
# Input: the YAML submission, rootFiles/HEPData/HEPData-ins1673184-v1-yaml/
#   raa_c<k>_y0.yaml   R_AA in class k = 0..7 (0-10 .. 70-80%), Tables 19-26
#   Npart_Taa.yaml     <T_AA> per class, Table 1
#   ppCrossX_y0.yaml   pp d2sigma/dpTdy, |y| < 2.8, Table 2 (weights only)
#
# Merging, a DERIVED quantity (not published by ATLAS):
#  1. Common bins. The classes do not share pT bins (central starts at 100 GeV,
#     peripheral at 50; above ~250 GeV some classes have wider bins). A merged
#     class uses the edges every member class has, over the pT range they all
#     cover. Each member's sub-bins inside a common bin are averaged weighted by
#     the pp cross-section in each sub-bin (the yield-weighted R_AA), the pp
#     spectrum log-log interpolated between its bin centres.
#  2. Classes. Every 10% class holds the same number of MinBias events, so
#     R_AA(merged) = sum_k <T_AA>_k R_AA,k / sum_k <T_AA>_k   (the definition
#     N_jet / (N_evt <T_AA> sigma_pp) applied to the union).
#  Uncertainties: stat. in quadrature; sys. (asymmetric), the T_AA and the
#  luminosity terms linearly, i.e. fully correlated across pT sub-bins and
#  classes (conservative; the HEPData record gives no sys. correlations).
#  T_AA and luminosity are returned separately as the normalization (relative,
#  pT-independent to < 0.3%, the mean over bins is quoted).
#
# Usage: python3 -I tools/mergeATLAS_PLB790_RAA.py rootFiles/HEPData/HEPData-ins1673184-v1-yaml out.h [merged|10pct]
#   10pct (added 2026-10-09): the eight 10% classes as published, no merging, into
#   headers/publishedData/ATLAS_inclJetRAA_PLB790_10pct.h (namespace atlasInclPLB790_10pct)
#   ours (added 2026-11-09): merged into OUR coarse classes 0-10 / 10-30 / 30-50 / 50-80%,
#   into headers/publishedData/ATLAS_inclJetRAA_PLB790_ourCent.h (namespace
#   atlasInclPLB790_ourCent), for inclusiveJetRAA_PF.C
import sys, re, math

def parse(path):
    """values with their errors, and the bins of the first independent variable"""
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
TAA = [p['v'] for p in parse(f'{d}/Npart_Taa.yaml')[0][0]]
ppDep, ppBins = parse(f'{d}/ppCrossX_y0.yaml')
ppX = [math.sqrt(lo*hi) for lo, hi in ppBins]; ppY = [p['v'] for p in ppDep[0]]
def ppAt(x):   # log-log interpolation / extrapolation
    i = max([j for j in range(len(ppX)) if ppX[j] <= x], default=0)
    i = min(i, len(ppX) - 2)
    s = math.log(ppY[i+1]/ppY[i])/math.log(ppX[i+1]/ppX[i])
    return ppY[i]*(x/ppX[i])**s
def ppInt(lo, hi, n=50):
    h = (hi - lo)/n
    return sum(ppAt(lo + (j + 0.5)*h) for j in range(n))*h

cls = []
for k in range(8):
    dep, bins = parse(f'{d}/raa_c{k}_y0.yaml')
    pts = []
    for p in dep[0]:
        e = p['err']
        pts.append(dict(v=p['v'], sHi=e['sys'][1], sLo=-e['sys'][0], st=e['stat'],
                        taa=e['sys TAA uncertainty'], lumi=e['sys luminosity uncertainty']))
    cls.append((bins, pts))

mode = sys.argv[3] if len(sys.argv) > 3 else 'merged'
if mode == 'merged': merged = {'0-20%': [0, 1], '20-50%': [2, 3, 4], '50-80%': [5, 6, 7]}
elif mode == 'ours': merged = {'0-10%': [0], '10-30%': [1, 2], '30-50%': [3, 4], '50-80%': [5, 6, 7]}
else: merged = {f'{10*k}-{10*k+10}%': [k] for k in range(8)}   # one member: the published values
ns = {'merged': 'atlasInclPLB790', 'ours': 'atlasInclPLB790_ourCent'}.get(mode, 'atlasInclPLB790_10pct')
out = []
for name, mem in merged.items():
    edgeSets = [set([b[0] for b in cls[k][0]] + [cls[k][0][-1][1]]) for k in mem]
    lo = max(cls[k][0][0][0] for k in mem); hi = min(cls[k][0][-1][1] for k in mem)
    edges = sorted(e for e in set.intersection(*edgeSets) if lo <= e <= hi)
    rows = []
    for a, b in zip(edges[:-1], edges[1:]):
        wT = sum(TAA[k] for k in mem)
        r = dict(v=0., sHi=0., sLo=0., st2=0., taa=0., lumi=0.)
        for k in mem:
            sub = [(bb, p) for bb, p in zip(*cls[k]) if bb[0] >= a - 1e-6 and bb[1] <= b + 1e-6]
            wpp = [ppInt(*bb) for bb, _ in sub]; W = sum(wpp)
            f = TAA[k]/wT
            for (bb, p), w in zip(sub, wpp):
                g = f*w/W
                r['v'] += g*p['v']; r['sHi'] += g*p['sHi']; r['sLo'] += g*p['sLo']
                r['st2'] += (g*p['st'])**2; r['taa'] += g*p['taa']; r['lumi'] += g*p['lumi']
        rows.append((a, b, r))
    out.append((name, mem, rows))
    print(name, 'members', [f'{10*k}-{10*k+10}%' for k in mem])
    for a, b, r in rows:
        print(f'  {a:5.0f}-{b:5.0f}  {r["v"]:.4f}  stat {math.sqrt(r["st2"]):.4f}  sys +{r["sHi"]:.4f} -{r["sLo"]:.4f}  TAA {r["taa"]:.4f}  lumi {r["lumi"]:.4f}')

nMax = max(len(rows) for _, _, rows in out)
with open(sys.argv[2], 'w') as h:
    h.write('''#pragma once
// ATLAS inclusive-jet R_AA, PLB 790 (2019) 108 (arXiv:1805.05635), HEPData
// ins1673184 v1, anti-kt R = 0.4, |y| < 2.8, %s
// GENERATED by tools/mergeATLAS_PLB790_RAA.py from
// rootFiles/HEPData/HEPData-ins1673184-v1-yaml/ (2026-10-09); read its header for
// the method: <T_AA>-weighted class average, pp-cross-section-weighted pT
// sub-bins, sys. / T_AA / luminosity linear (fully correlated), stat. quadrature.
// Bins: the edges common to the member classes (ATLAS's own, 79 / 89 / 100 / 112 ...).
// normTAA / normLumi: absolute uncertainties on each point, the box at unity in
// the ATLAS figures; not in sysHi / sysLo.

namespace %s {

const int nCls = %d;
const char *clsLabel[nCls] = {%s};
const int nPt[nCls] = {%s};
const int nPtMax = %d;
''' % (("MERGED from the eight 10%% classes\n// into 0-20 / 20-50 / 50-80%% -- a derived quantity, not published by ATLAS." if mode == 'merged' else
       "MERGED from the eight 10%% classes\n// into 0-10 / 10-30 / 30-50 / 50-80%% (our coarse classes) -- a derived quantity, not published by ATLAS." if mode == 'ours' else "the eight 10%% classes AS PUBLISHED\n// (each 'merged' class has one member, so the values are copied unchanged).").replace('%%','%'), ns, len(out), ', '.join(f'"{n}"' for n, _, _ in out), ', '.join(str(len(r)) for _, _, r in out), nMax))
    def block(cname, f, pad, nfmt):
        h.write(f'const double {cname}[nCls][nPtMax{pad}] = {{\n')
        lines = []
        for _, _, rows in out:
            vals = [f(row) for row in rows]
            if pad: vals.append(rows[-1][1])
            vals += [0.]*((nMax + (1 if pad else 0)) - len(vals))
            lines.append('  {' + ', '.join(nfmt % v for v in vals) + '}')
        h.write(',\n'.join(lines) + '};\n')
    block('ptEdges', lambda row: row[0], ' + 1', '%.0f')
    block('raa',   lambda row: row[2]['v'], '', '%.4f')
    block('stat',  lambda row: math.sqrt(row[2]['st2']), '', '%.4f')
    block('sysHi', lambda row: row[2]['sHi'], '', '%.4f')
    block('sysLo', lambda row: row[2]['sLo'], '', '%.4f')
    block('normTAA',  lambda row: row[2]['taa'], '', '%.4f')
    block('normLumi', lambda row: row[2]['lumi'], '', '%.4f')
    h.write(f'\n}} // namespace {ns}\n')
print('wrote', sys.argv[2])
