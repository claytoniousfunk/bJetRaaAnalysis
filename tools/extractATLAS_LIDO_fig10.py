#!/usr/bin/env python3
# Extract the LIDO model bands (b-jets and light-jets) from Figure 10 (page 22) of
# arXiv:2204.13530v2 (vector graphics). Written 2026-10-15; its output is in
# headers/publishedData/LIDO_RAA_ATLAS_2204_13530.h. No HEPData record exists for
# the ATLAS paper (INSPIRE 2663988) or the LIDO papers, checked 2026-10-15.
#
# Usage:
#   mutool draw -F trace -o p22trace.xml 2204.13530v2.pdf 22
#   python3 tools/extractATLAS_LIDO_fig10.py p22trace.xml out.json
#
# Per panel: axes calibrated as in extractATLAS_bJetRAA_fig10.py (tick marks vs
# labels, linear fit). Each band is one closed filled polygon, alpha .5:
# LIDO b-jets '.4 0 .4', LIDO light-jets '0 .4 .8' (legend order). The polygon
# runs along one edge in increasing x and back along the other; per vertex x
# both edges are reported. Caption: lower edge mu_min = 1.3 piT, upper 1.8 piT.
#
# Figure 11 (page 23, the b / inclusive R_AA ratio), added 2026-10-15: third
# argument "fig11". One LIDO band per panel ('.4 0 .4', "LIDO model"), the model's
# b-jet / light-jet ratio. Its caption does not say which mu_min each edge is, so
# the edges are reported as lower / upper envelope (min / max), not by identity.
#   mutool draw -F trace -o p23trace.xml 2204.13530v2.pdf 23
#   python3 tools/extractATLAS_LIDO_fig10.py p23trace.xml out.json fig11
import sys, json, collections, xml.etree.ElementTree as ET
root = ET.parse(sys.argv[1]).getroot()
fig11 = len(sys.argv) > 3 and sys.argv[3] == 'fig11'
def tr(m, x, y): a,b,c,d,e,f = m; return (a*x+c*y+e, b*x+d*y+f)
paths, texts = [], []
for el in root.iter():
    if el.tag in ('fill_path','stroke_path'):
        m = [float(v) for v in el.get('transform').split()]
        pts = []
        for p in el:
            if p.tag in ('moveto','lineto'): pts.append(tr(m, float(p.get('x')), float(p.get('y'))))
            elif p.tag == 'curveto': pts.append(tr(m, float(p.get('x3')), float(p.get('y3'))))
        if pts: paths.append((el.tag, el.get('color'), pts))
    elif el.tag == 'fill_text':
        m = [float(v) for v in el.get('transform').split()]
        for sp in el:
            trm = [float(v) for v in sp.get('trm').split()]; size = trm[0]
            gs = list(sp); s = ''.join(g.get('unicode') for g in gs)
            if not gs: continue
            w = float(gs[-1].get('x')) + float(gs[-1].get('adv'))*size
            x0, y0 = tr(m, float(gs[0].get('x')), 0.)
            x1, _ = tr(m, w, 0.)
            texts.append((s, 0.5*(x0+x1), y0, size*abs(m[0])))
xl = [t for t in texts if t[0] in ('80','100','120','140','160','180','200','220','240','260','280')]
rows = collections.defaultdict(list)
for t in xl: rows[round(t[2])].append(t)
rows = sorted([v for v in rows.values() if len(v) >= 8], key=lambda v: v[0][2])
yl = [t for t in texts if t[0] in (('0.6','0.8','1','1.2','1.4','1.6','1.8') if fig11 else ('0.4','0.6','0.8','1','1.2','1.4'))]
segs = [(c, p) for k, c, p in paths if k=='stroke_path' and len(p)==2]
def fit(pairs):
    n=len(pairs); sx=sum(a for a,b in pairs); sy=sum(b for a,b in pairs); sxx=sum(a*a for a,b in pairs); sxy=sum(a*b for a,b in pairs)
    k=(n*sxy-sx*sy)/(n*sxx-sx*sx); return k, (sy-k*sx)/n
names = ['0-20%','20-50%','50-80%']
bands = {'ratio': '.4 0 .4'} if fig11 else {'b': '.4 0 .4', 'light': '0 .4 .8'}
out = {}
for ip, row in enumerate(rows):
    base = row[0][2]
    xt = []
    for t in row:
        cand = [p for c,p in segs if c=='0 0 0' and abs(p[0][0]-p[1][0])<0.05 and abs(p[0][0]-t[1])<2.0 and base-40 < min(p[0][1],p[1][1]) < base and abs(p[0][1]-p[1][1]) < 10]
        if cand: xt.append((min(cand, key=lambda p: abs(p[0][0]-t[1]))[0][0], float(t[0])))
    kx, cx = fit(xt)
    top = rows[ip-1][0][2] if ip > 0 else 0
    yt = []
    for t in [t for t in yl if top+20 < t[2] < base]:
        cand = [p for c,p in segs if c=='0 0 0' and abs(p[0][1]-p[1][1])<0.05 and abs(p[0][0]-p[1][0]) < 12 and t[1] < min(p[0][0],p[1][0]) < t[1]+40 and abs(p[0][1]-(t[2]-0.35*t[3])) < 4]
        if cand: yt.append((min(cand, key=lambda p: abs(p[0][1]-(t[2]-0.35*t[3])))[0][1], float(t[0])))
    ky, cy = fit(yt)
    X = lambda u: kx*u+cx; Y = lambda v: ky*v+cy
    print(f"panel {names[ip]}: {len(xt)} x ticks, {len(yt)} y ticks, residual x {max(abs(X(a)-b) for a,b in xt):.3f} GeV, y {max(abs(Y(a)-b) for a,b in yt):.4f}")
    for key, col in bands.items():
        poly = [p for k,c,p in paths if k=='fill_path' and c==col and len(p) > 20 and top+20 < min(q[1] for q in p) and max(q[1] for q in p) < base]
        assert len(poly) == 1, (names[ip], key, len(poly))
        P = poly[0]
        # split at the x turning point: forward edge, then the return edge
        i = max(range(len(P)), key=lambda j: P[j][0])
        fwd = P[:i+1]; ret = P[i:] if P[-1] != P[0] else P[i:-1]
        if abs(ret[-1][0] - P[0][0]) < 1e-3: pass
        e1 = {round(X(x), 2): Y(y) for x, y in fwd}
        e2 = {round(X(x), 2): Y(y) for x, y in ret}
        xs = sorted(set(e1) & set(e2))
        # drop the frame-clip vertices (first / last x): the model nodes are 75..260 GeV
        xs = xs[1:-1]
        # edges kept by identity, not min/max (they touch in 50-80%): the edge higher
        # at the first node is mu_min = 1.8 piT (weaker coupling, less suppression)
        if fig11:
            lo = [min(e1[x], e2[x]) for x in xs]; hi = [max(e1[x], e2[x]) for x in xs]
            cross = any((e1[x] - e2[x])*(e1[xs[0]] - e2[xs[0]]) < 0 for x in xs)
            print(f"  {key:5s}: {len(xs)} nodes {xs[0]:.1f}-{xs[-1]:.1f} GeV; edges cross: {cross}")
            for x, a, b in zip(xs, lo, hi): print(f"     {x:7.2f}  lo {a:.3f}  hi {b:.3f}")
            out.setdefault(names[ip], {})[key] = dict(pt=xs, lo=lo, hi=hi)
            continue
        if e1[xs[0]] < e2[xs[0]]: e1, e2 = e2, e1
        hi = [e1[x] for x in xs]; lo = [e2[x] for x in xs]
        print(f"  {key:5s}: {len(xs)} nodes {xs[0]:.1f}-{xs[-1]:.1f} GeV; unmatched {len(set(e1)^set(e2))}")
        for x, a, b in zip(xs, lo, hi): print(f"     {x:7.2f}  1.3piT {a:.3f}  1.8piT {b:.3f}")
        out.setdefault(names[ip], {})[key] = dict(pt=xs, mu13=lo, mu18=hi)
json.dump(out, open(sys.argv[2], 'w'), indent=1)
