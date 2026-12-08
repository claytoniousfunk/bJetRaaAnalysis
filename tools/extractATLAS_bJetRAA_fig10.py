#!/usr/bin/env python3
# Extract the ATLAS b-jet R_AA points from Figure 10 (page 22) of arXiv:2204.13530v2
# (vector graphics). Written 2026-10-08; its output is in
# headers/publishedData/ATLAS_bJetRAA_2204_13530.h.
#
# Usage:
#   mutool draw -F trace -o p22trace.xml 2204.13530v2.pdf 22
#   python3 tools/extractATLAS_bJetRAA_fig10.py p22trace.xml out.json
#
# Per panel: axes calibrated by a linear fit of tick marks to their labels; the
# b-jet value is the filled-marker centre, stat. the E1 segments leaving the
# marker, syst. the class-coloured box (green 0-20, red 20-50, blue 50-80), the
# normalization uncertainty the coloured box at unity left of the first bin.
# Inclusive jets (added 2026-10-08): open markers = stroked circles with no
# filled circle at the same spot, syst. the grey (.4 .4 .4) boxes; output under
# "incl <class>".
import sys, json, xml.etree.ElementTree as ET
root = ET.parse(sys.argv[1]).getroot()
def tr(m, x, y): a,b,c,d,e,f = m; return (a*x+c*y+e, b*x+d*y+f)
paths, texts = [], []
for el in root.iter():
    if el.tag in ('fill_path','stroke_path'):
        m = [float(v) for v in el.get('transform').split()]
        pts = []
        for p in el:
            if p.tag in ('moveto','lineto'): pts.append(tr(m, float(p.get('x')), float(p.get('y'))))
            elif p.tag == 'curveto': pts.append(tr(m, float(p.get('x3')), float(p.get('y3'))))
        if pts: paths.append((el.tag, el.get('color'), pts, sum(1 for p in el if p.tag=='curveto')))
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
# panels: frames = long axis lines; use x-axis labels rows (texts "80","100",... sharing a baseline)
import collections
xl = [t for t in texts if t[0] in ('80','100','120','140','160','180','200','220','240','260','280')]
rows = collections.defaultdict(list)
for t in xl: rows[round(t[2])].append(t)
rows = sorted([v for v in rows.values() if len(v) >= 8], key=lambda v: v[0][2])
yl = [t for t in texts if t[0] in ('0.4','0.6','0.8','1','1.2','1.4')]
segs = [(c, p) for k, c, p, nc in paths if k=='stroke_path' and len(p)==2]
def fit(pairs):
    n=len(pairs); sx=sum(a for a,b in pairs); sy=sum(b for a,b in pairs); sxx=sum(a*a for a,b in pairs); sxy=sum(a*b for a,b in pairs)
    k=(n*sxy-sx*sy)/(n*sxx-sx*sx); return k, (sy-k*sx)/n
out = {}
names = ['0-20%','20-50%','50-80%']
for ip, row in enumerate(rows):
    base = row[0][2]
    # x ticks: vertical segments just above this label row
    xt = []
    for t in row:
        cand = [p for c,p in segs if c=='0 0 0' and abs(p[0][0]-p[1][0])<0.05 and abs(p[0][0]-t[1])<2.0 and base-40 < min(p[0][1],p[1][1]) < base and abs(p[0][1]-p[1][1]) < 10]
        if cand: xt.append((min(cand, key=lambda p: abs(p[0][0]-t[1]))[0][0], float(t[0])))
    kx, cx = fit(xt)
    # y labels of this panel: between previous row and this row
    top = rows[ip-1][0][2] if ip > 0 else 0
    ylab = [t for t in yl if top+20 < t[2] < base]
    yt = []
    for t in ylab:
        cand = [p for c,p in segs if c=='0 0 0' and abs(p[0][1]-p[1][1])<0.05 and abs(p[0][0]-p[1][0]) < 12 and t[1] < min(p[0][0],p[1][0]) < t[1]+40 and abs(p[0][1]-(t[2]-0.35*t[3])) < 4]
        if cand: yt.append((min(cand, key=lambda p: abs(p[0][1]-(t[2]-0.35*t[3])))[0][1], float(t[0])))
    ky, cy = fit(yt)
    X = lambda u: kx*u+cx; Y = lambda v: ky*v+cy
    resid = max(abs(X(a)-b) for a,b in xt), max(abs(Y(a)-b) for a,b in yt)
    print(f"panel {names[ip]}: {len(xt)} x ticks, {len(yt)} y ticks, max calib residual x {resid[0]:.3f} GeV y {resid[1]:.4f}")
    ytop, ybot = top+20, base
    # b-jet markers: black filled circles (curves) inside the panel, not in legend (legend markers sit away from data x)
    mk = [(0.5*(min(q[0] for q in p)+max(q[0] for q in p)), 0.5*(min(q[1] for q in p)+max(q[1] for q in p)), max(q[0] for q in p)-min(q[0] for q in p))
          for k,c,p,nc in paths if k=='fill_path' and c=='0 0 0' and nc>0 and ytop < p[0][1] < ybot]
    colr = {'0-20%':'0 .6 0','20-50%':'1 0 0','50-80%':'0 0 1'}[names[ip]]
    boxes = [(min(q[0] for q in p), max(q[0] for q in p), min(q[1] for q in p), max(q[1] for q in p)) for k,c,p,nc in paths if k=='fill_path' and c==colr and ytop < p[0][1] < ybot]
    pts = []
    seen = []
    for (mx, my, d) in sorted(mk):
        if any(abs(mx-a)<0.3 and abs(my-b)<0.3 for a,b in seen): continue
        seen.append((mx, my))
        bx = [b for b in boxes if b[0] <= mx <= b[1] and b[2] <= my <= b[3]]
        if not bx: continue          # legend marker, or inclusive (open) marker
        b = bx[0]
        # stat bar: the segment leaving the marker upward and the one leaving it downward
        # (ROOT draws E1 as two pieces plus zero-length caps); ky < 0, device y grows downward
        vs = [p for c,p in segs if c=='0 0 0' and abs(p[0][0]-p[1][0])<0.05 and abs(p[0][0]-mx)<0.3 and abs(p[0][1]-p[1][1])>0.05 and ytop < min(p[0][1],p[1][1]) and max(p[0][1],p[1][1]) < ybot]
        up = [min(p[0][1],p[1][1]) for p in vs if abs(max(p[0][1],p[1][1]) - (my - d/2)) < 1.0]
        dn = [max(p[0][1],p[1][1]) for p in vs if abs(min(p[0][1],p[1][1]) - (my + d/2)) < 1.0]
        edges = [80.7, 95.0, 113.4, 142.3, 200.0, 290.0]   # paper text + bin centres (markers sit at the centres)
        ib = min(range(5), key=lambda i: abs(0.5*(edges[i]+edges[i+1]) - X(mx)))
        if abs(0.5*(edges[ib]+edges[ib+1]) - X(mx)) > 0.5: continue    # legend marker
        pts.append(dict(ptLo=edges[ib], ptHi=edges[ib+1], pt=X(mx), raa=Y(my),
                        statHi=(Y(min(up)) - Y(my)) if up else 0., statLo=(Y(my) - Y(max(dn))) if dn else 0.,
                        sysHi=Y(b[2]) - Y(my), sysLo=Y(my) - Y(b[3])))
    # normalization (TAA + luminosity) box at unity, left of the first bin
    nb = [b for b in boxes if X(b[1]) < 80.7]
    if nb:
        b = nb[0]; print("  normalization box at unity: %.3f - %.3f (x %.1f-%.1f GeV)" % (Y(b[3]), Y(b[2]), X(b[0]), X(b[1])))
        out.setdefault('norm', {})[names[ip]] = [Y(b[3]), Y(b[2])]
    out[names[ip]] = pts
    # ---- inclusive jets: open circles (stroke, no fill at the same centre), grey boxes
    filled = [(a, b) for a, b, d in mk]
    om = [(0.5*(min(q[0] for q in p)+max(q[0] for q in p)), 0.5*(min(q[1] for q in p)+max(q[1] for q in p)), max(q[0] for q in p)-min(q[0] for q in p))
          for k,c,p,nc in paths if k=='stroke_path' and c=='0 0 0' and nc>0 and ytop < p[0][1] < ybot]
    gbox = [(min(q[0] for q in p), max(q[0] for q in p), min(q[1] for q in p), max(q[1] for q in p)) for k,c,p,nc in paths if k=='fill_path' and c=='.4 .4 .4' and ytop < p[0][1] < ybot]
    ipts = []; seen = []
    near = lambda L, x, y: sum(1 for a,b in L if abs(x-a)<0.3 and abs(y-b)<0.3)
    oms = [(a, b) for a, b, d in om]
    for (mx, my, d) in sorted(om):
        # b-jet markers are fills only and inclusive markers outlines only (each drawn
        # twice in the PDF), so every outline is inclusive -- at 50-80%, 87.9 GeV the
        # two coincide to 0.04 pt, both at 0.873
        if any(abs(mx-a)<0.3 and abs(my-b)<0.3 for a,b in seen): continue
        seen.append((mx, my))
        bx = [b for b in gbox if b[0] <= mx <= b[1] and b[2] <= my <= b[3]]
        if not bx: continue
        b = bx[0]
        vs = [p for c,p in segs if c=='0 0 0' and abs(p[0][0]-p[1][0])<0.05 and abs(p[0][0]-mx)<0.3 and abs(p[0][1]-p[1][1])>0.05 and ytop < min(p[0][1],p[1][1]) and max(p[0][1],p[1][1]) < ybot]
        up = [min(p[0][1],p[1][1]) for p in vs if abs(max(p[0][1],p[1][1]) - (my - d/2)) < 1.0]
        dn = [max(p[0][1],p[1][1]) for p in vs if abs(min(p[0][1],p[1][1]) - (my + d/2)) < 1.0]
        edges = [80.7, 95.0, 113.4, 142.3, 200.0, 290.0]
        ib = min(range(5), key=lambda i: abs(0.5*(edges[i]+edges[i+1]) - X(mx)))
        if abs(0.5*(edges[ib]+edges[ib+1]) - X(mx)) > 0.5: continue
        # inclusive stat. bars stay inside the marker (radius 0.023 in R_AA): none is
        # drawn, and the segments found here belong to the b-jet bars -> stat < radius
        ipts.append(dict(ptLo=edges[ib], ptHi=edges[ib+1], pt=X(mx), raa=Y(my),
                         statBelow=abs(ky)*d/2,
                         sysHi=Y(b[2]) - Y(my), sysLo=Y(my) - Y(b[3])))
    out['incl ' + names[ip]] = ipts
    for q in ipts: print("  incl pT %6.1f  RAA %.3f  stat < %.3f  sys +%.3f/-%.3f" % (q['pt'], q['raa'], q['statBelow'], q['sysHi'], q['sysLo']))
    # any filled box left of the first bin, whatever its colour (normalization boxes)
    for k,c,p,nc in paths:
        if k != 'fill_path' or not (ytop < p[0][1] < ybot): continue
        x0 = min(q[0] for q in p); x1 = max(q[0] for q in p)
        if X(x1) < 80.7 and X(x0) > 60: print("  box left of 80.7 GeV: colour %s, R_AA %.3f-%.3f, x %.1f-%.1f" % (c, Y(max(q[1] for q in p)), Y(min(q[1] for q in p)), X(x0), X(x1)))
    for q in pts: print("  pT %6.1f [%5.1f,%5.1f]  RAA %.3f  stat +%.3f/-%.3f  sys +%.3f/-%.3f" % (q['pt'], q['ptLo'], q['ptHi'], q['raa'], q['statHi'], q['statLo'], q['sysHi'], q['sysLo']))
json.dump(out, open(sys.argv[2], 'w'), indent=1)

