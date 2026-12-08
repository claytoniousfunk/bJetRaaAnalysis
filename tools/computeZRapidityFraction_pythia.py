"""f_y = fraction of pp -> Z/gamma* -> mumu (60 < m < 120 GeV, Born) at 5.02 TeV with |y_Z| < 2.1,
the pp |y_Z| < 2.1 fraction used by headers/publishedData/CMS_ZYield_5p02TeV.h (fYpp) to put the
published pp total cross section into the phase space of the published PbPb Z yields.

Pythia 8 (PyPI pythia8mc, venv ~/Programs/pythia8venv), internal PDF set PDF:pSet, LO matrix
element, ISR on (boson pT), QED FSR off on leptons (Born leptons), no MPI / hadronization.
Validation printed alongside:
  A_fid = both muons pT > 25, |eta| < 2.4 over all (CMS pp fiducial region; published 319.8/669 = 0.478)
  A_HI  = both muons pT > 20, |eta| < 2.4 given |y_Z| < 2.1 (PbPb paper dimuon acceptance 0.68)

2026-11-09, 500k events per set: NLO / NNLO sets (9 CTEQ66, 15 / 16 NNPDF2.3 NLO / NNLO,
19 / 20 NNPDF3.1 NLO / NNLO, 21 / 22 NNPDF3.1sx) f_y = 0.759-0.765 (stat 0.0006), A_fid
0.481-0.485 (published 0.478), A_HI 0.689-0.691. LO sets 13 / 17: 0.735 / 0.753.

usage: ~/Programs/pythia8venv/bin/python -I computeZRapidityFraction_pythia.py <pSet> <nEvents> <seed>
"""
import sys, math
import pythia8mc as p8

pset, nev, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
py = p8.Pythia("", False)
for s in ["Beams:eCM = 5020.", "WeakSingleBoson:ffbar2gmZ = on", "23:onMode = off", "23:onIfAny = 13",
          "PhaseSpace:mHatMin = 60.", "PhaseSpace:mHatMax = 120.",
          f"PDF:pSet = {pset}", "PartonLevel:MPI = off", "HadronLevel:all = off",
          "TimeShower:QEDshowerByL = off", "SpaceShower:QEDshowerByL = off",
          "Random:setSeed = on", f"Random:seed = {seed}", "Next:numberCount = 0"]:
    py.readString(s)
py.init()
n = ny = nfid = nyHI = nHI = 0
for _ in range(nev):
    if not py.next(): continue
    ev = py.event
    iz = -1
    for i in range(ev.size()):
        if ev[i].id() == 23: iz = i
    if iz < 0: continue
    iz = ev[iz].iBotCopyId()
    d1, d2 = ev[iz].daughter1(), ev[iz].daughter2()
    mus = [ev[j] for j in range(d1, d2 + 1) if abs(ev[j].id()) == 13]
    if len(mus) != 2: continue
    n += 1
    y = ev[iz].y()
    inY = abs(y) < 2.1
    ny += inY
    pt = [m.pT() for m in mus]; eta = [m.eta() for m in mus]
    if min(pt) > 25 and max(abs(e) for e in eta) < 2.4: nfid += 1
    if inY:
        nyHI += 1
        if min(pt) > 20 and max(abs(e) for e in eta) < 2.4: nHI += 1
pdf = pset
sig = py.infoPython().sigmaGen() * 1e9  # mb -> pb
f = ny / n; e = math.sqrt(f * (1 - f) / n)
print(f"pSet {pdf:2d}  n {n}  sigma_LO(Z->mumu) {sig:7.1f} pb  f_y {f:.4f} +- {e:.4f}  "
      f"A_fid(25,2.4) {nfid/n:.4f}  A_HI(20,2.4 | |y|<2.1) {nHI/nyHI:.4f}")
