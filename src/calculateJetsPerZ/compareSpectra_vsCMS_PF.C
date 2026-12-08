// Our nominal inclusive-jet SPECTRA against the published CMS inclusive-jet measurements at 5.02 TeV
// (2026-12-01 group meeting, user: "my measured spectra against other cms studies that use pp and PbPb
// inclusive jet spectra and quantify any differences"). Extends compareSpectra_vsCMS_HIN18014_PF.C
// (same conversion of our jets per Z, same bin-integral fits), which is kept as it was.
//
//  pp   CMS SMP-21-009 (JHEP 01 (2025) 011; 2015 pp, 27.4 pb^-1, R = 0.4, four |y| slices to 2, 64-846 GeV)
//       -> CMS_inclJetXsecPP_SMP21009.h. DRAWN as the published points only (since 2026-12-01, user): per unit y
//       over |y| < 1.5 = mean of the three central slices, on their bins 84-114-153-196-245-395-507 (245-395 an
//       exact merge of each slice's bins). Ours (|eta| < 1.6, not changeable without a rerun) moved onto those
//       bins with a cubic bin-integral fit; since 2026-12-03 (user) the top panel also draws ours on those bins (the ratio's
//       numerator, open squares), not on our own binning. CMS HIN-18-014 pp (2015, the SAME 27.4 pb^-1 data set as SMP-21-009, |eta| < 2): its bins do not tile SMP's, so in
//       the ratio panel it is divided by the SMP |y| < 1.5 slice fits integrated over each HIN bin (user, 2026-12-01). The SMP slice FITS (ln(dsigma/dpT) cubic in ln pT, 64-507 GeV) remain only for the
//       HIN-18-014 eta factor (etaCorr = true) and a printout: per unit y over |y| < 1.6 = [0.5 (f0 + f1 + f2)
//       + 0.1 f(1.55)] / 1.6, f(1.55) linear in |y| between the 1-1.5 and 1.5-2 slice centres.
//  PbPb CMS HIN-18-014 (JHEP 05 (2021) 284; 2015 PbPb, 404 ub^-1, NOT our 2018 data; corrected 2026-12-01), per <T_AA> N_evt, 0-10 / 10-30 / 30-50 /
//       50-90%, our 50-80% compared with their 50-90%. Ours moved onto their bins with the quadratic
//       bin-integral fit of compareSpectra_vsCMS_HIN18014_PF.C.
//  eta  HIN-18-014 is |eta| < 2; ours |eta| < 1.6. Their spectra are multiplied by the MEASURED pp ratio
//       (per unit y over |y| < 1.6) / (over |y| < 2) of SMP-21-009 integrated over each of their bins (the same
//       factor for PbPb: assumes R_AA flat in |y| below 2). Cancels in R_AA.
//  T_AA COMMON TABLE for both sides (2026-12-01, user): the CMS Glauber 5 TeV PbPb TWiki table,
//       CMS_Glauber5TeV_TAA.h. Ours divided by its 0-10 / 10-30 / 30-50 / 50-80% values; the CMS per-T_AA
//       values multiplied by their Table 1 <T_AA> and divided by the table's value for their class (0-10, 10-30,
//       30-50: within 3.5%; 50-90%: 0.440 -> 0.5803).
//       Also in the CMS R_AA. Their 50-90% is still compared with our 50-80%.
//
// Ours: deck file h_nom_<sys>_incl (unfolded jets per Z, published N_Z) x N_Z / L (pp: sigma_Z f_y) or the
//   class's published Z yield per T_AA (PbPb), / bin width / 3.2. Errors: ours stat. (bars) and total syst.
//   (boxes), normalization apart (pp 1.6%, PbPb 3.6-7.4%, printed); CMS total (stat (+) syst) as a band.
//   R_AA: ours with the deck's PbPb/pp systematic (h_sysRel_total_PbPbOverPP), CMS spectra errors in
//   quadrature (no R_AA correlations used: conservative for CMS).
//
// Usage (from src/calculateJetsPerZ/):  root -l -b -q compareSpectra_vsCMS_PF.C+
//   2nd arg etaCorr = false: HIN-18-014 as published (|eta| < 2, no factor), outputs _noEtaCorr
// Output: figures/JetsPerZ/vsCMS/{spectra_pp_vsCMS,spectra_PbPb_vsCMS_HIN18014,spectra_PbPb_RAA_vsCMS_HIN18014}[_noEtaCorr].pdf,
//   RZ_vsCMS_HIN18014_RAA_glauber.pdf, table in the printout
#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TGraphAsymmErrors.h"
#include "TBox.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include "TMath.h"
#include <vector>
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/publishedData/CMS_ZYield_5p02TeV.h"
#include "../../headers/publishedData/CMS_inclJetSpectra_HIN18014.h"
#include "../../headers/publishedData/CMS_inclJetXsecPP_SMP21009.h"
#include "../../headers/publishedData/CMS_Glauber5TeV_TAA.h"

namespace vsCMS {
const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const char *nm[5]  = {"pp", "C1", "C2", "C3", "C4"};
const char *lab[5] = {"pp", "0-10%", "10-30%", "30-50%", "50-80%"};
// COMMON T_AA TABLE (2026-12-01, user): CMS Glauber 5 TeV PbPb TWiki values, CMS_Glauber5TeV_TAA.h, for both sides.

// bin-integral fit of ln(dN/dpT) = poly(order) in ln(pT/p0); returns the TF1
TF1* binFit(const char *name, int n, const double *lo, const double *hi, const double *v, const double *e,
            double xmin, double xmax, int order, double p0){
  std::vector<double> ed; for(int i = 0; i < n; i++) ed.push_back(lo[i]); ed.push_back(hi[n-1]);
  TH1D *h = new TH1D(Form("hfit_%s", name), "", n, ed.data());
  for(int i = 0; i < n; i++){ h->SetBinContent(i+1, v[i]); h->SetBinError(i+1, e[i]); }
  TString f = Form("exp([0]+[1]*log(x/%g)", p0);
  for(int k = 2; k <= order; k++) f += Form("+[%d]*log(x/%g)^%d", k, p0, k);
  f += ")";
  TF1 *fl = new TF1(name, f, xmin, xmax);
  fl->SetParameter(0, log(v[0])); fl->SetParameter(1, -5.);
  for(int k = 2; k <= order; k++) fl->SetParameter(k, 0.);
  h->Fit(fl, "Q0IR");
  printf("  fit %-14s chi2/ndf %.1f / %d (stat. (+) syst. errors), fit avg / data:", name, fl->GetChisquare(), fl->GetNDF());
  for(int i = 0; i < n; i++) if(lo[i] >= xmin - 1e-6 && hi[i] <= xmax + 1e-6) printf(" %.3f", fl->Integral(lo[i], hi[i])/(hi[i] - lo[i])/v[i]);
  printf("\n");
  return fl;
}
double avgF(TF1 *f, double lo, double hi){ return f->Integral(lo, hi)/(hi - lo); }

// SMP-21-009 slices
TF1 *fy[4];
double relErrY[4][cmsSMP21009::nMax];
double smpPerY(double lo, double hi, double yMax){   // per unit y over |y| < yMax (1.6 or 2.0)
  const double a = avgF(fy[0], lo, hi), b = avgF(fy[1], lo, hi), c = avgF(fy[2], lo, hi), d = avgF(fy[3], lo, hi);
  if(yMax > 1.9) return 0.5*(a + b + c + d)/2.0;
  return (0.5*(a + b + c) + 0.1*(c + 0.6*(d - c)))/1.6;
}
double smpPerY15(double lo, double hi){   // per unit y over |y| < 1.5 from the slice fits (mean of the three central)
  return (avgF(fy[0], lo, hi) + avgF(fy[1], lo, hi) + avgF(fy[2], lo, hi))/3.;
}
double smpRelErr(double lo, double hi){   // relative total error at the bin centre, slice-weighted
  using namespace cmsSMP21009;
  const double x = 0.5*(lo + hi), w[4] = {0.5, 0.5, 0.5 + 0.1*0.4, 0.1*0.6};
  double s = 0, ws = 0;
  for(int y = 0; y < 4; y++) for(int i = 0; i < nPt[y]; i++) if(x >= ptLo[y][i] && x < ptHi[y][i]){ s += w[y]*relErrY[y][i]; ws += w[y]; }
  return ws > 0 ? s/ws : 0.;
}
}

void compareSpectra_vsCMS_PF(TString fileTag = "_noFlatJEU_fakeGeoOnly_noRecoFloor_normSep_noStitch", bool etaCorr = true){
  const TString sfx = etaCorr ? "" : "_noEtaCorr";
  const char *etaNote = etaCorr ? "CMS |#eta| < 2 #rightarrow 1.6 with the SMP-21-009 pp y-shape" : "ours |#eta| < 1.6, CMS HIN-18-014 |#eta| < 2 (no correction)";
  using namespace vsCMS;
  TFile *fz = TFile::Open(Form("%s/rootFiles/systematics/inclJetsPerZSys_PF_MBcaloMatched_JEUppCorr%s.root", repo, fileTag.Data()));
  if(!fz || fz->IsZombie()){ printf("ERROR: deck file\n"); return; }

  // ---- SMP-21-009 slice fits
  printf("SMP-21-009 slice fits (64-507 GeV):\n");
  for(int y = 0; y < 4; y++){
    using namespace cmsSMP21009;
    double e[nMax];
    for(int i = 0; i < nPt[y]; i++){ const double s = TMath::Max(sysDn[y][i], sysUp[y][i]); e[i] = hypot(cmsSMP21009::stat[y][i], s); relErrY[y][i] = e[i]/val[y][i]; }
    // fit errors: stat (+) 1% (the syst is correlated in pT; using it would let the fit wander)
    double ef[nMax]; for(int i = 0; i < nPt[y]; i++) ef[i] = val[y][i]*hypot(cmsSMP21009::stat[y][i]/val[y][i], 0.01);
    int nUse = 0; while(nUse < nPt[y] && ptHi[y][nUse] <= 507. + 1e-6) nUse++;   // fit to 507 GeV: we need <= 500
    fy[y] = binFit(Form("smp_y%d", y), nUse, ptLo[y], ptHi[y], val[y], ef, 64., ptHi[y][nUse-1], 3, 100.);
  }

  // ---- ours, pb/GeV per unit eta
  const double sigZ = pubZ::nzPP()/pubZ::lumiPP;   // pb
  double scale[5]; scale[0] = sigZ;
  // our <T_AA> per class, mb^-1, from the common table (0-10, 10-30, 30-50, 50-80%)
  double taaO[5] = {0, glauber5TeV::taa(0, 10), glauber5TeV::taa(10, 30), glauber5TeV::taa(30, 50), glauber5TeV::taa(50, 80)};
  for(int c = 1; c <= 4; c++){
    const int ci = c - 1, nSl = coarseSliceHi[ci] - coarseSliceLo[ci] + 1;
    double nc = 0.; for(int s = coarseSliceLo[ci]; s <= coarseSliceHi[ci]; s++) nc += pubZ::ncollSlice[s-1]; nc /= nSl;
    printf("our <T_AA> %s: table %.4f, Z-paper slices %.4f mb^-1\n", lab[c], taaO[c], nc/pubZ::sigmaNNTaa);
    scale[c] = pubZ::nzSlices(coarseSliceLo[ci], coarseSliceHi[ci])/(pubZ::nMB100()*0.05*nSl*taaO[c])*1e9;
  }
  TH1D *hO[5], *hSt[5], *hSy[5], *hSyR[5]; double norm[5];
  for(int c = 0; c < 5; c++){
    TH1D *h = (TH1D*) fz->Get(Form("h_nom_%s_incl", nm[c]));
    TH1D *st = (TH1D*) fz->Get(Form("h_statRel_%s_incl", nm[c])), *sy = (TH1D*) fz->Get(Form("h_sysRel_total_%s_incl", nm[c]));
    TH1D *nr = (TH1D*) fz->Get(Form("h_normRel_total_%s_incl", nm[c]));
    if(!h || !st || !sy){ printf("ERROR: %s histograms\n", nm[c]); return; }
    hO[c] = (TH1D*) h->Clone(Form("ours_%s", nm[c])); hO[c]->SetDirectory(0);
    for(int b = 1; b <= h->GetNbinsX(); b++){ const double w = h->GetBinWidth(b);
      hO[c]->SetBinContent(b, h->GetBinContent(b)*scale[c]/w/3.2); hO[c]->SetBinError(b, hO[c]->GetBinContent(b)*st->GetBinContent(b)); }
    hSt[c] = st; hSy[c] = sy;
    hSyR[c] = c > 0 ? (TH1D*) fz->Get(Form("h_sysRel_total_PbPbOverPP_%s_incl", nm[c])) : nullptr;
    norm[c] = nr ? nr->GetBinContent(nr->FindBin(150.)) : 0.;
  }
  printf("\nnormalization (not in the boxes): pp %.1f%%, 0-10%% %.1f%%, 10-30%% %.1f%%, 30-50%% %.1f%%, 50-80%% %.1f%%; SMP-21-009 lumi %.1f%%\n",
         100*norm[0], 100*norm[1], 100*norm[2], 100*norm[3], 100*norm[4], 100*cmsSMP21009::lumiRel);

  // ---- pp: SMP-21-009 PUBLISHED points (2026-12-01, user: "only show the exact published data"), per unit y over
  //      |y| < 1.5 = mean of the three 0.5-wide slices 0-0.5, 0.5-1, 1-1.5, on their own bins. Above 245 GeV the
  //      slices disagree (245-300-395 for |y| < 1, 245-330-395 for 1-1.5), so each slice is merged EXACTLY to
  //      245-395 (sum of value x width). Stat in quadrature over bins and slices; syst summed linearly
  //      (correlated in pT and y). Ours (|eta| < 1.6) moved onto these bins with a cubic bin-integral fit of our
  //      80-500 GeV bins; the 395-507 bin extrapolates the fit by 7 GeV.
  const double xLo = 80., xHi = 500.;
  struct RP { double x, xl, xh, r, eSt, eSy, eCMS; };
  struct SP { double lo, hi, v, st, sUp, sDn; };
  std::vector<RP> rOurs, rHIN;
  std::vector<SP> smp;
  {
    using namespace cmsSMP21009;
    const double sE[] = {84, 114, 153, 196, 245, 395, 507};
    const int nSE = sizeof(sE)/sizeof(double) - 1;
    for(int k = 0; k < nSE; k++){
      const double lo = sE[k], hi = sE[k+1], W = hi - lo;
      SP p{lo, hi, 0, 0, 0, 0};
      for(int y = 0; y < 3; y++){
        double v = 0, st2 = 0, su = 0, sd = 0, cov = 0;
        for(int i = 0; i < nPt[y]; i++) if(ptLo[y][i] >= lo - 1e-6 && ptHi[y][i] <= hi + 1e-6){
          const double w = ptHi[y][i] - ptLo[y][i]; cov += w;
          v += val[y][i]*w; st2 += pow(cmsSMP21009::stat[y][i]*w, 2); su += sysUp[y][i]*w; sd += sysDn[y][i]*w; }
        if(fabs(cov - W) > 1e-6){ printf("ERROR: SMP slice %d does not tile %g-%g exactly\n", y, lo, hi); return; }
        p.v += v/W/3.; p.st += st2/(W*W)/9.; p.sUp += su/W/3.; p.sDn += sd/W/3.;
      }
      p.st = sqrt(p.st); smp.push_back(p);
    }
  }
  {
    std::vector<double> lo, hi, v, e;
    for(int b = 1; b <= hO[0]->GetNbinsX(); b++){ const double l = hO[0]->GetBinLowEdge(b), h = hO[0]->GetXaxis()->GetBinUpEdge(b);
      if(l < xLo - 1e-6 || h > xHi + 1e-6) continue;
      lo.push_back(l); hi.push_back(h); v.push_back(hO[0]->GetBinContent(b));
      e.push_back(v.back()*hypot(hSt[0]->GetBinContent(b), 0.01)); }   // stat (+) 1%: the syst is correlated in pT
    TF1 *fo = binFit("ours_pp_SMPbins", (int) lo.size(), lo.data(), hi.data(), v.data(), e.data(), xLo, 507., 3, 100.);
    printf("\npp: ours (|eta| < 1.6, fit onto SMP bins) / CMS SMP-21-009 published (|y| < 1.5):\n   bin        ours (pb/GeV)  SMP           ratio   stat   syst   SMP stat  SMP syst\n");
    for(auto &q : smp){
      const double o = avgF(fo, q.lo, q.hi);
      double s1 = 0, s2 = 0; int n = 0, best = -1; double db = 1e9;
      for(int k = 1; k <= hO[0]->GetNbinsX(); k++){ const double x = hO[0]->GetBinCenter(k);
        if(hO[0]->GetBinLowEdge(k) < xLo - 1e-6 || hO[0]->GetXaxis()->GetBinUpEdge(k) > xHi + 1e-6) continue;
        if(fabs(x - 0.5*(q.lo + q.hi)) < db){ db = fabs(x - 0.5*(q.lo + q.hi)); best = k; }
        if(x > q.lo && x < q.hi){ s1 += hSt[0]->GetBinContent(k); s2 += hSy[0]->GetBinContent(k); n++; } }
      if(n == 0){ s1 = hSt[0]->GetBinContent(best); s2 = hSy[0]->GetBinContent(best); n = 1; }
      const double sy = TMath::Max(q.sUp, q.sDn);
      RP p{0.5*(q.lo + q.hi), q.lo, q.hi, o/q.v, s1/n, s2/n, hypot(q.st, sy)/q.v};
      rOurs.push_back(p);
      printf("  %3.0f-%3.0f   %10.4g  %10.4g   %.3f   %4.1f%%  %4.1f%%  %4.1f%%    %4.1f%%\n", q.lo, q.hi, o, q.v, p.r, 100*p.eSt, 100*p.eSy, 100*q.st/q.v, 100*sy/q.v);
    }
  }
  // eta factor for HIN-18-014, per their bin: (per unit y, |y| < 1.6) / (|y| < 2), from SMP
  const int NB = cmsHIN18014::nPt; const double *ed = cmsHIN18014::ptEdges;
  double etaF[NB];
  printf("\nSMP-21-009 eta factor (|y| < 1.6) / (|y| < 2) per unit y on the HIN-18-014 bins:");
  for(int b = 0; b < NB; b++){ const double hi = TMath::Min(ed[b+1], 846.); etaF[b] = smpPerY(ed[b], hi, 1.6)/smpPerY(ed[b], hi, 2.0); printf(" %.3f", etaF[b]); if(!etaCorr) etaF[b] = 1.; }
  if(!etaCorr) printf("  -> NOT applied (etaCorr = false)");
  printf("  (PYTHIA gen, 2026-11-19: %.3f %.3f %.3f %.3f)\n", 1/0.888, 1/0.864, 1/0.845, 1/0.816);
  // CMS per-T_AA values moved to the common table: x their <T_AA> (Table 1) / common <T_AA> of THEIR class
  const double cmsCLo[5] = {0, 0, 10, 30, 50}, cmsCHi[5] = {0, 10, 30, 50, 90};
  double kC[5] = {1, 1, 1, 1, 1};
  printf("\nT_AA (mb^-1): CMS Table 1 / common table for their classes / common table for ours:\n");
  for(int c = 1; c < 5; c++){ const double tc = glauber5TeV::taa(cmsCLo[c], cmsCHi[c]); kC[c] = cmsHIN18014::taa[c-1]/tc;
    printf("  %-8s %.3f / %.3f / %.3f   (CMS values x %.3f)\n", cmsHIN18014::sysLabel[c], cmsHIN18014::taa[c-1], tc, taaO[c], kC[c]); }
  printf("\npp: CMS HIN-18-014 (2015, %s) / CMS SMP-21-009 (2015, |y| < 1.5 slice fits over the HIN bins; drawn in the ratio panel):", etaCorr ? "eta-corrected" : "|eta| < 2, not corrected");
  for(int b = 0; b < NB - 1; b++){
    const double hin = cmsHIN18014::val[0][b]*1000.*etaF[b], s = smpPerY15(ed[b], ed[b+1]);
    const double e = hypot(cmsHIN18014::stat[0][b], cmsHIN18014::sys[0][b])/cmsHIN18014::val[0][b];
    rHIN.push_back(RP{0.5*(ed[b] + ed[b+1]), ed[b], ed[b+1], hin/s, cmsHIN18014::stat[0][b]/cmsHIN18014::val[0][b], cmsHIN18014::sys[0][b]/cmsHIN18014::val[0][b], smpRelErr(ed[b], ed[b+1])});
    printf("  %3.0f-%3.0f %.3f +- %.3f", ed[b], ed[b+1], hin/s, hin/s*e);
  }
  printf("\n");

  // ---- PbPb: ours onto HIN-18-014 bins (quadratic bin-integral fit over 150-500 GeV, as the earlier macro)
  double ours[5][NB], oSt[5][NB], oSy[5][NB], oSyR[5][NB];
  for(int c = 0; c < 5; c++){
    std::vector<double> lo, hi, v, e;
    for(int b = 1; b <= hO[c]->GetNbinsX(); b++){ const double l = hO[c]->GetBinLowEdge(b);
      if(l < 150. - 1e-6 || hO[c]->GetBinContent(b) <= 0) continue;
      lo.push_back(l); hi.push_back(hO[c]->GetXaxis()->GetBinUpEdge(b)); v.push_back(hO[c]->GetBinContent(b));
      e.push_back(v.back()*hypot(hSt[c]->GetBinContent(b), hSy[c]->GetBinContent(b))); }
    TF1 *f = binFit(Form("ours_%s", nm[c]), (int) lo.size(), lo.data(), hi.data(), v.data(), e.data(), 150., 500., 2, 200.);
    for(int b = 0; b < NB; b++){
      const double l = ed[b], h = TMath::Min(ed[b+1], 500.);
      ours[c][b] = h > l ? avgF(f, l, h) : -1;
      // relative errors: mean over our bins whose centre lies in the CMS bin (nearest if none)
      double s1 = 0, s2 = 0, s3 = 0; int n = 0, best = -1; double dbest = 1e9;
      for(int k = 1; k <= hO[c]->GetNbinsX(); k++){ const double x = hO[c]->GetBinCenter(k);
        if(hO[c]->GetBinLowEdge(k) < 150. - 1e-6) continue;
        if(fabs(x - 0.5*(l + h)) < dbest){ dbest = fabs(x - 0.5*(l + h)); best = k; }
        if(x > l && x < h){ s1 += hSt[c]->GetBinContent(k); s2 += hSy[c]->GetBinContent(k); s3 += hSyR[c] ? hSyR[c]->GetBinContent(k) : 0; n++; } }
      if(n == 0 && best > 0){ s1 = hSt[c]->GetBinContent(best); s2 = hSy[c]->GetBinContent(best); s3 = hSyR[c] ? hSyR[c]->GetBinContent(best) : 0; n = 1; }
      oSt[c][b] = s1/n; oSy[c][b] = s2/n; oSyR[c][b] = s3/n;
    }
  }
  const int hinRow[5] = {0, 1, 2, 3, 4};
  double rY[5][NB], rYe[5][NB], rYc[5][NB], raO[5][NB], raOe[5][NB], raC[5][NB], raCe[5][NB];
  printf("\nours / CMS HIN-18-014 per <T_AA> N_evt (pp: d2sigma/dpT deta), CMS %s:\n", etaCorr ? "eta-corrected to |eta| < 1.6" : "as published, |eta| < 2 (NO eta correction)");
  printf("   bin      ");
  for(int c = 0; c < 5; c++) printf("  %-24s", c == 4 ? "50-80 / CMS 50-90%" : lab[c]);
  printf("\n");
  for(int b = 0; b < NB - 1; b++){
    printf("  %3.0f-%3.0f ", ed[b], ed[b+1]);
    for(int c = 0; c < 5; c++){
      const int r = hinRow[c]; const double cv = cmsHIN18014::val[r][b];
      rY[c][b] = -1;
      if(cv <= 0 || ours[c][b] <= 0){ printf("  %-24s", "-"); continue; }
      const double ce = hypot(cmsHIN18014::stat[r][b], cmsHIN18014::sys[r][b])/cv;
      rY[c][b] = ours[c][b]/(cv*kC[c]*1000.*etaF[b]); rYe[c][b] = hypot(oSt[c][b], oSy[c][b]); rYc[c][b] = ce;
      printf("  %.3f +- %.3f (CMS %.0f%%)", rY[c][b], rY[c][b]*hypot(rYe[c][b], ce), 100*ce);
    }
    printf("\n");
  }
  printf("\nR_AA, ours vs CMS HIN-18-014 (both T_AA-normalized; ours / CMS):\n");
  for(int b = 0; b < NB - 1; b++){
    printf("  %3.0f-%3.0f ", ed[b], ed[b+1]);
    for(int c = 1; c < 5; c++){
      raO[c][b] = raC[c][b] = -1;
      const int r = hinRow[c];
      if(cmsHIN18014::val[r][b] <= 0 || ours[c][b] <= 0 || ours[0][b] <= 0){ printf("  %-30s", "-"); continue; }
      raO[c][b] = ours[c][b]/ours[0][b]; raOe[c][b] = hypot(hypot(oSt[c][b], oSt[0][b]), oSyR[c][b]);
      raC[c][b] = cmsHIN18014::val[r][b]*kC[c]/cmsHIN18014::val[0][b];
      raCe[c][b] = hypot(hypot(cmsHIN18014::stat[r][b], cmsHIN18014::sys[r][b])/cmsHIN18014::val[r][b], hypot(cmsHIN18014::stat[0][b], cmsHIN18014::sys[0][b])/cmsHIN18014::val[0][b]);
      printf("  %s %.3f / %.3f = %.3f", lab[c], raO[c][b], raC[c][b], raO[c][b]/raC[c][b]);
    }
    printf("\n");
  }
  printf("\n");

  // ---- summary numbers (simple means over the compared bins; errors are mostly correlated, so quote ranges)
  auto mm = [](const std::vector<double> &v, const char *t){ if(v.empty()) return; double s = 0, lo = 1e9, hi = -1e9;
    for(double x : v){ s += x; lo = TMath::Min(lo, x); hi = TMath::Max(hi, x); } printf("  %-48s mean %.3f, range %.3f-%.3f (%d bins)\n", t, s/v.size(), lo, hi, (int) v.size()); };
  printf("\nSUMMARY\n");
  { std::vector<double> a, b2; for(auto &p : rOurs){ a.push_back(p.r); if(p.xl >= 245 - 1e-6) b2.push_back(p.r); }
    mm(a, "pp ours / SMP-21-009 (|y| < 1.5), 84-507 GeV"); mm(b2, "pp ours / SMP-21-009 (|y| < 1.5), 245-507 GeV");
    std::vector<double> h; for(auto &p : rHIN) h.push_back(p.r); mm(h, "pp HIN-18-014 / SMP-21-009 (|y| < 1.5 fits), 200-500 GeV"); }
  for(int c = 0; c < 5; c++){ std::vector<double> v; for(int b = 0; b < NB - 1; b++) if(rY[c][b] > 0) v.push_back(rY[c][b]); mm(v, Form("ours / HIN-18-014, %s", lab[c])); }
  for(int c = 1; c < 5; c++){ std::vector<double> v; for(int b = 0; b < NB - 1; b++) if(raO[c][b] > 0) v.push_back(raO[c][b]/raC[c][b]); mm(v, Form("R_AA ours / HIN-18-014, %s", lab[c])); }

  // ================= figures
  initPlotStyle(); gStyle->SetOptStat(0); gStyle->SetEndErrorSize(0);
  gSystem->mkdir(Form("%s/figures/JetsPerZ/vsCMS", repo), true);
  const char *colOurs = "#000000", *colSMP = "#999999", *colHIN = "#0072B2", *colHINfix = "#D55E00";
  auto cmsLabel = [](double x, double y, double s){ TLatex t; t.SetNDC(); t.SetTextFont(62); t.SetTextSize(s); t.DrawLatex(x, y, "CMS");
    t.SetTextFont(52); t.SetTextSize(0.8*s); t.DrawLatex(x + (x < 0.1 ? 0.062 : 0.11), y, "Internal"); };

  // ---- Figure 1: pp spectra and ratio to SMP-21-009
  {
    TCanvas *cv = new TCanvas("cpp", "", 900, 950);
    TPad *pt = new TPad("pt", "", 0, 0.40, 1, 1), *pb = new TPad("pb", "", 0, 0, 1, 0.40);
    pt->SetBottomMargin(0.0); pt->SetTopMargin(0.08); pt->SetLeftMargin(0.15); pt->SetRightMargin(0.04); pt->SetLogy(); pt->SetTicks(1, 1);
    pb->SetTopMargin(0.0); pb->SetBottomMargin(0.30); pb->SetLeftMargin(0.15); pb->SetRightMargin(0.04); pb->SetTicks(1, 1);
    pt->Draw(); pb->Draw();
    pt->cd();
    TH1F *fr = pt->DrawFrame(xLo, 3e-2, xHi, 5e3);
    fr->GetYaxis()->SetTitle("d^{2}#sigma/dp_{T}d#eta (pb/GeV)"); fr->GetYaxis()->SetTitleSize(0.058); fr->GetYaxis()->SetLabelSize(0.050); fr->GetYaxis()->SetTitleOffset(1.15);
    // SMP-21-009 published points, |y| < 1.5, their bins: filled box = syst, bar = stat
    TGraphErrors *gS = new TGraphErrors();
    for(auto &q : smp){ const double xc = 0.5*(q.lo + q.hi);
      TBox *bx = new TBox(q.lo, q.v - q.sDn, TMath::Min(q.hi, xHi), q.v + q.sUp); bx->SetFillColor(TColor::GetColor(colSMP)); bx->SetLineWidth(0); bx->Draw();
      gS->SetPoint(gS->GetN(), xc, q.v); gS->SetPointError(gS->GetN() - 1, 0, q.st); }
    gS->SetMarkerStyle(markFilledDiamond); gS->SetMarkerSize(2.4); gS->SetMarkerColor(TColor::GetColor("#555555")); gS->SetLineColor(TColor::GetColor("#555555")); gS->SetLineWidth(2);
    gS->SetFillColor(TColor::GetColor(colSMP)); gS->Draw("P same");
    // HIN-18-014 pp, eta-corrected
    TGraphErrors *gH = new TGraphErrors();
    // stat bars, syst filled boxes (their global / luminosity uncertainty not drawn)
    for(int b = 0; b < NB - 1; b++){ const double v = cmsHIN18014::val[0][b]*1000.*etaF[b], sy = cmsHIN18014::sys[0][b]/cmsHIN18014::val[0][b];
      TBox *bx = new TBox(ed[b], v*(1 - sy), TMath::Min(ed[b+1], xHi), v*(1 + sy)); bx->SetFillColorAlpha(TColor::GetColor(colHIN), 0.35); bx->SetLineWidth(0); bx->Draw();
      gH->SetPoint(gH->GetN(), 0.5*(ed[b] + ed[b+1]), v); gH->SetPointError(gH->GetN() - 1, 0, v*cmsHIN18014::stat[0][b]/cmsHIN18014::val[0][b]); }
    gH->SetMarkerStyle(markFilledCircle); gH->SetMarkerSize(1.8); gH->SetMarkerColor(TColor::GetColor(colHIN)); gH->SetLineColor(TColor::GetColor(colHIN)); gH->SetLineWidth(2);
    gH->SetFillColorAlpha(TColor::GetColor(colHIN), 0.35); gH->Draw("P same");
    // ours ON THE SMP-21-009 BINS (2026-12-03, user: align the bins so the ratio is clear): the cubic bin-integral
    // fit averaged over each SMP bin, i.e. exactly the numerator of the ratio panel; errors = the mean relative
    // stat. / syst. of our bins in it (as in the ratio)
    TGraphErrors *ho = new TGraphErrors();
    for(size_t k = 0; k < smp.size(); k++){ const auto &q = smp[k]; const auto &p = rOurs[k];
      const double v = p.r*q.v, s = v*p.eSy;
      TBox *bx = new TBox(q.lo, v - s, TMath::Min(q.hi, xHi), v + s); bx->SetFillStyle(0); bx->SetLineColor(TColor::GetColor(colOurs)); bx->SetLineWidth(2); bx->Draw();
      ho->SetPoint(ho->GetN(), p.x, v); ho->SetPointError(ho->GetN() - 1, 0, v*p.eSt); }
    ho->SetMarkerStyle(markOpenSquare); ho->SetMarkerSize(2.0); ho->SetMarkerColor(TColor::GetColor(colOurs)); ho->SetLineColor(TColor::GetColor(colOurs)); ho->SetLineWidth(2);
    ho->Draw("P same");
    TLegend *lg = makeLegend(0.36, 0.64, 0.94, 0.88, 0.042);
    lg->AddEntry(ho, "This analysis (2017 pp), |#eta| < 1.6", "pe");
    lg->AddEntry(gS, "CMS SMP-21-009 (2015 pp), |y| < 1.5", "pf");
    lg->AddEntry(gH, etaCorr ? "CMS HIN-18-014 (2015 pp), to |#eta| < 1.6" : "CMS HIN-18-014 (2015 pp), |#eta| < 2", "pf");
    lg->Draw();
    cmsLabel(0.15, 0.935, 0.060);
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.048); t.SetTextAlign(31); t.DrawLatex(0.96, 0.935, "pp 5.02 TeV, anti-k_{T} R = 0.4");
    pb->cd();
    TH1F *fb = pb->DrawFrame(xLo, 0.55, xHi, 1.45);
    fb->GetXaxis()->SetTitle("jet p_{T} (GeV)"); fb->GetYaxis()->SetTitle("/ SMP-21-009");
    fb->GetXaxis()->SetTitleSize(0.085); fb->GetXaxis()->SetLabelSize(0.075); fb->GetXaxis()->SetTitleOffset(1.1);
    fb->GetYaxis()->SetTitleSize(0.080); fb->GetYaxis()->SetLabelSize(0.072); fb->GetYaxis()->SetTitleOffset(0.82); fb->GetYaxis()->SetNdivisions(505);
    for(auto &p : rOurs){ TBox *cb = new TBox(p.xl, 1 - p.eCMS, TMath::Min(p.xh, xHi), 1 + p.eCMS); cb->SetFillColor(TColor::GetColor(colSMP)); cb->SetLineWidth(0); cb->Draw(); }
    TLine *l1 = new TLine(xLo, 1, xHi, 1); l1->SetLineStyle(2); l1->SetLineWidth(2); l1->Draw();
    // HIN-18-014 pp / SMP: its bins do not tile SMP's, so the denominator is the SMP |y| < 1.5 slice fits over each HIN bin
    TGraphErrors *gRH = new TGraphErrors();
    for(auto &p : rHIN){ TBox *bx = new TBox(p.xl, p.r*(1 - p.eSy), TMath::Min(p.xh, xHi), p.r*(1 + p.eSy)); bx->SetFillColorAlpha(TColor::GetColor(colHIN), 0.35); bx->SetLineWidth(0); bx->Draw();
      gRH->SetPoint(gRH->GetN(), p.x, p.r); gRH->SetPointError(gRH->GetN() - 1, 0, p.r*p.eSt); }
    gRH->SetMarkerStyle(markFilledCircle); gRH->SetMarkerSize(1.8); gRH->SetMarkerColor(TColor::GetColor(colHIN)); gRH->SetLineColor(TColor::GetColor(colHIN)); gRH->SetLineWidth(2);
    TGraphErrors *gRO = new TGraphErrors();
    for(auto &p : rOurs){ TBox *bx = new TBox(p.xl, p.r*(1 - p.eSy), TMath::Min(p.xh, xHi), p.r*(1 + p.eSy)); bx->SetFillStyle(0); bx->SetLineColor(TColor::GetColor(colOurs)); bx->SetLineWidth(2); bx->Draw();
      gRO->SetPoint(gRO->GetN(), p.x, p.r); gRO->SetPointError(gRO->GetN() - 1, 0, p.r*p.eSt); }
    gRO->SetMarkerStyle(markOpenSquare); gRO->SetMarkerSize(2.0); gRO->SetLineWidth(2); gRO->Draw("P same");
    gRH->Draw("P same");
    savePdfTight(cv, Form("%s/figures/JetsPerZ/vsCMS/spectra_pp_vsCMS%s.pdf", repo, sfx.Data()));
  }

  // ---- Figure 2: PbPb per-T_AA yields (top) and R_AA (bottom) vs HIN-18-014, peripheral to central
  {
    const int order[4] = {4, 3, 2, 1};
    TCanvas *cv = new TCanvas("cPb", "", 2000, 1150);
    const double L = 0.07, R = 0.01, T = 0.10, B = 0.12, w = (1 - L - R)/4, hRow = (1 - T - B)/2;
    for(int row = 0; row < 2; row++) for(int p = 0; p < 4; p++){
      const int c = order[p];
      const double x1 = p == 0 ? 0 : L + p*w, x2 = L + (p+1)*w + (p == 3 ? R : 0);
      const double y1 = row == 1 ? 0 : B + hRow, y2 = row == 1 ? B + hRow : 1;
      cv->cd(); TPad *pd = new TPad(Form("pb%d%d", row, p), "", x1, y1, x2, y2);
      pd->SetLeftMargin(p == 0 ? L/(x2 - x1) : 0); pd->SetRightMargin(p == 3 ? R/(x2 - x1) : 0);
      pd->SetTopMargin(row == 0 ? T/(y2 - y1) : 0); pd->SetBottomMargin(row == 1 ? B/(y2 - y1) : 0); pd->SetTicks(1, 1); pd->Draw(); pd->cd();
      const double ylo = row == 0 ? 0.4 : 0.0, yhi = row == 0 ? 1.8 : 1.3;
      TH1F *fr = pd->DrawFrame(205, ylo, 499, yhi);
      const double ts = 0.075*(row == 1 ? 1.0 : 1.0);
      fr->GetXaxis()->SetTitle("jet p_{T} (GeV)"); fr->GetXaxis()->SetNdivisions(505);
      fr->GetXaxis()->SetTitleSize(row == 1 ? 0.065 : 0); fr->GetXaxis()->SetLabelSize(row == 1 ? 0.058 : 0); fr->GetXaxis()->SetTitleOffset(0.95);
      fr->GetYaxis()->SetTitle(row == 0 ? "ours / CMS" : "R_{AA}");
      fr->GetYaxis()->SetTitleSize(p == 0 ? (row == 0 ? 0.058 : ts) : 0); fr->GetYaxis()->CenterTitle(); fr->GetYaxis()->SetLabelSize(p == 0 ? 0.062 : 0); fr->GetYaxis()->SetTitleOffset(row == 0 ? 1.15 : 0.95); fr->GetYaxis()->SetNdivisions(505);
      if(row == 0){ TLine *l = new TLine(205, 1, 499, 1); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw(); }
      TGraphErrors *gA = new TGraphErrors(), *gB = new TGraphErrors(), *gC = new TGraphErrors();
      for(int b = 0; b < NB - 1; b++){
        const double lo = ed[b], hi = ed[b+1], x = 0.5*(lo + hi);
        if(row == 0){
          if(rY[c][b] <= 0) continue;
          TBox *cb = new TBox(lo, 1 - rYc[c][b], hi, 1 + rYc[c][b]); cb->SetFillColorAlpha(TColor::GetColor(colSMP), 0.40); cb->SetFillStyle(1001); cb->SetLineWidth(0); cb->Draw();
          TBox *bx = new TBox(lo, rY[c][b]*(1 - oSy[c][b]), hi, rY[c][b]*(1 + oSy[c][b])); bx->SetFillStyle(0); bx->SetLineWidth(2); bx->SetLineColor(TColor::GetColor(colOurs)); bx->Draw();
          gA->SetPoint(gA->GetN(), x, rY[c][b]); gA->SetPointError(gA->GetN() - 1, 0, rY[c][b]*oSt[c][b]);
        } else {
          if(raO[c][b] <= 0) continue;
          TBox *cb = new TBox(lo, raC[c][b]*(1 - raCe[c][b]), hi, raC[c][b]*(1 + raCe[c][b])); cb->SetFillColorAlpha(TColor::GetColor("#56B4E9"), 0.40); cb->SetFillStyle(1001); cb->SetLineWidth(0); cb->Draw();
          TBox *bx = new TBox(lo, raO[c][b]*(1 - oSyR[c][b]), hi, raO[c][b]*(1 + oSyR[c][b])); bx->SetFillStyle(0); bx->SetLineWidth(2); bx->Draw();
          gB->SetPoint(gB->GetN(), x, raC[c][b]);
          gA->SetPoint(gA->GetN(), x, raO[c][b]); gA->SetPointError(gA->GetN() - 1, 0, raO[c][b]*hypot(oSt[c][b], oSt[0][b]));
        }
      }
      if(row == 1){ gB->SetMarkerStyle(markFilledCircle); gB->SetMarkerSize(1.8); gB->SetMarkerColor(TColor::GetColor(colHIN)); gB->Draw("P same"); }
      gA->SetMarkerStyle(markFilledSquare); gA->SetMarkerSize(1.8); gA->SetLineWidth(2); gA->Draw("P same");
      TLatex tx; tx.SetNDC(); tx.SetTextFont(42); tx.SetTextSize(0.068);
      if(row == 0) tx.DrawLatex(p == 0 ? 0.25 : 0.05, 0.72, c == 4 ? "50-80% (CMS 50-90%)" : lab[c]);
      if(row == 0 && p == 3){ TLegend *lg = makeLegend(0.03, 0.04, 0.97, 0.30, 0.058);
        TH1D *d1 = new TH1D("d1", "", 1, 0, 1); styleH(d1, colOurs, markFilledSquare, 1.8);
        TH1D *d2 = new TH1D("d2", "", 1, 0, 1); d2->SetFillColorAlpha(TColor::GetColor(colSMP), 0.40); d2->SetLineWidth(0);
        lg->AddEntry(d1, "this analysis / HIN-18-014", "pe"); lg->AddEntry(d2, "HIN-18-014 uncertainty", "f"); lg->Draw(); }
      if(row == 1 && p == 3){ TLegend *lg = makeLegend(0.03, 0.72, 0.97, 0.97, 0.062);
        TH1D *d3 = new TH1D("d3", "", 1, 0, 1); styleH(d3, colOurs, markFilledSquare, 1.8);
        TH1D *d4 = new TH1D("d4", "", 1, 0, 1); d4->SetMarkerStyle(markFilledCircle); d4->SetMarkerSize(1.8); d4->SetMarkerColor(TColor::GetColor(colHIN)); d4->SetFillColorAlpha(TColor::GetColor("#56B4E9"), 0.40); d4->SetLineWidth(0);
        lg->AddEntry(d3, "this analysis, |#eta| < 1.6", "pe"); lg->AddEntry(d4, etaCorr ? "CMS HIN-18-014, to |#eta| < 1.6" : "CMS HIN-18-014, |#eta| < 2", "pf"); lg->Draw(); }
    }
    cv->cd(); cmsLabel(L, 0.935, 0.045);
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.034); t.SetTextAlign(31);
    t.DrawLatex(1 - R, 0.935, etaCorr ? Form("PbPb and pp 5.02 TeV, anti-k_{T} R = 0.4;  %s", etaNote) : "PbPb and pp 5.02 TeV, anti-k_{T} R = 0.4");
    savePdfTight(cv, Form("%s/figures/JetsPerZ/vsCMS/spectra_PbPb_RAA_vsCMS_HIN18014%s.pdf", repo, sfx.Data()));
  }

  // ---- Figure 3: PbPb per-T_AA SPECTRA (top, log y) over ours / HIN-18-014 (bottom), the PbPb analogue of Figure 1.
  //      Both on the COMMON T_AA table (2026-12-01, user; per event for a few hours the same day, withdrawn).
  {
    const int order[4] = {4, 3, 2, 1};
    const double fx1 = 200., fx2 = 500.;
    TCanvas *cv = new TCanvas("cPbSp", "", 2000, 1150);
    const double L = 0.07, R = 0.01, T = 0.10, B = 0.12, w = (1 - L - R)/4, hTop = 0.60*(1 - T - B), hBot = 0.40*(1 - T - B);
    for(int row = 0; row < 2; row++) for(int p = 0; p < 4; p++){
      const int c = order[p];
      const double x1 = p == 0 ? 0 : L + p*w, x2 = L + (p+1)*w + (p == 3 ? R : 0);
      const double y1 = row == 1 ? 0 : B + hBot, y2 = row == 1 ? B + hBot : 1;
      cv->cd(); TPad *pd = new TPad(Form("ps%d%d", row, p), "", x1, y1, x2, y2);
      pd->SetLeftMargin(p == 0 ? L/(x2 - x1) : 0); pd->SetRightMargin(p == 3 ? R/(x2 - x1) : 0);
      pd->SetTopMargin(row == 0 ? T/(y2 - y1) : 0); pd->SetBottomMargin(row == 1 ? B/(y2 - y1) : 0); pd->SetTicks(1, 1);
      if(row == 0) pd->SetLogy();
      pd->Draw(); pd->cd();
      const double hp = y2 - y1;   // pad height fraction: scale text so both rows read the same size
      const double ts = 0.034/hp, ls = 0.030/hp;
      TH1F *fr = row == 0 ? pd->DrawFrame(fx1 + 5, 5e-6, fx2 - 1, 2.) : pd->DrawFrame(fx1 + 5, 0.4, fx2 - 1, 1.8);
      fr->GetXaxis()->SetTitle("jet p_{T} (GeV)"); fr->GetXaxis()->SetNdivisions(505);
      fr->GetXaxis()->SetTitleFont(43); fr->GetXaxis()->SetLabelFont(43); fr->GetYaxis()->SetTitleFont(43); fr->GetYaxis()->SetLabelFont(43);
      fr->GetXaxis()->SetTitleSize(row == 1 ? 34 : 0); fr->GetXaxis()->SetLabelSize(row == 1 ? 30 : 0); fr->GetXaxis()->SetTitleOffset(1.1);
      fr->GetYaxis()->SetTitle(row == 0 ? "d^{2}N/dp_{T}d#eta / #LTT_{AA}#GT N_{evt} (nb/GeV)" : "ours / HIN-18-014");
      fr->GetYaxis()->SetTitleSize(p == 0 ? 32 : 0); fr->GetYaxis()->SetLabelSize(p == 0 ? 30 : 0);
      fr->GetYaxis()->SetTitleOffset(row == 0 ? 2.5 : 2.5); fr->GetYaxis()->CenterTitle(); if(row == 1) fr->GetYaxis()->SetNdivisions(505);
      if(row == 0){
        // CMS points on their bins (eta-corrected), nb/GeV
        TGraphErrors *gH = new TGraphErrors(), *gF = new TGraphErrors();
        for(int b = 0; b < NB - 1; b++){ const double cvv = cmsHIN18014::val[c][b]; if(cvv <= 0) continue;
          const double v = cvv*kC[c]*etaF[b], e = hypot(cmsHIN18014::stat[c][b], cmsHIN18014::sys[c][b])/cvv, x = 0.5*(ed[b] + ed[b+1]);
          TBox *bx = new TBox(ed[b], v*(1 - e), ed[b+1], v*(1 + e)); bx->SetFillColorAlpha(TColor::GetColor(colHIN), 0.35); bx->SetLineWidth(0); bx->Draw();
          gH->SetPoint(gH->GetN(), x, v);
          }
        gH->SetMarkerStyle(markFilledCircle); gH->SetMarkerSize(1.8); gH->SetMarkerColor(TColor::GetColor(colHIN)); gH->Draw("P same");
        // ours on our own bins, nb/GeV
        TGraphErrors *gO = new TGraphErrors();
        for(int b = 1; b <= hO[c]->GetNbinsX(); b++){ const double lo = hO[c]->GetBinLowEdge(b), hi = hO[c]->GetXaxis()->GetBinUpEdge(b);
          if(lo < fx1 - 1e-6 || hi > fx2 + 1e-6 || hO[c]->GetBinContent(b) <= 0) continue;
          const double v = hO[c]->GetBinContent(b)/1000., sy = hSy[c]->GetBinContent(b);
          TBox *bx = new TBox(lo, v*(1 - sy), hi, v*(1 + sy)); bx->SetFillStyle(0); bx->SetLineWidth(2); bx->Draw();
          gO->SetPoint(gO->GetN(), 0.5*(lo + hi), v); gO->SetPointError(gO->GetN() - 1, 0, v*hSt[c]->GetBinContent(b)); }
        gO->SetMarkerStyle(markFilledSquare); gO->SetMarkerSize(1.8); gO->SetLineWidth(2); gO->Draw("P same");
        TLatex tx; tx.SetNDC(); tx.SetTextFont(43); tx.SetTextSize(32);
        tx.DrawLatex(p == 0 ? 0.25 : 0.05, 0.08, c == 4 ? "50-80% (CMS 50-90%)" : Form("%s", lab[c]));
        if(p == 3){ TLegend *lg = makeLegend(0.10, 0.62, 0.97, 0.80, 0.030); lg->SetTextFont(43); lg->SetTextSize(28);
          lg->AddEntry(gO, "this analysis, |#eta| < 1.6", "pe");
          TH1D *dH = new TH1D("dH", "", 1, 0, 1); dH->SetMarkerStyle(markFilledCircle); dH->SetMarkerSize(1.8); dH->SetMarkerColor(TColor::GetColor(colHIN)); dH->SetFillColorAlpha(TColor::GetColor(colHIN), 0.35); dH->SetLineWidth(0);
          lg->AddEntry(dH, etaCorr ? "CMS HIN-18-014, to |#eta| < 1.6" : "CMS HIN-18-014, |#eta| < 2", "pf"); lg->Draw(); }
      } else {
        TLine *l = new TLine(fx1 + 5, 1, fx2 - 1, 1); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw();
        TGraphErrors *gA = new TGraphErrors(), *gC = new TGraphErrors();
        for(int b = 0; b < NB - 1; b++){ if(rY[c][b] <= 0) continue;
          const double lo = ed[b], hi = TMath::Min(ed[b+1], fx2), x = 0.5*(ed[b] + ed[b+1]);
          TBox *cb = new TBox(lo, 1 - rYc[c][b], hi, 1 + rYc[c][b]); cb->SetFillColorAlpha(TColor::GetColor(colHIN), 0.35); cb->SetLineWidth(0); cb->Draw();
          const double rv = rY[c][b];
          TBox *bx = new TBox(lo, rv*(1 - oSy[c][b]), hi, rv*(1 + oSy[c][b])); bx->SetFillStyle(0); bx->SetLineWidth(2); bx->Draw();
          gA->SetPoint(gA->GetN(), x, rv); gA->SetPointError(gA->GetN() - 1, 0, rv*oSt[c][b]);
          }
        gA->SetMarkerStyle(markFilledSquare); gA->SetMarkerSize(1.8); gA->SetLineWidth(2); gA->Draw("P same");
      }
    }
    cv->cd(); cmsLabel(L, 0.935, 0.045);
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.034); t.SetTextAlign(31);
    t.DrawLatex(1 - R, 0.935, etaCorr ? "PbPb 5.02 TeV, anti-k_{T} R = 0.4;  CMS |#eta| < 2 #rightarrow 1.6 with the SMP-21-009 pp y-shape" : "PbPb 5.02 TeV, anti-k_{T} R = 0.4");
    savePdfTight(cv, Form("%s/figures/JetsPerZ/vsCMS/spectra_PbPb_vsCMS_HIN18014%s.pdf", repo, sfx.Data()));
  }

  // ---- Figure 4 (2026-12-01, user): TOP our R_Z (PbPb / pp jets per Z, the deck) against the CMS HIN-18-014 R_AA as
  //      PUBLISHED (their Table 1 T_AA, sigma_NN 70 mb; last row 0.440, labeled 50-100% in their AN, 50-90% in the
  //      paper) and with the CMS Glauber 5 TeV TWiki T_AA of their class (CMS_Glauber5TeV_TAA.h, 50-90% = 0.5803).
  //      BOTTOM (user, same day) our R_AA with the same updated T_AA (= our per-T_AA PbPb spectrum / our pp cross
  //      section = R_Z x K, K = published Z per T_AA / sigma_Z f_y) against the CMS R_AA with the updated T_AA.
  //      R_AA needs no eta correction (it cancels). Our 50-80% against their 50-90%.
  //      Ours: stat bars, total syst open boxes (R_Z's relative systematics in both rows; normalization not drawn,
  //      printed: R_Z's published-Z sources; R_AA additionally the T_AA and published-Z-yield uncertainties).
  //      CMS: stat (+) syst as boxes.
  {
    const int order[4] = {4, 3, 2, 1};
    const double fx1 = 80., fx2 = 500.;
    TCanvas *cv = new TCanvas("cRZ", "", 2000, 1250);
    const double L = 0.07, R = 0.01, T = 0.08, B = 0.11, w = (1 - L - R)/4, hRow = (1 - T - B)/2;
    printf("\nFigure 4 normalization of our R_Z (not drawn):");
    for(int row = 0; row < 2; row++) for(int p = 0; p < 4; p++){
      const int c = order[p];
      TH1D *hR = (TH1D*) fz->Get(Form("h_nom_PbPbOverPP_%s_incl", nm[c]));
      TH1D *hRs = (TH1D*) fz->Get(Form("h_statRel_PbPbOverPP_%s_incl", nm[c])), *hRy = (TH1D*) fz->Get(Form("h_sysRel_total_PbPbOverPP_%s_incl", nm[c]));
      TH1D *hRn = (TH1D*) fz->Get(Form("h_normRel_total_PbPbOverPP_%s_incl", nm[c]));
      if(!hR || !hRs || !hRy){ printf("ERROR: R_Z histograms %s\n", nm[c]); return; }
      if(row == 0) printf(" %s %.1f%%", lab[c], hRn ? 100*hRn->GetBinContent(hRn->FindBin(150.)) : 0.);
      const double x1 = p == 0 ? 0 : L + p*w, x2 = L + (p+1)*w + (p == 3 ? R : 0);
      const double y1 = row == 1 ? 0 : B + hRow, y2 = row == 1 ? B + hRow : 1;
      cv->cd(); TPad *pd = new TPad(Form("pr%d%d", row, p), "", x1, y1, x2, y2);
      pd->SetLeftMargin(p == 0 ? L/(x2 - x1) : 0); pd->SetRightMargin(p == 3 ? R/(x2 - x1) : 0);
      pd->SetTopMargin(row == 0 ? T/(y2 - y1) : 0); pd->SetBottomMargin(row == 1 ? B/(y2 - y1) : 0); pd->SetTicks(1, 1); pd->Draw(); pd->cd();
      TH1F *fr = pd->DrawFrame(fx1 + 5, 0.001, fx2 - 1, 1.7);
      fr->GetXaxis()->SetTitleFont(43); fr->GetXaxis()->SetLabelFont(43); fr->GetYaxis()->SetTitleFont(43); fr->GetYaxis()->SetLabelFont(43);
      fr->GetXaxis()->SetTitle("jet p_{T} (GeV)"); fr->GetXaxis()->SetNdivisions(505);
      fr->GetXaxis()->SetTitleSize(row == 1 ? 34 : 0); fr->GetXaxis()->SetLabelSize(row == 1 ? 30 : 0); fr->GetXaxis()->SetTitleOffset(1.1);
      fr->GetYaxis()->SetTitle(row == 0 ? "R_{Z}  or  R_{AA}" : "R_{AA}"); fr->GetYaxis()->SetTitleSize(p == 0 ? 34 : 0); fr->GetYaxis()->SetLabelSize(p == 0 ? 30 : 0);
      fr->GetYaxis()->SetTitleOffset(2.0); fr->GetYaxis()->SetNdivisions(505); fr->GetYaxis()->CenterTitle();
      TLine *l = new TLine(fx1 + 5, 1, fx2 - 1, 1); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw();
      // CMS (boxes = stat (+) syst; R_AA errors from the spectra in quadrature); published only in the top row
      TGraph *gPub = new TGraph(), *gNew = new TGraph();
      for(int b = 0; b < NB - 1; b++){
        if(raC[c][b] <= 0) continue;
        const double lo = ed[b], hi = TMath::Min(ed[b+1], fx2), x = 0.5*(ed[b] + ed[b+1]), pub = raC[c][b]/kC[c], nw = raC[c][b], e = raCe[c][b];
        if(row == 0){ TBox *b1 = new TBox(lo, pub*(1 - e), hi, pub*(1 + e)); b1->SetFillColorAlpha(TColor::GetColor(colHIN), 0.30); b1->SetLineWidth(0); b1->Draw(); }
        TBox *b2 = new TBox(lo, nw*(1 - e), hi, nw*(1 + e)); b2->SetFillColorAlpha(TColor::GetColor(colHINfix), 0.30); b2->SetLineWidth(0); b2->Draw();
        gPub->SetPoint(gPub->GetN(), x, pub); gNew->SetPoint(gNew->GetN(), x, nw);
      }
      // ours on our bins: R_Z (top) or R_AA = per-T_AA PbPb / pp (bottom), same relative stat and syst
      TGraphErrors *gO = new TGraphErrors();
      for(int b = 1; b <= hR->GetNbinsX(); b++){ const double lo = hR->GetBinLowEdge(b), hi = hR->GetXaxis()->GetBinUpEdge(b);
        if(lo < fx1 - 1e-6 || hi > fx2 + 1e-6 || hR->GetBinContent(b) <= 0) continue;
        const double v = row == 0 ? hR->GetBinContent(b) : hO[c]->GetBinContent(b)/hO[0]->GetBinContent(b), sy = hRy->GetBinContent(b);
        TBox *bx = new TBox(lo, v*(1 - sy), hi, v*(1 + sy)); bx->SetFillStyle(0); bx->SetLineWidth(2); bx->Draw();
        gO->SetPoint(gO->GetN(), 0.5*(lo + hi), v); gO->SetPointError(gO->GetN() - 1, 0, v*hRs->GetBinContent(b)); }
      if(row == 0){ gPub->SetMarkerStyle(markFilledCircle); gPub->SetMarkerSize(2.0); gPub->SetMarkerColor(TColor::GetColor(colHIN)); gPub->Draw("P same"); }
      gNew->SetMarkerStyle(markFilledDiamond); gNew->SetMarkerSize(2.6); gNew->SetMarkerColor(TColor::GetColor(colHINfix)); gNew->Draw("P same");
      gO->SetMarkerStyle(markFilledSquare); gO->SetMarkerSize(1.8); gO->SetLineWidth(2); gO->Draw("P same");
      TLatex tx; tx.SetNDC(); tx.SetTextFont(43); tx.SetTextSize(32);
      if(row == 0) tx.DrawLatex(p == 0 ? L/(x2 - x1) + 0.04 : 0.05, 0.72, c == 4 ? "50-80% (CMS 50-90%)" : lab[c]);
      if(p == 3){
        TH1D *d1 = new TH1D(Form("d4a%d", row), "", 1, 0, 1); d1->SetMarkerStyle(markFilledSquare); d1->SetMarkerSize(1.8); d1->SetLineWidth(2);
        TH1D *d2 = new TH1D(Form("d4b%d", row), "", 1, 0, 1); d2->SetMarkerStyle(markFilledCircle); d2->SetMarkerSize(2.0); d2->SetMarkerColor(TColor::GetColor(colHIN)); d2->SetFillColorAlpha(TColor::GetColor(colHIN), 0.30); d2->SetLineWidth(0);
        TH1D *d3 = new TH1D(Form("d4c%d", row), "", 1, 0, 1); d3->SetMarkerStyle(markFilledDiamond); d3->SetMarkerSize(2.6); d3->SetMarkerColor(TColor::GetColor(colHINfix)); d3->SetFillColorAlpha(TColor::GetColor(colHINfix), 0.30); d3->SetLineWidth(0);
        TLegend *lg = row == 0 ? makeLegend(0.04, 0.48, 0.97, 0.68, 0.03) : makeLegend(0.02, 0.76, 0.97, 0.94, 0.03);
        lg->SetTextFont(43); lg->SetTextSize(26);
        if(row == 0){ lg->AddEntry(d1, "this analysis, R_{Z}", "pe"); lg->AddEntry(d2, "HIN-18-014, published #LTT_{AA}#GT", "pf"); }
        else lg->AddEntry(d1, "this analysis, R_{AA}", "pe");
        lg->AddEntry(d3, "HIN-18-014, updated #LTT_{AA}#GT", "pf"); lg->Draw(); }
    }
    printf("\n");
    cv->cd(); cmsLabel(L, 0.935, 0.040);
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.032); t.SetTextAlign(31); t.DrawLatex(1 - R, 0.935, "PbPb and pp 5.02 TeV, anti-k_{T} R = 0.4");
    savePdfTight(cv, Form("%s/figures/JetsPerZ/vsCMS/RZ_vsCMS_HIN18014_RAA_glauber.pdf", repo));
  }
}
