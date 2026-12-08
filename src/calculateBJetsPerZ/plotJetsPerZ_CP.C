// Ratios of jets per Z, inclusive and b, and their ratio, against one of two
// references (third argument):
//
//   denom = "C4"  central-to-peripheral, 0-10/10-30/30-50% over 50-80%
//   denom = "pp"  PbPb over pp, all four classes
//
//   JetsPerZ   = (incl jets / N_Z)_PbPb class / (incl jets / N_Z)_ref
//   bJetsPerZ  = (b jets    / N_Z)_PbPb class / (b jets    / N_Z)_ref
//   ratio      = bJetsPerZ / JetsPerZ
//
// The Z replaces <T_AA> as the hard-process normalization, so the Glauber and
// centrality-selection-efficiency uncertainties drop out. Against 50-80% no pp
// reference enters; against pp its JES does not cancel (different years).
//
// Inputs
//   inclusive  src/calculateJetsPerZ/rootFiles/JetsPerZ/jetsPerZSpectra_<jets>Jets_coarseMuEff.root
//              written by calculateJetsPerZ.cc(caloJets) -- jetsPerZ_fine_{C*,pp}
//              (5 GeV, counts per Z), rebinned here onto the b-jet axis
//   b jets     src/calculateBJetsPerZ/rootFiles/BJetPbPbToPP/Data/histograms_BJetPbPbToPP.root
//              written by calculateBJetsPerZ.cc -- bJetSpectrum_{C*,pp}
//
// COMMON Z NORMALIZATION. The two chains count Zs differently:
//   inclusive  PbPb 2026-09-24 ultraFine SingleMuon scan, pp 2026-05-04 scan,
//              60 < m < 120 GeV
//   b jets     2026-02-12 SingleMuon scans (sibling repo), FindBin(75)..FindBin(105)
// and the two disagree badly on the centrality dependence: N_Z(50-80%)/N_Z(0-10%)
// is 0.0876 against 0.0657, 33% apart, which would go straight into any R_CP.
// The 09-24 counts are the ones validated against the published CMS Z yields
// (plotZYieldVsPublished.C), so the b spectra (pp included) are taken back to
// counts with the b chain's own N_Z, recomputed below exactly as
// calculateBJetsPerZ.cc does it, and re-divided by the inclusive N_Z. With one
// N_Z on both sides the b/incl ratio is independent of it.
//
// JET COLLECTION. Calo and PF jets are never mixed in one ratio. The b chain is
// PF (a muon-tagged calo jet has a very different response), so the b/incl
// ratio is made only for inclJets = "PF". With "calo" the macro draws the
// inclusive ratio alone (plus the b one, which does not depend on inclJets).
//
// Not matched between the two sides, and not fixable here:
//   - unfolding response: b jets use a muon-tagged PF response, the inclusive
//     an all-jets one.
//   - unfolding: b jets are unfolded (doBJetUnfolding), the inclusive are
//     unfolded only with inclUnfoldIter > 0; the config TNamed in the inclusive
//     file records which.
//   - fake jets: b jets have the fake-ptRel subtraction; the inclusive file's
//     config records doFakeJetSubtraction.
//
// ERROR BARS are statistical: the jet-spectrum error and the N_Z error,
// sqrt(1/N_Z,raw^num + 1/N_Z,raw^ref), in quadrature. Both are uncorrelated
// between the two systems (disjoint events) and between b and inclusive
// (different triggered samples). The N_Z part cancels in the b/incl ratio, which
// has one N_Z on both sides, so that panel carries the jet error alone. Unfolded
// errors are RooUnfold's diagonal ones; bin-to-bin correlations ignored.
//
// JES SYSTEMATIC (boxes), calo jets only. f = shifted / nominal from the
// JEU-shifted MC calo spectra, at reco level for a reco-level ratio, or after
// unfolding with the same iteration count as the data:
//   PbPb  src/unfoldTest/unfoldPYTHIAHYDJETJetPt_JEUShift.C, per class
//   pp    src/unfoldTest/unfoldPYTHIAJetPt_JEUShift.C
// (their rootFiles/JEU outputs).
//   vs 50-80%  fully correlated -- the same shift direction in both classes --
//              so the ratio moves by f_cent / f_50-80% and most of the ~30%
//              yield shift cancels.
//   vs pp      uncorrelated (different years, different JEC): the PbPb shift
//              (f_PbPb - 1) and the pp shift (1/f_pp - 1) are added in quadrature.
// Within one source the larger upward and larger downward move of the up/down
// pair is kept, so boxes are asymmetric. There is no PF JEU input (the shifted
// scans are calo), so the PF and b-jet panels carry no JES box rather than a
// calo one.
//
// PT RANGE. The inclusive ratio is quoted from the reco floor of its input file,
// 50 GeV by default (calculateJetsPerZ.cc(caloJets, unfold, 50)); at 50-60 the
// unfolded value sits right at that floor, and the inclusive spectra carry no
// fake-jet subtraction, which matters most there in central events. The b-jet
// and b/incl ratios start at 80: the b-jet response matrices begin at 60 and
// 60-80 is the unfolding buffer. Going lower for b jets needs new response scans.
//
// Usage, from src/calculateBJetsPerZ:
//   root -l -b -q 'plotJetsPerZ_CP.C("calo")'
//   root -l -b -q 'plotJetsPerZ_CP.C("PF",1)'        inclusive unfolded, 1 iteration
//                                                    (calculateJetsPerZ.cc(false,1))
//   root -l -b -q 'plotJetsPerZ_CP.C("calo",1,"pp")' PbPb over pp

#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TBox.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TNamed.h"
#include "TVectorD.h"
#include <cstdio>

#include "../../headers/plotting/plotStyle.h"

namespace {

const char *fBPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/src/calculateBJetsPerZ/"
                     "rootFiles/BJetPbPbToPP/Data/histograms_BJetPbPbToPP.root";
const char *fIPathFmt = "/home/clayton/Analysis/code/bJetRaaAnalysis/src/calculateJetsPerZ/"
                        "rootFiles/JetsPerZ/jetsPerZSpectra_%sJets_%s%s%s.root";

// The b chain's Z inputs, as in calculateBJetsPerZ.cc constructBJetSpectra.
const char *fZbPath = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/"
                      "PbPb/latest/PbPb_SingleMuon_mu12_pTmu-15_tight_mu12TriggerEfficiencyCorrection_"
                      "WDecayFilter_2026-2-12.root";
const char *fZbPathPP = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/"
                        "pp/latest/pp_SingleMuon_mu12_pTmu-15_tight_mu12TriggerEfficiencyCorrection_"
                        "jetTrkMaxFilter_2026-2-12.root";
const double muEffB[5] = {0.8627, 0.9069, 0.9856, 0.9778, 0.9708};   // C1..C4, pp
const TString bJets = "PF";                  // collection of the b chain

// JEU-shifted MC calo spectra
const char *fJEUPath   = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/JEU/"
                         "unfold_PYTHIAHYDJET_caloJets_JEUShift.root";
const char *fJEUPathPP = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/JEU/"
                         "unfold_PYTHIA_caloJets_JEUShift.root";

// b-jet axis (jetPtAxisEdges in calculateBJetsPerZ.cc). 60-80 is the unfolding
// buffer, not a result, and is not quoted; nothing below 60 exists, because the
// b-jet response matrices start there (ptAxis1 in PYTHIA_scan_response.C).
const int    NEdge = 10;
const double edges[NEdge] = {60,70,80,90,100,120,150,200,300,500};
const double bFromPt = 80.;

// inclusive axis: the b-jet one with 50-60 in front. Quoted from the reco floor
// of the inclusive file (50 for the _recoFloor50 files).
const int    NEdgeI = 11;
const double edgesI[NEdgeI] = {50,60,70,80,90,100,120,150,200,300,500};

const double xLo = 50., xHi = 500.;           // every panel, so they line up

// systems: C1..C4, then pp. Index 4 is never a numerator.
const int NSys = 5, iPP = 4, iC4 = 3;
const char *cls   [NSys] = {"C1","C2","C3","C4","pp"};
const char *clsLab[NSys] = {"0-10%","10-30%","30-50%","50-80%","pp"};
const int clsOkabe[NSys] = {0,5,6,3,0};
const int clsMark [NSys] = {markFilledCircle,markFilledSquare,markFilledDiamond,markOpenCircle,markCross};
int nzIdx(int k){ return k == iPP ? 0 : k+1; }   // index into the NZ vectors {pp, C1..C4}

// from: first quoted pT; bSide: the series involves the b-jet measurement
bool skipBin(int j, double lo, double from, bool bSide)
{
  if(lo < from - 1e-6) return true;
  // C3 300-500: b-jet measurement empty before unfolding, value is prior
  return bSide && j == 2 && lo > 299.;
}

// fold a relative normalization error into every bin, in quadrature
void addRelErr(TH1D *h, double rel)
{
  for(int i = 1; i <= h->GetNbinsX(); i++){
    const double v = h->GetBinContent(i), e = h->GetBinError(i);
    h->SetBinError(i, sqrt(e*e + v*v*rel*rel));
  }
}

// a/b per bin, relative errors in quadrature; empty where either side is
TH1D *divide(TH1D *a, TH1D *b, const char *name)
{
  TH1D *r = (TH1D*) a->Clone(name);
  r->SetDirectory(nullptr);
  for(int i = 1; i <= r->GetNbinsX(); i++){
    const double va = a->GetBinContent(i), vb = b->GetBinContent(i);
    if(va <= 0. || vb <= 0.){ r->SetBinContent(i,0.); r->SetBinError(i,0.); continue; }
    const double ra = a->GetBinError(i)/va, rb = b->GetBinError(i)/vb;
    r->SetBinContent(i, va/vb);
    r->SetBinError(i, va/vb*sqrt(ra*ra + rb*rb));
  }
  return r;
}

// points at the bin centre -- no horizontal offsets between series
TGraphErrors *graphOf(TH1D *h, int j, double from, bool bSide)
{
  TGraphErrors *g = new TGraphErrors();
  int n = 0;
  for(int i = 1; i <= h->GetNbinsX(); i++){
    const double lo = h->GetBinLowEdge(i), hi = h->GetBinLowEdge(i+1);
    if(skipBin(j,lo,from,bSide) || h->GetBinContent(i) == 0.) continue;
    g->SetPoint(n, 0.5*(lo+hi), h->GetBinContent(i));
    g->SetPointError(n, 0., h->GetBinError(i));
    n++;
  }
  const int col = TColor::GetColor(okabeHex[clsOkabe[j]]);
  g->SetLineColor(col); g->SetMarkerColor(col);
  g->SetMarkerStyle(clsMark[j]);
  g->SetMarkerSize(clsMark[j] == markFilledDiamond ? 1.8 : 1.3);  // diamond draws small
  g->SetLineWidth(2);
  return g;
}

// One panel: nNum PbPb classes over the reference. sysUp/sysDn (absolute, >= 0)
// are drawn as boxes when given.
void drawPanel(TH1D *r[NSys], int nNum, int ref, double from, bool bSide,
               TH1D **sysUp, TH1D **sysDn,
               const char *yTitle, double yMax, const char *header, const char *note,
               const char *pdf)
{
  TCanvas *c = new TCanvas(Form("c_%s",pdf),"",800,700);
  c->SetLeftMargin(0.17); c->SetRightMargin(0.04);
  c->SetTopMargin(0.07);  c->SetBottomMargin(0.13);

  TH1D *fr = new TH1D(Form("fr_%s",pdf),"",1,xLo,xHi);
  fr->SetDirectory(nullptr);
  // grow the range if a quoted point would leave the frame
  for(int j = 0; j < nNum; j++)
    for(int i = 1; i <= r[j]->GetNbinsX(); i++)
      if(!skipBin(j, r[j]->GetBinLowEdge(i), from, bSide))
        yMax = std::max(yMax, 1.1*(r[j]->GetBinContent(i) +
                                   std::max(r[j]->GetBinError(i), sysUp ? sysUp[j]->GetBinContent(i) : 0.)));
  fr->GetYaxis()->SetRangeUser(0.,yMax);
  fr->GetXaxis()->SetTitle("jet p_{T} [GeV]");
  fr->GetYaxis()->SetTitle(yTitle);
  fr->GetXaxis()->SetTitleOffset(1.15);
  fr->GetYaxis()->SetTitleOffset(1.55);
  fr->GetYaxis()->SetTitleSize(0.036);
  fr->Draw("axis");

  // JES boxes, centred on each point, 6 GeV wide
  if(sysUp){
    for(int j = 0; j < nNum; j++)
      for(int i = 1; i <= r[j]->GetNbinsX(); i++){
        const double lo = r[j]->GetBinLowEdge(i), hi = r[j]->GetBinLowEdge(i+1), v = r[j]->GetBinContent(i);
        if(skipBin(j,lo,from,bSide) || v == 0.) continue;
        const double xc = 0.5*(lo+hi), hw = 3.;
        TBox *b = new TBox(xc-hw, v - sysDn[j]->GetBinContent(i), xc+hw, v + sysUp[j]->GetBinContent(i));
        b->SetFillColorAlpha(TColor::GetColor(okabeHex[clsOkabe[j]]), 0.35);
        b->SetLineWidth(0);
        b->Draw();
      }
  }

  TLine *one = new TLine(xLo,1.,xHi,1.);
  one->SetLineStyle(2); one->SetLineColor(kGray+2); one->Draw();

  TLegend *leg = makeLegend(0.55, 0.83 - 0.065*nNum, 0.94, 0.83, 0.036);   // below the note
  for(int j = 0; j < nNum; j++){
    TGraphErrors *g = graphOf(r[j], j, from, bSide);
    g->Draw("pz same");
    leg->AddEntry(g, Form("%s / %s", clsLab[j], clsLab[ref]), "lp");
  }
  leg->Draw();

  TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.030);
  t.DrawLatex(0.17,0.945,header);
  t.DrawLatex(0.20,0.86, note);   // top left: the data sit low in every panel
  savePdfTight(c, Form("../../figures/JetsPerZ/%s.pdf",pdf));
}

} // namespace

// inclUnfoldIter: 0 = inclusive not unfolded, N = the _unfold<N>iter file
// denom:          "C4" (50-80%) or "pp"
// inclRecoFloor:  reco floor of the inclusive file, 60 (nominal) or 50
//                 (calculateJetsPerZ.cc(caloJets, unfold, 50)); the inclusive
//                 ratio is quoted from it
void plotJetsPerZ_CP(const char *inclJets = "PF", int inclUnfoldIter = 0, const char *denom = "C4",
                     int inclRecoFloor = 50)
{
  initPlotStyle();
  TH1::AddDirectory(kFALSE);

  const bool vsPP = TString(denom) == "pp";
  const int  ref  = vsPP ? iPP : iC4;
  const int  nNum = vsPP ? 4 : 3;            // numerator classes C1.. (index < nNum)
  const TString rTag = vsPP ? "PbPbOverPP" : "CP";
  const TString refSub = vsPP ? "pp" : "50-80%";

  const TString uTag = inclUnfoldIter > 0 ? Form("_unfold%diter", inclUnfoldIter) : "";
  const TString uLab = inclUnfoldIter > 0 ? Form("unfolded (%d iter)", inclUnfoldIter) : "not unfolded";
  const TString fTag = inclRecoFloor != 60 ? Form("_recoFloor%d", inclRecoFloor) : "";
  const double  iFromPt = std::max(xLo, (double) inclRecoFloor);
  // muon-efficiency tag of the inclusive file: calculateJetsPerZ.cc writes _tnpMuEff
  // (data tag and probe, since 2026-10-04) or _coarseMuEff (simulation)
  const char *effTag = "coarseMuEff";
  const TString fIPath = Form(fIPathFmt, inclJets, effTag, uTag.Data(), fTag.Data());
  TFile *fb = TFile::Open(fBPath), *fi = TFile::Open(fIPath);
  TFile *fz = TFile::Open(fZbPath), *fzpp = TFile::Open(fZbPathPP);
  if(!fb || fb->IsZombie() || !fi || fi->IsZombie() || !fz || fz->IsZombie() || !fzpp || fzpp->IsZombie()){
    printf("cannot open inputs\n  b:    %s\n  incl: %s\n  Z(b): %s\n        %s\n",
           fBPath, fIPath.Data(), fZbPath, fZbPathPP);
    return;
  }

  TNamed *cfg = (TNamed*) fi->Get("config");
  TVectorD *NZ = (TVectorD*) fi->Get("NZ"), *NZraw = (TVectorD*) fi->Get("NZraw");
  if(!NZ || !NZraw){ printf("NZ / NZraw missing from %s\n", fIPath.Data()); return; }
  printf("\ninclusive: %s\n  %s\n", fIPath.Data(), cfg ? cfg->GetTitle() : "(no config)");

  // ---- spectra, all per the inclusive N_Z, on the b-jet axis --------------
  TH1D *hI[NSys], *hIb[NSys], *hB[NSys];      // hIb: inclusive on the b axis
  double nzB[NSys];
  printf("\n  system   N_Z(incl)   N_Z(b chain)   b-spectrum factor\n");
  for(int j = 0; j < NSys; j++){
    TH1D *fine = (TH1D*) fi->Get(Form("jetsPerZ_fine_%s",cls[j]));
    TH1D *b    = (TH1D*) fb->Get(Form("bJetSpectrum_%s",cls[j]));
    TH1D *m    = (TH1D*) (j == iPP ? fzpp->Get("h_dimuonMass") : fz->Get(Form("h_dimuonMass_%s",cls[j])));
    if(!fine || !b || !m){ printf("missing input for %s\n", cls[j]); return; }

    hI[j]  = rebinTo(fine, NEdgeI-1, edgesI, Form("incl_%s",cls[j]));
    hIb[j] = rebinTo(fine, NEdge-1,  edges,  Form("inclB_%s",cls[j]));

    // same expression as calculateBJetsPerZ.cc, so the factor undoes it exactly
    nzB[j] = m->Integral(m->GetXaxis()->FindBin(75), m->GetXaxis()->FindBin(105))
             / (muEffB[j]*muEffB[j]);
    const double nzI = (*NZ)[nzIdx(j)];
    hB[j] = (TH1D*) b->Clone(Form("b_%s",cls[j]));
    hB[j]->Scale(nzB[j]/nzI);
    printf("  %-7s %10.1f   %12.1f   %8.4f\n", clsLab[j], nzI, nzB[j], nzB[j]/nzI);

    for(int i = 1; i <= hB[j]->GetNbinsX(); i++)
      if(fabs(hB[j]->GetBinLowEdge(i) - edges[i-1]) > 1e-6 || hB[j]->GetNbinsX() != NEdge-1){
        printf("b-jet axis of %s differs from edges[]\n", cls[j]); return;
      }
  }

  // ---- the three ratios -----------------------------------------------------
  const TString jl = TString(inclJets) == "calo" ? "calo" : "PF";
  const bool sameJets = (jl == bJets);       // b/incl only within one collection
  TH1D *rI[NSys], *rB[NSys], *rR[NSys] = {nullptr};
  double zRel[NSys];
  for(int j = 0; j < nNum; j++){
    rI[j] = divide(hI[j], hI[ref], Form("JetsPerZ_%s_%s",rTag.Data(),cls[j]));
    rB[j] = divide(hB[j], hB[ref], Form("bJetsPerZ_%s_%s",rTag.Data(),cls[j]));
    if(sameJets){
      TH1D *rIb = divide(hIb[j], hIb[ref], Form("inclB_%s_%s",rTag.Data(),cls[j]));
      rR[j] = divide(rB[j], rIb, Form("bOverInclJetsPerZ_%s_%s",rTag.Data(),cls[j]));
    }
    zRel[j] = sqrt(1./(*NZraw)[nzIdx(j)] + 1./(*NZraw)[nzIdx(ref)]);
    // b/incl first (N_Z cancels there), then the N_Z error into each ratio
    addRelErr(rI[j], zRel[j]);
    addRelErr(rB[j], zRel[j]);
  }

  // ---- JES systematic on the calo inclusive ratio ---------------------------
  TH1D *sysUp[NSys] = {nullptr}, *sysDn[NSys] = {nullptr};
  const bool doJES = (jl == "calo");
  if(doJES){
    TFile *fj = TFile::Open(fJEUPath), *fjpp = TFile::Open(fJEUPathPP);
    if(!fj || fj->IsZombie() || !fjpp || fjpp->IsZombie()){
      printf("cannot open %s or %s\n", fJEUPath, fJEUPathPP); return;
    }
    // spectra matching the data: reco level, or unfolded with the same N
    auto jeu = [&](const char *var, int k) -> TH1D* {
      TString n = inclUnfoldIter > 0 ? Form("gen_%s_N%d", var, inclUnfoldIter) : Form("reco_%s", var);
      TFile *f = fjpp;
      if(k != iPP){ n += Form("_C%d", k+1); f = fj; }
      TH1D *h = (TH1D*) f->Get(n);
      if(!h){ printf("missing %s in %s\n", n.Data(), f->GetName()); return nullptr; }
      return rebinTo(h, NEdgeI-1, edgesI, Form("jeu_%s_%s", cls[k], n.Data()));
    };
    TH1D *fUp[NSys], *fDn[NSys];
    for(int k = 0; k < NSys; k++){
      TH1D *nom = jeu("nominal", k), *up = jeu("up", k), *dn = jeu("down", k);
      if(!nom || !up || !dn) return;
      fUp[k] = divide(up, nom, Form("fUp_%s",cls[k]));
      fDn[k] = divide(dn, nom, Form("fDn_%s",cls[k]));
    }
    auto F = [](TH1D *h, int i){ return h->GetBinContent(i) > 0. ? h->GetBinContent(i) : 1.; };

    printf("\n  JES, %s  (%s)\n",
           vsPP ? "uncorrelated: (f_PbPb - 1) (+) (1/f_pp - 1)" : "correlated: f_cent / f_50-80%",
           inclUnfoldIter > 0 ? Form("unfolded, N=%d", inclUnfoldIter) : "reco level");
    for(int j = 0; j < nNum; j++){
      sysUp[j] = (TH1D*) rI[j]->Clone(Form("JetsPerZ_%s_JESup_%s",rTag.Data(),cls[j]));
      sysDn[j] = (TH1D*) rI[j]->Clone(Form("JetsPerZ_%s_JESdown_%s",rTag.Data(),cls[j]));
      printf("  %-7s", clsLab[j]);
      for(int i = 1; i <= NEdgeI-1; i++){
        // relative moves of the ratio, one pair (up variation, down variation)
        // per independent source
        std::vector<std::pair<double,double>> src;
        if(vsPP){
          src.push_back({F(fUp[j],i) - 1., F(fDn[j],i) - 1.});                 // PbPb numerator
          src.push_back({1./F(fUp[ref],i) - 1., 1./F(fDn[ref],i) - 1.});       // pp denominator
        }
        else src.push_back({F(fUp[j],i)/F(fUp[ref],i) - 1., F(fDn[j],i)/F(fDn[ref],i) - 1.});
        // per source, a variation can move the ratio either way: split by sign
        double up2 = 0., dn2 = 0.;
        for(auto &s : src){
          const double u = std::max({s.first, s.second, 0.}), d = -std::min({s.first, s.second, 0.});
          up2 += u*u; dn2 += d*d;
        }
        const double v = rI[j]->GetBinContent(i);
        sysUp[j]->SetBinContent(i, v*sqrt(up2)); sysUp[j]->SetBinError(i, 0.);
        sysDn[j]->SetBinContent(i, v*sqrt(dn2)); sysDn[j]->SetBinError(i, 0.);
        if(!skipBin(j, edgesI[i-1], iFromPt, false)) printf("  %3.0f: +%4.1f/-%4.1f%%", edgesI[i-1], 100.*sqrt(up2), 100.*sqrt(dn2));
      }
      printf("\n");
    }
  }

  printf("\n  errors: stat (jet + N_Z for the per-flavor ratios, jet only for b/incl)\n");
  // inclusive on its own axis; b and b/incl on the b axis, blank where absent
  printf("\n  pT bin      class    incl            b               b / incl\n");
  for(int j = 0; j < nNum; j++){
    for(int i = 1; i <= NEdgeI-1; i++){
      const double lo = edgesI[i-1], hi = edgesI[i];
      if(skipBin(j,lo,iFromPt,false)) continue;
      printf("  %3.0f-%3.0f   %-7s  %6.3f +- %5.3f", lo, hi, clsLab[j],
             rI[j]->GetBinContent(i), rI[j]->GetBinError(i));
      const int ib = rB[j]->FindBin(0.5*(lo+hi));
      const bool bOK = !skipBin(j,lo,bFromPt,true) && fabs(rB[j]->GetBinLowEdge(ib) - lo) < 1e-6;
      if(bOK) printf("   %6.3f +- %5.3f", rB[j]->GetBinContent(ib), rB[j]->GetBinError(ib));
      else    printf("        --        ");
      if(bOK && sameJets) printf("   %6.3f +- %5.3f\n", rR[j]->GetBinContent(ib), rR[j]->GetBinError(ib));
      else if(bOK)        printf("   -- (calo vs PF)\n");
      else                printf("\n");
    }
    printf("  (includes N_Z %s/%s: %.1f%%)\n\n", clsLab[j], clsLab[ref], 100.*zRel[j]);
  }

  // ---- figures --------------------------------------------------------------
  const TString sfx = "_" + jl + "Jets" + uTag + fTag;
  const TString hdr = "PbPb 5.02 TeV, PF jets; inclusive " + uLab + ", b unfolded";
  const TString jesNote = vsPP ? "boxes: JES, PbPb #oplus pp" : "boxes: JES (correlated)";

  drawPanel(rI, nNum, ref, iFromPt, false, doJES ? sysUp : nullptr, sysDn,
            Form("#frac{(incl jets per Z)_{PbPb}}{(incl jets per Z)_{%s}}", refSub.Data()),
            2.5, ("5.02 TeV, " + jl + " jets, " + uLab).Data(),
            doJES ? ("bars: jet #oplus N_{Z} stat.;  " + jesNote).Data()
                  : "bars: jet #oplus N_{Z} stat.;  no JES (no PF JEU input)",
            ("JetsPerZ_" + rTag + sfx).Data());
  drawPanel(rB, nNum, ref, bFromPt, true, nullptr, nullptr,
            Form("#frac{(b jets per Z)_{PbPb}}{(b jets per Z)_{%s}}", refSub.Data()),
            2.5, "5.02 TeV, PF jets, unfolded, fake-p_{T}^{rel} subtracted",
            "bars: jet #oplus N_{Z} stat.;  no JES (no PF JEU input)",
            ("bJetsPerZ_" + rTag).Data());
  if(sameJets)
    drawPanel(rR, nNum, ref, bFromPt, true, nullptr, nullptr,
              Form("(b jets per Z ratio) / (incl jets per Z ratio), ref. %s", refSub.Data()),
              3.0, hdr.Data(), "bars: jet stat. (N_{Z} cancels);  no JES (no PF JEU input)",
              ("bOverInclusiveJetsPerZ_" + rTag + sfx).Data());

  // ---- persist --------------------------------------------------------------
  TFile *wf = TFile::Open(("rootFiles/JetsPerZ_" + rTag + sfx + ".root").Data(), "recreate");
  for(int j = 0; j < nNum; j++){ rI[j]->Write(); rB[j]->Write(); if(sameJets) rR[j]->Write();
                                 if(doJES){ sysUp[j]->Write(); sysDn[j]->Write(); } }
  TNamed("inputs", Form("incl=%s [%s]; b=%s; b renormalized to the inclusive N_Z; ref=%s",
                        fIPath.Data(), cfg ? cfg->GetTitle() : "", fBPath, cls[ref])).Write();
  wf->Close();
}
