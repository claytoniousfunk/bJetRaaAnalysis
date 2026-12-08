// JER systematic by FORWARD SMEARING OF THE GENERATOR-LEVEL SPECTRUM (2026-11-19, user: "take our GEN spectra and
// smear it with the known resolution. This will give us our nominal reco ... take as many samples as we desire and
// drive the stat error down to zero. Then increase the resolution smearing by 10% and check the change in the smeared
// spectra from the nominal smearing"). STUDY: the chain's JER (jerSmear.h) is unchanged.
//
// Per system (pp and the four classes), muon-tagged b jets, the chain's own responses (clipped as the chain):
//   gen spectrum   = the response's generator-level projection (matched muon-tagged b jets), 5 GeV bins, 30-500 GeV
//   resolution     = per gen column the mean mu(g) and width sigma(g) of pT^reco / pT^gen (jerSmear::resolution's
//                    moments), fitted with smooth functions over gen 50-400 GeV:
//                    sigma(g) = sqrt(C^2 + S^2/g + N^2/g^2), mu(g) = a + b/g + c/g^2
//   nominal reco   = each gen jet x Gaus(mu(g), kNom sigma(g))   (default 1.10 = the chain's nominal, HIN-18-014)
//   varied reco    = each gen jet x Gaus(mu(g), kVar sigma(g))   (default 1.21 = a further 10%)
//   args 3-4 set kNom, kVar; non-default values add _nom<100k>_var<100k> to the outputs
// Sampling: per gen bin, nSample jets per batch uniform in the bin, each with weight = bin content / nSample; the SAME
// gen value and the SAME standard normal z feed the nominal and the varied jet (reco = g (mu + k sigma z)), so the
// sampling noise largely cancels in the ratio. nBatch independent batches give the error of var / nom - 1 as
// RMS / sqrt(nBatch). The infinite-sample limit is also computed analytically (Gaussian integral over each reco bin,
// gen integrated by 16-point Gauss-Legendre in each gen bin) and printed beside the sampled value as a check.
//
// The shift var / nom - 1 is a RECO-LEVEL quantity (how much the 10% wider smearing moves the reco spectrum). The
// chain's JER is the UNFOLDED shift (nominal MC reco unfolded with the nominal vs the varied response); to first order
// the two have opposite sign. Both, and the assigned value, are drawn.
//
// inputs  responses as bJetsPerZSys_PF_PbPb.C (PbPb, PFJets mode) and unfoldBJetSpectrum_caloJets_pp.C (pp);
//         assigned JER and the chain's shifts from the 7-bin nominal results file and pp unfolded file
// Usage, from src/systematics/:  root -l -b -q 'studyJERGenSmear_PF.C+(20000, 40)'  (unsmeared nominal, +10%: '(20000, 40, 1.0, 1.1)')
// Output: rootFiles/systematics/JER/jerGenSmear_PF.root, figures/systematics/JER/jerGenSmear_{resolution,shift}_PF.pdf
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TRandom3.h"
#include "TMath.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include <vector>
#include <cmath>
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/plotting/gridPads.h"
#include "../../headers/functions/clipResponseOutliers.h"
#include "../../headers/functions/jerSmear.h"

namespace jgs {
const char *repo = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const char *ppDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIA/";
const char *ppFiles[2] = {
  "PYTHIA_DiJet_response_manualJEC_anaMuTag_evenEvents_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-11-12.root",
  "PYTHIA_DiJet_response_manualJEC_anaMuTag_oddEvents_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-11-12.root"};
const char *ppHist = "h_matchedRecoJetPt_genJetPt_bJets_muTagged";
const char *phFile = "/home/clayton/Analysis/code/bJetMuonTaggingAnalysis/rootFiles/scanningOutput/PYTHIAHYDJET/latest/response/"
  "PYTHIAHYDJET_response_DiJet_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_leadingXjetDumpFilter_"
  "jetTrkMaxFilter_removeHYDJETjet0p35CutOnGen_weightCut_2026-2-18_muTaggedJetsNoTrigger.root";
const char *phFmt = "h_matchedRecoJetPt_genJetPt_bJets_C%d";   // nominal classes, C1 = 0-10%
const char *resTag = "_noFlatJEU_fakeGeoOnly_csvV2_2D7bins_nIterOpt_noRecoFloor_normSep_noStitch";
const char *ppUnf  = "_csvV2_2D7bins_nIterOpt";
const int NB = 7; const double edges[NB + 1] = {80, 90, 100, 110, 120, 135, 150, 200};
const double gMin = 30., gMax = 500., fitLo = 50., fitHi = 400.;
double kNom = 1.10, kVar = 1.21;   // set by the arguments
// display order peripheral to central; class index of the files (C1 = 0-10%)
const char *sys[5] = {"pp", "C4", "C3", "C2", "C1"}, *name[5] = {"pp", "50-80%", "30-50%", "10-30%", "0-10%"};
}

void studyJERGenSmear_PF(int nSample = 25000, int nBatch = 40, double kNomArg = 1.10, double kVarArg = 1.21, unsigned seed = 20261119){
  using namespace jgs;
  kNom = kNomArg; kVar = kVarArg;
  const TString kTag = (kNom == 1.10 && kVar == 1.21) ? TString("") : TString(Form("_nom%03.0f_var%03.0f", 100.*kNom, 100.*kVar));
  printf("smearing widths / simulation: nominal %.2f, varied %.2f\n", kNom, kVar);
  initPlotStyle();
  TH2D *R[5] = {nullptr};
  // pp: even + odd, clipped as the chain
  for(int k = 0; k < 2; k++){
    TFile *f = TFile::Open(Form("%s%s", ppDir, ppFiles[k])); TH2D *h = nullptr; if(f && !f->IsZombie()) f->GetObject(ppHist, h);
    if(!h){ printf("ERROR: pp response %s\n", ppFiles[k]); return; }
    if(!R[0]){ R[0] = (TH2D*) h->Clone("R_pp"); R[0]->SetDirectory(nullptr); } else R[0]->Add(h);
  }
  clipResponseOutliers(R[0], 100., false);
  { TFile *f = TFile::Open(phFile); if(!f || f->IsZombie()){ printf("ERROR: PbPb response\n"); return; }
    for(int s = 1; s < 5; s++){ TH2D *h = nullptr; f->GetObject(Form(phFmt, (5 - s)), h);
      if(!h){ printf("ERROR: %s missing\n", sys[s]); return; }
      R[s] = (TH2D*) h->Clone(Form("R_%s", sys[s])); R[s]->SetDirectory(nullptr); clipResponseOutliers(R[s], 100., false); } }

  // assigned JER (|.|) and the chain's signed unfolded shift, simulation-based
  TFile *fB = TFile::Open(Form("%s/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr%s.root", repo, resTag));
  TFile *fP = TFile::Open(Form("%s/rootFiles/CorrectedBJetSpectra/Data/unfoldedBJetSpectrum_PFJets_pp%s.root", repo, ppUnf));
  if(!fB || !fP || fB->IsZombie() || fP->IsZombie()){ printf("ERROR: results inputs\n"); return; }
  TH1D *aB[5], *chain[5], *aRZ[5] = {nullptr};
  for(int s = 0; s < 5; s++){
    fB->GetObject(Form("h_sysRel_JER_b_%s", sys[s]), aB[s]);
    if(s == 0) fP->GetObject("h_unf_varRel_JERresp", chain[s]); else fB->GetObject(Form("h_bJER_varMC_%s", sys[s]), chain[s]);
    if(s > 0) fB->GetObject(Form("h_sysRel_JER_b_PbPbOverPP_%s", sys[s]), aRZ[s]);
    if(!aB[s] || !chain[s] || (s > 0 && !aRZ[s])){ printf("ERROR: JER histograms missing for %s\n", sys[s]); return; }
  }

  gSystem->mkdir(Form("%s/rootFiles/systematics/JER", repo), true);
  TFile *fo = TFile::Open(Form("%s/rootFiles/systematics/JER/jerGenSmear_PF%s.root", repo, kTag.Data()), "RECREATE");
  TGraphErrors *gMu[5], *gSig[5]; TF1 *fMu[5], *fSig[5];
  TH1D *shift[5], *shiftA[5], *nomH[5], *varH[5], *genH[5];
  TRandom3 rng(seed);
  double glx[16], glw[16]; { TF1 dummy("d", "x", -1, 1); dummy.CalcGaussLegendreSamplingPoints(16, glx, glw, 1e-15); }

  for(int s = 0; s < 5; s++){
    // ---- resolution: moments per gen column, smooth fits
    TH2D *r = R[s]; TAxis *ax = r->GetXaxis(), *ay = r->GetYaxis();
    gMu[s] = new TGraphErrors(); gSig[s] = new TGraphErrors(); gMu[s]->SetName(Form("g_mu_%s", sys[s])); gSig[s]->SetName(Form("g_sigma_%s", sys[s]));
    for(int iy = 1; iy <= r->GetNbinsY(); iy++){
      const double g = ay->GetBinCenter(iy); if(g < fitLo - 20. || g > fitHi + 50.) continue;
      double sw = 0., sw2 = 0., s1 = 0., s2 = 0.;
      for(int ix = 1; ix <= r->GetNbinsX(); ix++){ const double w = r->GetBinContent(ix, iy), e = r->GetBinError(ix, iy); if(w <= 0.) continue;
        const double x = ax->GetBinCenter(ix)/g; sw += w; sw2 += e*e; s1 += w*x; s2 += w*x*x; }
      if(sw <= 0. || sw2 <= 0.) continue;
      const double neff = sw*sw/sw2; if(neff < 10.) continue;
      const double m = s1/sw, sg = std::sqrt(TMath::Max(0., s2/sw - m*m));
      const int n = gMu[s]->GetN();
      gMu[s]->SetPoint(n, g, m); gMu[s]->SetPointError(n, 0., sg/std::sqrt(neff));
      gSig[s]->SetPoint(n, g, sg); gSig[s]->SetPointError(n, 0., sg/std::sqrt(2.*neff));
    }
    fSig[s] = new TF1(Form("f_sigma_%s", sys[s]), "sqrt([0]*[0] + [1]*[1]/x + [2]*[2]/(x*x))", gMin, gMax);
    fSig[s]->SetParameters(0.05, 1.0, 5.);
    fMu[s] = new TF1(Form("f_mu_%s", sys[s]), "[0] + [1]/x + [2]/(x*x)", gMin, gMax); fMu[s]->SetParameters(0.9, 0., 0.);
    gSig[s]->Fit(fSig[s], "Q0", "", fitLo, fitHi); gMu[s]->Fit(fMu[s], "Q0", "", fitLo, fitHi);
    printf("%-7s sigma fit C %.3f S %.2f N %.1f chi2/ndf %.1f/%d | mu fit chi2/ndf %.1f/%d | sigma(100) %.3f mu(100) %.3f\n", name[s],
           fabs(fSig[s]->GetParameter(0)), fabs(fSig[s]->GetParameter(1)), fabs(fSig[s]->GetParameter(2)), fSig[s]->GetChisquare(), fSig[s]->GetNDF(),
           fMu[s]->GetChisquare(), fMu[s]->GetNDF(), fSig[s]->Eval(100.), fMu[s]->Eval(100.));

    // ---- gen spectrum
    genH[s] = r->ProjectionY(Form("h_gen_%s", sys[s]), 0, r->GetNbinsX() + 1); genH[s]->SetDirectory(nullptr);
    const int iyLo = genH[s]->FindBin(gMin + 1e-6), iyHi = genH[s]->FindBin(gMax - 1e-6);
    std::vector<double> gl(iyHi + 1), gh(iyHi + 1), mu(iyHi + 1);
    // ---- sampling, nBatch batches
    nomH[s] = new TH1D(Form("h_recoNom_%s", sys[s]), "", NB, edges); varH[s] = new TH1D(Form("h_recoVar_%s", sys[s]), "", NB, edges);
    for(TH1D *h : {nomH[s], varH[s]}){ h->SetDirectory(nullptr); h->Sumw2(); }
    std::vector<std::vector<double>> bsh(NB);
    TH1D bn("bn", "", NB, edges), bv("bv", "", NB, edges); bn.SetDirectory(nullptr); bv.SetDirectory(nullptr);
    for(int b = 0; b < nBatch; b++){
      bn.Reset(); bv.Reset();
      for(int iy = iyLo; iy <= iyHi; iy++){
        const double w = genH[s]->GetBinContent(iy); if(w <= 0.) continue;
        const double lo = genH[s]->GetXaxis()->GetBinLowEdge(iy), hi = genH[s]->GetXaxis()->GetBinUpEdge(iy), wj = w/nSample;
        for(int j = 0; j < nSample; j++){
          const double g = lo + (hi - lo)*rng.Rndm(), z = rng.Gaus(0., 1.), m = fMu[s]->Eval(g), sg = fSig[s]->Eval(g);
          bn.Fill(g*(m + kNom*sg*z), wj); bv.Fill(g*(m + kVar*sg*z), wj);
        }
      }
      nomH[s]->Add(&bn); varH[s]->Add(&bv);
      for(int i = 1; i <= NB; i++) bsh[i-1].push_back(bv.GetBinContent(i)/bn.GetBinContent(i) - 1.);
    }
    shift[s] = new TH1D(Form("h_shift_%s", sys[s]), "", NB, edges); shift[s]->SetDirectory(nullptr);
    for(int i = 1; i <= NB; i++){
      double m1 = 0., m2 = 0.; for(double v : bsh[i-1]){ m1 += v; m2 += v*v; } m1 /= nBatch; m2 /= nBatch;
      shift[s]->SetBinContent(i, varH[s]->GetBinContent(i)/nomH[s]->GetBinContent(i) - 1.);
      shift[s]->SetBinError(i, std::sqrt(TMath::Max(0., m2 - m1*m1)/nBatch));
    }
    // ---- infinite-sample limit
    shiftA[s] = new TH1D(Form("h_shiftAnalytic_%s", sys[s]), "", NB, edges); shiftA[s]->SetDirectory(nullptr);
    std::vector<double> an(NB, 0.), av(NB, 0.);
    for(int iy = iyLo; iy <= iyHi; iy++){
      const double w = genH[s]->GetBinContent(iy); if(w <= 0.) continue;
      const double lo = genH[s]->GetXaxis()->GetBinLowEdge(iy), hi = genH[s]->GetXaxis()->GetBinUpEdge(iy);
      for(int q = 0; q < 16; q++){
        const double g = 0.5*(lo + hi) + 0.5*(hi - lo)*glx[q], wq = w*0.5*glw[q], m = fMu[s]->Eval(g), sg = fSig[s]->Eval(g);
        for(int i = 0; i < NB; i++){
          const double a = edges[i]/g - m, c = edges[i+1]/g - m;
          an[i] += wq*0.5*(TMath::Erf(c/(std::sqrt(2.)*kNom*sg)) - TMath::Erf(a/(std::sqrt(2.)*kNom*sg)));
          av[i] += wq*0.5*(TMath::Erf(c/(std::sqrt(2.)*kVar*sg)) - TMath::Erf(a/(std::sqrt(2.)*kVar*sg)));
        }
      }
    }
    for(int i = 0; i < NB; i++) shiftA[s]->SetBinContent(i + 1, av[i]/an[i] - 1.);
    fo->cd(); for(TObject *o : std::vector<TObject*>{gMu[s], gSig[s], fMu[s], fSig[s], genH[s], nomH[s], varH[s], shift[s], shiftA[s]}) o->Write();
  }

  // ---- printout
  printf("\nreco-level shift varied / nominal - 1 (%%), sampled +- batch error [analytic], %d batches x %d jets per 5 GeV gen bin\n", nBatch, nSample);
  printf("  %-8s", ""); for(int i = 0; i < NB; i++) printf("   %3.0f-%3.0f GeV       ", edges[i], edges[i+1]); printf("\n");
  for(int s = 0; s < 5; s++){ printf("  %-8s", name[s]); for(int i = 1; i <= NB; i++) printf(" %+6.2f+-%.2f [%+6.2f]", 100.*shift[s]->GetBinContent(i), 100.*shift[s]->GetBinError(i), 100.*shiftA[s]->GetBinContent(i)); printf("\n"); }
  auto at = [](TH1D *h, double x){ return h->GetBinContent(h->FindBin(x)); };
  printf("\nchain's unfolded shift on the simulation (signed %%) | assigned b JER (%%)\n");
  for(int s = 0; s < 5; s++){ printf("  %-8s", name[s]); for(int i = 0; i < NB; i++){ const double x = 0.5*(edges[i] + edges[i+1]); printf("  %+6.1f | %5.1f", 100.*at(chain[s], x), 100.*fabs(at(aB[s], x))); } printf("\n"); }
  printf("\nR_Z(b): (1 + d_PbPb)/(1 + d_pp) - 1 from the reco-level shifts (%%) | assigned R_Z(b) JER (%%)\n");
  TH1D *rz[5] = {nullptr};
  for(int s = 1; s < 5; s++){
    rz[s] = (TH1D*) shift[s]->Clone(Form("h_shiftRZ_%s", sys[s])); rz[s]->SetDirectory(nullptr);
    printf("  %-8s", name[s]);
    for(int i = 1; i <= NB; i++){ const double d = (1. + shift[s]->GetBinContent(i))/(1. + shift[0]->GetBinContent(i)) - 1.;
      rz[s]->SetBinContent(i, d); rz[s]->SetBinError(i, std::hypot(shift[s]->GetBinError(i), shift[0]->GetBinError(i)));
      printf("  %+6.2f | %5.1f", 100.*d, 100.*fabs(at(aRZ[s], rz[s]->GetBinCenter(i)))); }
    printf("\n"); fo->cd(); rz[s]->Write();
  }

  // ---- figures
  const TString dirOut = Form("%s/figures/systematics/JER/", repo); gSystem->mkdir(dirOut, true);
  const char *hexS = okabeHex[5], *hexC = okabeHex[6];   // blue: this method, vermillion: chain
  {   // resolution moments and fits
    TCanvas *cv = new TCanvas("cvRes", "", 2200, 1150);
    GridPads g = makeGridPads(cv, 5, 2, 0.085, 0.012, 0.11, 0.08);
    for(int s = 0; s < 5; s++) for(int row = 0; row < 2; row++){
      g.at(s, row)->cd();
      TH1F *f = row == 0 ? gPad->DrawFrame(40., 0.0, 410., 0.42) : gPad->DrawFrame(40., 0.70, 410., 1.05);
      g.styleFrame(f, s, row, 0.07); if(row == 0) f->GetXaxis()->SetLabelSize(0.);
      TGraphErrors *gr = row == 0 ? gSig[s] : gMu[s]; TF1 *fn = row == 0 ? fSig[s] : fMu[s];
      gr->SetMarkerStyle(20); gr->SetMarkerSize(1.4); gr->SetMarkerColor(kBlack); gr->SetLineColor(kBlack); gr->SetLineWidth(2); gr->Draw("P SAME");
      fn->SetLineColor(TColor::GetColor(hexS)); fn->SetLineWidth(4); fn->SetRange(gMin, 410.); fn->Draw("SAME");
      TLine l; l.SetLineStyle(2); l.SetLineColor(kGray + 2); l.SetLineWidth(2); l.DrawLine(fitLo, row == 0 ? 0. : 0.70, fitLo, row == 0 ? 0.42 : 1.05);
      if(row == 0) g.text(s, row, 0.12, name[s], 0.075, 62);
    }
    g.at(0, 0)->cd();
    { TLegend *lg = makeLegend(g.frameLeft(0) + 0.05, 0.50, 0.95, 0.72); lg->SetTextSize(0.065);
      TGraphErrors *p = new TGraphErrors(); p->SetMarkerStyle(20); p->SetMarkerSize(1.4); TH1D *q = new TH1D("lq", "", 1, 0, 1); styleLine(q, hexS, 4);
      lg->AddEntry(p, "response moments", "p"); lg->AddEntry(q, "fit (simulation)", "l"); lg->Draw(); }
    g.titles(cv, "generator-level #it{p}_{T}^{jet} (GeV)", "", 0.045, 0.02, 0.02);
    cv->cd(); TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.038); t.SetTextAngle(90); t.SetTextAlign(21);
    t.DrawLatex(0.022, 1. - g.tm - 0.25*(1. - g.bm - g.tm), "#sigma(#it{p}_{T}^{reco} / #it{p}_{T}^{gen})");
    t.DrawLatex(0.022, 1. - g.tm - 0.75*(1. - g.bm - g.tm), "#LT#it{p}_{T}^{reco} / #it{p}_{T}^{gen}#GT");
    g.cmsLabel(cv, "Simulation Internal", "muon-tagged #it{b}-jet response,   anti-#it{k}_{T} #it{R} = 0.4 PF jets,  #sqrt{#it{s}_{NN}} = 5.02 TeV");
    savePdfTight(cv, dirOut + "jerGenSmear_resolution_PF" + kTag + ".pdf");
  }
  {   // shifts: top b jets per system, bottom R_Z(b)
    double y = 0.; for(int s = 0; s < 5; s++) for(int i = 1; i <= NB; i++){ const double x = shift[s]->GetBinCenter(i);
      y = std::max({y, fabs(shift[s]->GetBinContent(i)), fabs(at(chain[s], x)), fabs(at(aB[s], x))}); if(s > 0) y = std::max({y, fabs(rz[s]->GetBinContent(i)), fabs(at(aRZ[s], x))}); }
    y = 100.*y*1.35; y = y > 20. ? 5.*ceil(y/5.) : 2.*ceil(y/2.);
    TCanvas *cv = new TCanvas("cvShift", "", 2200, 1150);
    GridPads g = makeGridPads(cv, 5, 2, 0.085, 0.012, 0.11, 0.08);
    auto onAxis = [&](TH1D *src, const char *n, bool absval, double scale){ TH1D *o = new TH1D(n, "", NB, edges); o->SetDirectory(nullptr);
      for(int i = 1; i <= NB; i++){ const double v = at(src, o->GetBinCenter(i)); o->SetBinContent(i, scale*(absval ? 0. : v)); o->SetBinError(i, absval ? scale*fabs(v) : 0.); } return o; };
    for(int row = 0; row < 2; row++) for(int s = 0; s < 5; s++){
      g.at(s, row)->cd();
      TH1F *f = gPad->DrawFrame(edges[0], -y, edges[NB], y); g.styleFrame(f, s, row, 0.07); if(row == 0) f->GetXaxis()->SetLabelSize(0.);
      if(row == 1 && s == 0){ TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.075); t.SetTextAlign(22); t.SetTextColor(kGray + 2); t.DrawLatex(0.55, 0.5, "reference"); continue; }
      TH1D *band = onAxis(row == 0 ? aB[s] : aRZ[s], Form("band_%d_%d", row, s), true, 100.); band->SetFillColorAlpha(kGray + 1, 0.35); band->SetLineWidth(0); band->SetMarkerSize(0); band->Draw("E2 SAME");
      TLine l; l.SetLineColor(kGray + 2); l.SetLineWidth(2); l.DrawLine(edges[0], 0., edges[NB], 0.);
      if(row == 0){ TH1D *c = onAxis(chain[s], Form("ch_%d", s), false, 100.); styleLine(c, hexC, 4); c->SetLineStyle(2); c->Draw("HIST SAME"); }
      TH1D *p = (TH1D*) (row == 0 ? shift[s] : rz[s])->Clone(Form("pp_%d_%d", row, s)); p->SetDirectory(nullptr); p->Scale(100.);
      styleH(p, hexS, 20, 1.8); p->SetLineWidth(3); p->Draw("E1 X0 SAME");
      gPad->RedrawAxis();
      g.text(s, row, 0.12, row == 0 ? name[s] : Form("%s / pp", name[s]), 0.075, 62);
    }
    g.at(0, 0)->cd();
    { TLegend *lg = makeLegend(g.frameLeft(0) + 0.05, 0.05, 0.98, 0.33); lg->SetTextSize(0.06);
      TH1D *a = new TH1D("la", "", 1, 0, 1), *b = new TH1D("lb", "", 1, 0, 1), *c = new TH1D("lc", "", 1, 0, 1);
      styleH(a, hexS, 20, 1.8); styleLine(b, hexC, 4); b->SetLineStyle(2); c->SetFillColorAlpha(kGray + 1, 0.35); c->SetLineWidth(0);
      lg->AddEntry(a, "smeared gen, reco level", "p"); lg->AddEntry(b, "chain, unfolded", "l"); lg->AddEntry(c, "assigned", "f"); lg->Draw(); }
    cv->cd(); TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.034); t.SetTextAngle(90); t.SetTextAlign(21);
    t.DrawLatex(0.022, 1. - g.tm - 0.25*(1. - g.bm - g.tm), Form("#it{b} jets: #times%.2f / #times%.2f #minus 1 (%%)", kVar, kNom));
    t.DrawLatex(0.022, 1. - g.tm - 0.75*(1. - g.bm - g.tm), "#it{R}_{Z}(#it{b}): varied / nominal #minus 1 (%)");
    g.titles(cv, "#it{p}_{T}^{jet} (GeV)", "", 0.045, 0.02, 0.02);
    g.cmsLabel(cv, "Simulation Internal", "jet energy resolution, muon-tagged #it{b} jets,   #sqrt{#it{s}_{NN}} = 5.02 TeV");
    savePdfTight(cv, dirOut + "jerGenSmear_shift_PF" + kTag + ".pdf");
  }
  fo->Close();
}
