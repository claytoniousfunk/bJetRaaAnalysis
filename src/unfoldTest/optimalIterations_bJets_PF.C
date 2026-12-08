// Optimal Bayes iterations of the PF b-jet unfolding, on the under/overflow axis
// (2026-10-09; bJetUnfoldExt.h, bUnfoldUfOf: [20,70) [70,80) | 80 100 120 150 200 | [200,500]).
//
// For each N = 1 ... NMax, a closure on a data-like pseudo spectrum, unfolded
// exactly as the chain does (unfoldOnExt, reco floor 70, data-driven prior refitted
// at that N over 80 - bPriorFitHi() GeV):
//   PbPb  pseudo-data = the EVEN half of the 2026-10-09 PYTHIA+HYDJET response
//         rescan, response = the ODD half (independent samples). Both halves carry
//         the leading-muon-tagged-jet event weight fitted to the PbPb b data, so
//         the even truth is already data-like.
//   pp    no independent PF halves exist: pseudo-data = the chain's own pp response
//         with its gen rows weighted to the pp unfolded data / MC truth
//         (rvu::dataLikeTilt, interpolated, not a power law), response = the same
//         matrix. Same-sample: the bias is the prior's power-law form only, without
//         response-statistics noise.
// The pseudo measurement carries the real data's relative errors (PbPb: the chain's
// bJetPt_meas_<C>; pp: h_bJetPt of the b spectrum), so the unfolding variance is
// the data's.
//   MSE(N) = mean over the reported bins (80-200 GeV) of (U/T - 1)^2 + (sigma_U/T)^2
// and the optimum is its minimum. Print the table, then set bNIterPP / bNIterPbPb
// in bJetUnfoldExt.h.
//
// Output: rootFiles/unfoldTest/optimalIterations_bJets_PF.root (MSE, bias^2, var vs N),
//         figures/fullChain_PF_MBcaloMatched/14_ufOfUnfolding/optimalIterations_bJets_PF.pdf
// Usage, from src/unfoldTest/:
//   root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so");
//                     gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");' optimalIterations_bJets_PF.C
#include "TFile.h"
#include "TSystem.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TGraph.h"
#include "TVectorD.h"
#include "../../headers/functions/jetCollectionInputs.h"
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/functions/dataDrivenPrior.h"
#if !(defined(__CINT__) || defined(__CLING__)) || defined(__ACLIC__)
#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"
#endif
#include "../../headers/functions/bJetUnfoldExt.h"
#include "../../headers/functions/clipResponseOutliers.h"
#include "../../headers/functions/reverseUnfoldReweightCore.h"   // rvu: edges, dataLikeTilt, recoOnEdges, genOnEdges

namespace oibj {
const char *scanDir   = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIAHYDJET/";
const char *evenFile  = "PYTHIAHYDJET_response_DiJet_manualJEC_anaMuTag_evenEvents_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_leadMuTagEventReweight_2026-10-9_ultraFineCentBins.root";
const char *oddFile   = "PYTHIAHYDJET_response_DiJet_manualJEC_anaMuTag_oddEvents_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_leadMuTagEventReweight_2026-10-9_ultraFineCentBins.root";
const char *matFmt    = "h_matchedRecoJetPt_genJetPt_bJets_C%d_muTagged";
const char *chainPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity.root";
const char *ppSpecPath= "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/MuTagMuTrigBJetSpectra/Data/bJetSpectrum_PFJets_pp.root";
const char *ppUnfPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/CorrectedBJetSpectra/Data/unfoldedBJetSpectrum_PFJets_pp.root";
const char *outPath   = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/unfoldTest/optimalIterations_bJets_PF.root";
const char *figPath   = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/fullChain_PF_MBcaloMatched/14_ufOfUnfolding/optimalIterations_bJets_PF.pdf";
const int NMax = 10;
const double floorB = 70.;

TH2D* classMatrix(TFile *f, int ci, const char *tag){
  TH2D *s = nullptr;
  for(int si = coarseSliceLo[ci]; si <= coarseSliceHi[ci]; si++){
    TH2D *h = nullptr; f->GetObject(Form(matFmt, si), h);
    if(!h) return nullptr;
    if(!s){ s = (TH2D*) h->Clone(Form("%s_%d", tag, ci)); s->SetDirectory(nullptr); } else s->Add(h);
  }
  return s;
}
// pseudo measurement = reco projection of P on the analysis edges, with relErr's relative errors
TH1D* pseudoMeas(const TH2D *P, TH1D *relSrc, const char *name){
  TH1D *pd = rvu::recoOnEdges(P, name);
  for(int b = 1; b < rvu::NEdge; b++){
    int j = relSrc->FindBin(pd->GetBinCenter(b)); double m = relSrc->GetBinContent(j);
    pd->SetBinError(b, m > 0. ? pd->GetBinContent(b)*relSrc->GetBinError(j)/m : 0.);
  }
  return pd;
}
struct Row { double mse = 0., bias2 = 0., var = 0., k = 0.; std::vector<double> r, er; };
// unfold pd with response R as the chain does (data-driven prior at N), against truth tt
Row closeAt(const TH2D *R, TH1D *pd, TH1D *tt, int N, const char *tag){
  const std::vector<double> extE = bExtEdges(rvu::NEdge, rvu::edges);
  auto unfoldFine = [&](TH2D *fine, TH1D *&truthOut){ TH2D *r2 = rebin2DTo(fine, extE, "oiR2");
    TH1D *u = unfoldOnExt<RooUnfoldResponse, RooUnfoldBayes>(r2, pd, rvu::NEdge, rvu::edges, floorB, N, "oiU", &truthOut); delete r2; return u; };
  Row o; o.k = fitPriorTilt(R, unfoldFine, 80., bPriorFitHi(), 8, false);
  TH2D *Rt = tiltGenRows(R, o.k, "oiRt"), *Rte = rebin2DTo(Rt, extE, "oiRte");
  TH1D *U = unfoldOnExt<RooUnfoldResponse, RooUnfoldBayes>(Rte, pd, rvu::NEdge, rvu::edges, floorB, N, Form("oiUn_%s_%d", tag, N));
  int nb = 0;
  for(int b = 1; b < rvu::NEdge; b++){
    if(!bReportedBin(rvu::edges[b-1], rvu::edges[b])) continue;
    const double t = tt->GetBinContent(b), u = U->GetBinContent(b), e = U->GetBinError(b);
    if(t <= 0.) continue;
    const double r = u/t, er = e/t;
    o.r.push_back(r); o.er.push_back(er); o.bias2 += (r - 1.)*(r - 1.); o.var += er*er; nb++;
  }
  if(nb){ o.bias2 /= nb; o.var /= nb; } o.mse = o.bias2 + o.var;
  delete Rt; delete Rte; delete U;
  return o;
}
} // namespace oibj
using namespace oibj;

void optimalIterations_bJets_PF(){
  setJetCollection("PFJets");
  initPlotStyle();
  if(!bUnfoldUfOf) printf("NOTE: bUnfoldUfOf is false -- this scans the fine extended axis\n");
  TFile *fE = TFile::Open(Form("%s%s", scanDir, evenFile)), *fO = TFile::Open(Form("%s%s", scanDir, oddFile)),
        *fC = TFile::Open(chainPath), *fS = TFile::Open(ppSpecPath), *fU = TFile::Open(ppUnfPath);
  for(TFile *f : {fE, fO, fC, fS, fU}) if(!f || f->IsZombie()){ printf("ERROR: an input did not open\n"); return; }
  gSystem->mkdir(gSystem->DirName(outPath), true); gSystem->mkdir(gSystem->DirName(figPath), true);
  TFile *out = TFile::Open(outPath, "RECREATE");

  const char *sysName[5] = {"pp", "0-10%", "10-30%", "30-50%", "50-80%"};
  const char *sysTag[5]  = {"pp", "C1", "C2", "C3", "C4"};
  TGraph *gM[5], *gB[5], *gV[5]; int best[5];
  for(int s = 0; s < 5; s++){
    TH2D *R = nullptr, *P = nullptr; TH1D *rel = nullptr;
    if(s == 0){
      // pp: the chain's response (sibling plain-PF, outliers clipped), data-like gen tilt
      for(const std::string &fn : ppRespFiles){ TFile *f = TFile::Open(Form("%s%s", ppRespDir, fn.c_str())); TH2D *r = nullptr;
        if(f && !f->IsZombie()) f->GetObject(ppRespName, r);
        if(!r){ printf("ERROR: %s missing\n", ppRespName); return; }
        if(!R){ R = (TH2D*) r->Clone("Rpp"); R->SetDirectory(nullptr); } else R->Add(r); }
      clipResponseOutliers(R, 100., false, "pp");
      TH1D *uD = nullptr; fU->GetObject("h_bJetPt_unfolded", uD);   // dN/dpT
      fS->GetObject("h_bJetPt", rel);
      if(!uD || !rel){ printf("ERROR: pp spectra missing\n"); return; }
      TH1D *uC = (TH1D*) uD->Clone("uCpp"); uC->SetDirectory(nullptr);
      for(int b = 1; b <= uC->GetNbinsX(); b++){ uC->SetBinContent(b, uD->GetBinContent(b)*uD->GetBinWidth(b)); }
      for(int b = 1; b <= uC->GetNbinsX(); b++) if(!bReportedBin(uC->GetBinLowEdge(b), uC->GetXaxis()->GetBinUpEdge(b))) uC->SetBinContent(b, 0.);   // interpolate in 80-200 only, frozen outside
      TH1D *tMC = rvu::genOnEdges(R, "tMCpp");
      P = rvu::dataLikeTilt(R, uC, tMC, "Ppp"); delete tMC; delete uC;
    } else {
      const int ci = s - 1;
      R = classMatrix(fO, ci, "Ro"); P = classMatrix(fE, ci, "Pe");
      fC->GetObject(Form("bJetPt_meas_%s", sysTag[s]), rel);
      if(!R || !P || !rel){ printf("ERROR: inputs missing for %s\n", sysTag[s]); return; }
      clipResponseOutliers(R, 100., false, sysTag[s]); clipResponseOutliers(P, 100., false, sysTag[s]);
    }
    TH1D *pd = pseudoMeas(P, rel, Form("pd_%s", sysTag[s])), *tt = rvu::genOnEdges(P, Form("tt_%s", sysTag[s]));
    gM[s] = new TGraph(); gB[s] = new TGraph(); gV[s] = new TGraph();
    printf("\n===== %s =====   unfolded / true at 80-100 100-120 120-150 150-200 GeV\n", sysName[s]);
    double mMin = 1e9; best[s] = 1;
    for(int N = 1; N <= NMax; N++){
      Row r = closeAt(R, pd, tt, N, sysTag[s]);
      gM[s]->SetPoint(N-1, N, r.mse); gB[s]->SetPoint(N-1, N, r.bias2); gV[s]->SetPoint(N-1, N, r.var);
      printf("  N = %2d  MSE %.5f (bias^2 %.5f, var %.5f), prior k %+.3f |", N, r.mse, r.bias2, r.var, r.k);
      for(size_t i = 0; i < r.r.size(); i++) printf("  %.3f+-%.3f", r.r[i], r.er[i]);
      printf("\n");
      if(r.mse < mMin){ mMin = r.mse; best[s] = N; }
    }
    printf("  -> optimal N = %d\n", best[s]);
    out->cd(); gM[s]->Write(Form("g_mse_%s", sysTag[s])); gB[s]->Write(Form("g_bias2_%s", sysTag[s])); gV[s]->Write(Form("g_var_%s", sysTag[s]));
    delete R; delete P; delete pd; delete tt;
  }
  { TVectorD v(5); for(int s = 0; s < 5; s++) v[s] = best[s]; out->cd(); v.Write("optimalN"); }
  out->Close();
  printf("\noptimal N: pp %d, PbPb %d / %d / %d / %d  -> bNIterPP / bNIterPbPb in bJetUnfoldExt.h\n", best[0], best[1], best[2], best[3], best[4]);

  TCanvas *cv = new TCanvas("coi", "", 5*380, 360); cv->Divide(5, 1, 0.001, 0.001);
  for(int s = 0; s < 5; s++){
    cv->cd(s+1); gPad->SetLeftMargin(0.18); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.14);
    double ymax = 0.; for(int i = 0; i < gM[s]->GetN(); i++) ymax = std::max(ymax, gM[s]->GetY()[i]);
    TH1F *fr = gPad->DrawFrame(0.5, 0., NMax + 0.5, 1.3*ymax);
    fr->GetXaxis()->SetTitle("Bayes iterations #it{N}"); fr->GetYaxis()->SetTitle("mean over 80-200 GeV");
    fr->GetXaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleOffset(1.5);
    auto st = [](TGraph *g, const char *hex, int m){ int c = TColor::GetColor(hex); g->SetLineColor(c); g->SetMarkerColor(c); g->SetMarkerStyle(m); g->SetLineWidth(2); };
    st(gM[s], hexData, markFilledCircle); st(gB[s], okabeHex[5], markOpenSquare); st(gV[s], okabeHex[1], markOpenDiamond);
    gB[s]->Draw("LP same"); gV[s]->Draw("LP same"); gM[s]->Draw("LP same");
    if(s == 0){ TLegend *lg = makeLegend(0.45, 0.70, 0.95, 0.88, 0.050); lg->AddEntry(gM[s], "MSE", "lp"); lg->AddEntry(gB[s], "bias^{2}", "lp"); lg->AddEntry(gV[s], "variance", "lp"); lg->Draw(); }
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.055);
    la.DrawLatex(0.22, 0.92, Form("%s, optimal #it{N} = %d", sysName[s], best[s]));
  }
  savePdfTight(cv, figPath); delete cv;
  printf("wrote %s and %s\n", outPath, figPath);
}
