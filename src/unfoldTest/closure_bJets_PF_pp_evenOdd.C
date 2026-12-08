// Closure of the pp PF muon-tagged b-jet unfolding with the 2026-11-12 PYTHIA DiJet response
// rescan (direct muon tagging, anaMuTag, in even / odd event halves), 2026-11-11.
// Copy of the pp row of optimalIterations_bJets_PF_MCprior.C (included: same unfolding, Bayes with
// the MC prior on the extended axis, reco floor bRecoFloorPF(), outliers clipped, JER-smeared x1.10,
// pseudo measurement with the pp data's relative errors, MSE over the reported 80-200 GeV bins, 5%
// plateau rule), extended with the independent-half closure the rescan makes possible:
//   sameOld   same-sample, tilt 0.3 (closureTiltRows), the chain's pp response (sibling 2026-02-18,
//             jet-tree muon): reproduces the nominal pp N
//   sameNew   same-sample, tilt 0.3, the new response (even + odd summed)
//   EOnone    pseudo-data = EVEN half untilted, response = ODD half (statistical floor)
//   EOtilt    pseudo-data = EVEN half tilted 0.3, response = ODD half
//   OEtilt    the halves swapped
// Both halves are clipped and JER-smeared like the chain's response before use.
// Output: rootFiles/unfoldTest/closure_bJets_PF_pp_evenOdd.root (g_mse_<case>, h_uOverT_<case>_N<n>),
//         figures/unfoldTest/closure_bJets_PF_pp_evenOdd.pdf
// Usage, from src/unfoldTest/:
//   root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so");
//                     gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");' closure_bJets_PF_pp_evenOdd.C
#include "optimalIterations_bJets_PF_MCprior.C"
#include "TLegend.h"
#include "TLine.h"
#include "TGraphErrors.h"

namespace cpeo {
const char *newDir  = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIA/";
const char *newEven = "PYTHIA_DiJet_response_manualJEC_anaMuTag_evenEvents_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-11-12.root";
const char *newOdd  = "PYTHIA_DiJet_response_manualJEC_anaMuTag_oddEvents_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-11-12.root";
const char *newName = "h_matchedRecoJetPt_genJetPt_bJets_muTagged";
const char *eoOutPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/unfoldTest/closure_bJets_PF_pp_evenOdd.root";
const char *eoFigPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/unfoldTest/closure_bJets_PF_pp_evenOdd.pdf";

TH2D* get(const char *path, const char *name, const char *clone){
  TFile *f = TFile::Open(path); TH2D *h = nullptr;
  if(f && !f->IsZombie()) f->GetObject(name, h);
  if(!h){ printf("ERROR: %s not in %s\n", name, path); return nullptr; }
  TH2D *o = (TH2D*) h->Clone(clone); o->SetDirectory(nullptr); f->Close(); return o;
}
// clip + JER-smear, as the chain's response
TH2D* prep(TH2D *r, const char *tag){
  clipResponseOutliers(r, 100., false, tag);
  TH2D *s = jerSmear::nominal(r, Form("%s_jerNom", r->GetName())); delete r; return s;
}
void describe(const TH2D *R, const char *tag){
  double nEff = 0., sw = 0., s1 = 0.;
  for(int iy = 1; iy <= R->GetNbinsY(); iy++){
    const double g = R->GetYaxis()->GetBinCenter(iy); if(g < 80. || g > 200.) continue;
    for(int ix = 1; ix <= R->GetNbinsX(); ix++){ double w = R->GetBinContent(ix, iy); if(w <= 0.) continue; sw += w; s1 += w*R->GetXaxis()->GetBinCenter(ix)/g; }
  }
  double c = 0., e2 = 0.;
  for(int iy = 1; iy <= R->GetNbinsY(); iy++){ const double g = R->GetYaxis()->GetBinCenter(iy); if(g < 80. || g > 200.) continue;
    for(int ix = 0; ix <= R->GetNbinsX()+1; ix++){ c += R->GetBinContent(ix, iy); e2 += std::pow(R->GetBinError(ix, iy), 2); } }
  nEff = e2 > 0. ? c*c/e2 : 0.;
  printf("  %-28s %3d x %3d bins [%g, %g] x [%g, %g], gen 80-200 GeV: effective entries %.0f, <reco / gen> %.3f\n", tag,
         R->GetNbinsX(), R->GetNbinsY(), R->GetXaxis()->GetXmin(), R->GetXaxis()->GetXmax(), R->GetYaxis()->GetXmin(), R->GetYaxis()->GetXmax(), nEff, sw > 0. ? s1/sw : 0.);
}
} // namespace cpeo

void closure_bJets_PF_pp_evenOdd(){
  using namespace cpeo;
  setJetCollection("PFJets");
  initPlotStyle();
  TFile *fS = TFile::Open(oimc::ppSpecPath); TH1D *rel = nullptr; if(fS) fS->GetObject("h_bJetPt", rel);
  if(!rel){ printf("ERROR: pp b spectrum missing\n"); return; }

  // responses
  TH2D *Rold = nullptr;
  for(const std::string &fn : ppRespFiles){ TH2D *r = get(Form("%s%s", ppRespDir, fn.c_str()), ppRespName, "RoldTmp"); if(!r) return;
    if(!Rold){ Rold = (TH2D*) r->Clone("Rold"); Rold->SetDirectory(nullptr); } else Rold->Add(r); delete r; }
  TH2D *Re = get(Form("%s%s", newDir, newEven), newName, "Reven"), *Ro = get(Form("%s%s", newDir, newOdd), newName, "Rodd");
  if(!Re || !Ro) return;
  TH2D *Rsum = (TH2D*) Re->Clone("Rsum"); Rsum->SetDirectory(nullptr); Rsum->Add(Ro);
  printf("\nresponses (before clipping / smearing):\n");
  describe(Rold, "chain (2026-02-18)"); describe(Rsum, "new even + odd"); describe(Re, "new even"); describe(Ro, "new odd");
  Rold = prep(Rold, "old"); Rsum = prep(Rsum, "sum"); Re = prep(Re, "even"); Ro = prep(Ro, "odd");

  // the new / old muon-tagged b response: gen spectrum shape and reco projection
  { TH1D *gO = rvu::genOnEdges(Rold, "gO"), *gN = rvu::genOnEdges(Rsum, "gN"), *rO = rvu::recoOnEdges(Rold, "rO"), *rN = rvu::recoOnEdges(Rsum, "rN");
    for(TH1D *h : {gO, gN, rO, rN}) h->Scale(1./h->Integral(4, 7));   // unit area over 80-200 GeV
    printf("\nnew / old response, unit area over 80-200 GeV:   bin  gen  reco\n");
    for(int b = 1; b < rvu::NEdge; b++) printf("  %3.0f-%3.0f GeV  %.3f  %.3f\n", rvu::edges[b-1], rvu::edges[b],
      gO->GetBinContent(b) > 0. ? gN->GetBinContent(b)/gO->GetBinContent(b) : 0., rO->GetBinContent(b) > 0. ? rN->GetBinContent(b)/rO->GetBinContent(b) : 0.);
    delete gO; delete gN; delete rO; delete rN; }

  struct Case { const char *tag, *label; TH2D *resp, *pseudo; double tilt; };
  std::vector<Case> cs = {
    {"sameOld", "same sample, Feb. resp.", Rold, Rold, kClosure},
    {"sameNew", "same sample, new resp.", Rsum, Rsum, kClosure},
    {"EOnone",  "even data / odd resp., no tilt", Ro, Re, 0.},
    {"EOtilt",  "even data / odd resp., tilt",  Ro, Re, kClosure},
    {"OEtilt",  "odd data / even resp., tilt",  Re, Ro, kClosure}};
  const int nC = cs.size(), Nchain = bNIterPP;
  std::vector<TGraph*> gM(nC); std::vector<TH1D*> hU(nC); std::vector<int> best(nC);
  gSystem->mkdir(gSystem->DirName(eoOutPath), true); gSystem->mkdir(gSystem->DirName(eoFigPath), true);
  TFile *out = TFile::Open(eoOutPath, "RECREATE");
  for(int c = 0; c < nC; c++){
    TH2D *P = cs[c].tilt != 0. ? closureTiltRows(cs[c].pseudo, cs[c].tilt, Form("P_%s", cs[c].tag)) : (TH2D*) cs[c].pseudo->Clone(Form("P_%s", cs[c].tag));
    TH1D *pd = oimc::pseudoMeas(P, rel, Form("pd_%s", cs[c].tag)), *tt = rvu::genOnEdges(P, Form("tt_%s", cs[c].tag));
    printf("\n===== %s: %s =====  unfolded / true at 80-100 100-120 120-150 150-200 GeV\n", cs[c].tag, cs[c].label);
    gM[c] = new TGraph(); std::vector<double> mse;
    for(int N = 1; N <= oimc::NMax; N++){
      oimc::Row r = oimc::closeAt(cs[c].resp, pd, tt, N, cs[c].tag);
      gM[c]->SetPoint(N-1, N, 1e4*r.mse); mse.push_back(r.mse);
      printf("  N = %2d  MSE %.5f (bias^2 %.5f, var %.5f) |", N, r.mse, r.bias2, r.var);
      for(size_t i = 0; i < r.r.size(); i++) printf("  %.3f+-%.3f", r.r[i], r.er[i]);
      printf("\n");
      if(N == Nchain){
        std::vector<double> e(r.lo); e.push_back(r.hi.back());
        hU[c] = new TH1D(Form("h_uOverT_%s_N%d", cs[c].tag, N), Form("%s;p_{T};unfolded / truth", cs[c].label), (int) r.r.size(), e.data());
        hU[c]->SetDirectory(nullptr);
        for(size_t i = 0; i < r.r.size(); i++){ hU[c]->SetBinContent(i+1, r.r[i]); hU[c]->SetBinError(i+1, r.er[i]); }
      }
    }
    best[c] = plateauN(mse);
    int nMin = 1 + (int)(std::min_element(mse.begin(), mse.end()) - mse.begin());
    printf("  -> optimal N = %d (5%% plateau; absolute minimum at N = %d); chain N = %d\n", best[c], nMin, Nchain);
    out->cd(); gM[c]->Write(Form("g_mse_%s", cs[c].tag)); hU[c]->Write();
    delete P; delete pd; delete tt;
  }
  { TVectorD v(nC); for(int c = 0; c < nC; c++) v[c] = best[c]; out->cd(); v.Write("optimalN"); }
  out->Close();
  printf("\noptimal N (5%% plateau):"); for(int c = 0; c < nC; c++) printf("  %s %d", cs[c].tag, best[c]); printf("\n");

  // figure: MSE vs N (left), unfolded / truth at the chain's N (right)
  const char *hex[5] = {okabeHex[0], okabeHex[5], okabeHex[1], okabeHex[2], okabeHex[6]};
  const int mk[5] = {markOpenCircle, markFilledCircle, markOpenSquare, markFilledSquare, markFilledDiamond};
  TCanvas *cv = new TCanvas("cpeo", "", 2*560, 520); cv->Divide(2, 1, 0.001, 0.001);
  cv->cd(1); gPad->SetLeftMargin(0.16); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.08);
  double ymax = 0.; for(TGraph *g : gM) for(int i = 0; i < g->GetN(); i++) ymax = std::max(ymax, g->GetY()[i]);
  TH1F *fr = gPad->DrawFrame(0.5, 0., oimc::NMax + 0.5, 1.9*ymax);
  fr->GetXaxis()->SetTitle("Bayes iterations #it{N}"); fr->GetYaxis()->SetTitle("MSE over 80-200 GeV (10^{-4})");
  fr->GetXaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleOffset(1.3);
  TLegend *lg = makeLegend(0.27, 0.60, 0.97, 0.90, 0.037);
  for(int c = 0; c < nC; c++){ int col = TColor::GetColor(hex[c]); gM[c]->SetLineColor(col); gM[c]->SetMarkerColor(col); gM[c]->SetMarkerStyle(mk[c]); gM[c]->SetMarkerSize(1.4); gM[c]->SetLineWidth(2);
    gM[c]->Draw("LP same"); lg->AddEntry(gM[c], Form("%s: #it{N}_{opt} = %d", cs[c].label, best[c]), "lp"); }
  lg->Draw();
  TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.045);
  la.DrawLatex(0.16, 0.935, "pp PYTHIA 8, #mu-tagged b jets, tilt (g/100)^{0.3}");
  cv->cd(2); gPad->SetLeftMargin(0.16); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.08);
  TH1F *fr2 = gPad->DrawFrame(80., 0.95, 200., 1.05);
  fr2->GetXaxis()->SetTitle("#it{p}_{T}^{jet} (GeV)"); fr2->GetYaxis()->SetTitle("unfolded / truth");
  fr2->GetXaxis()->SetTitleSize(0.050); fr2->GetYaxis()->SetTitleSize(0.050); fr2->GetYaxis()->SetTitleOffset(1.4);
  TLine l1(80., 1., 200., 1.); l1.SetLineStyle(2); l1.Draw();
  for(int c = 0; c < nC; c++){ int col = TColor::GetColor(hex[c]); hU[c]->SetLineColor(col); hU[c]->SetMarkerColor(col); hU[c]->SetMarkerStyle(mk[c]); hU[c]->SetMarkerSize(1.8); hU[c]->SetLineWidth(2); hU[c]->Draw("E1 X0 same"); }
  la.DrawLatex(0.16, 0.935, Form("unfolded at the chain #it{N} = %d", Nchain));
  savePdfTight(cv, eoFigPath); delete cv;
  printf("wrote %s and %s\n", eoOutPath, eoFigPath);
}
