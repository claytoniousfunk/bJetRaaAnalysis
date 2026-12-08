// Independent-half closure of the PbPb b-jet "reverse unfolding" (2026-10-08).
//
// Inputs: the event-weighted PYTHIA+HYDJET response rescan in two halves
// (PYTHIAHYDJET_scan_response.C, doLeadMuTagEventReweight, parity 0 / 1:
// ..._anaMuTag_evenEvents_..._leadMuTagEventReweight_<date>_ultraFineCentBins.root
// and _oddEvents_). Both carry the same data-derived event weight.
//
// Per class (ultraFine slices summed to 0-10 / 10-30 / 30-50 / 50-80%):
//   pseudo-data   the EVEN half's muon-tagged b matrix with a known gen distortion:
//                   distTilt0.3 / 0.5  the scan's own per-jet gen weights (pT/150)^+k
//                                      (harder truth), h_..._bJets_muTagged_C<n>_distTilt<k>
//                   soft0.5 / soft1.0  gen rows x (pT/100)^-k, offline (softer truth)
//                   dataLike           gen rows x the chain's Bayes unfolded / MC truth,
//                                      interpolated (reverseUnfoldReweightCore.h dataLikeTilt)
//                   none               the even matrix itself (statistical floor)
//                 reco projection = the pseudo measurement, with the real data's
//                 relative errors (chain's bJetPt_meas) so the fits are weighted as for
//                 data; gen projection over all reco columns = the true spectrum
//   response      the ODD half's untilted muon-tagged b matrix, weight outliers clipped
//   methods       reverse  (w fitted to pseudo / odd reco, extrapolated below the
//                           70 GeV floor; the method as run on data)
//                 reverseFreeze (w held at its 70 GeV value below the floor)
//                 Bayes, the chain's N (4/4/3/3), extended truth axis, floor 70:
//                   MC prior and the data-driven prior (dataDrivenPrior.h), as the chain
//                 genFit (forward folding, 2026-10-09): the odd half's gen rows x
//                   A (g/100)^-k ("pow") or A (g/100)^-(k + t ln(g/100)) ("pow2"),
//                   the parameters fitted (chi2, reco 70-300 GeV) so the folded reco
//                   matches the pseudo measurement; truth = its gen projection
//                   (reverseUnfoldReweightCore.h genFit). Its fit chi2/ndf is printed.
// Output: unfolded / true per bin, for each class x truth shape x method.
// The reverse methods' column reweighting of the odd half is the same as one more
// event-weight pass (the weight depends on reco pT only), so no rescan per toy.
//
// Files: rootFiles/unfoldTest/closureReverseUnfold_evenOdd_PF.root,
//        figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/closure_evenOdd.pdf
// Usage, from src/unfoldTest/ (empty paths: the newest matching files in
// rootFiles/scanningOuput/PYTHIAHYDJET/):
//   root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so");
//                     gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");' 'closureReverseUnfold_evenOdd_PF.C("","")'
#include "TFile.h"
#include "TSystem.h"
#include "TSystemDirectory.h"
#include "TList.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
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
#include "../../headers/functions/reverseUnfoldReweightCore.h"   // namespace rvu: reverseUnfold, tilts, projections, edges, recoFloor

namespace croe {
const char *scanDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIAHYDJET/";
const char *chainPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity.root";
const char *outPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/unfoldTest/closureReverseUnfold_evenOdd_PF.root";
const char *figPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/fullChain_PF_MBcaloMatched/12_reverseUnfold/closure_evenOdd.pdf";
const char *matFmt = "h_matchedRecoJetPt_genJetPt_bJets_C%d_muTagged";
const char *tiltFmt = "h_matchedRecoJetPt_genJetPt_bJets_muTagged_C%d_distTilt%.1f";
const int NShape = 6;
const char *shapeName[NShape] = {"none", "distTilt0.3", "distTilt0.5", "soft0.5", "soft1.0", "dataLike"};
const int NMeth = 6;
const char *methName[NMeth] = {"reverse", "reverseFreeze", "BayesMCprior", "BayesDataPrior", "genFitPow", "genFitPow2"};

// newest file in scanDir whose name contains every token
TString findNewest(std::vector<TString> tokens){
  TSystemDirectory dir("d", scanDir); TList *l = dir.GetListOfFiles(); TString best; Long_t bestT = 0;
  if(!l) return best;
  TIter it(l); TObject *o;
  while((o = it())){ TString n = o->GetName(); bool ok = n.EndsWith(".root");
    for(auto &t : tokens) ok = ok && n.Contains(t);
    if(!ok) continue;
    Long_t id, fl, mt; Long64_t sz; gSystem->GetPathInfo(Form("%s%s", scanDir, n.Data()), &id, &sz, &fl, &mt);
    if(mt > bestT){ bestT = mt; best = Form("%s%s", scanDir, n.Data()); } }
  return best;
}
// slices of coarse class ci summed (ultraFine file), or the nominal class
TH2D* classMatrix(TFile *f, const char *fmt, int ci, const char *tag, double k = -1.){
  const bool ultra = TString(f->GetName()).Contains("ultraFineCentBins");
  TH2D *s = nullptr;
  for(int si = ultra ? coarseSliceLo[ci] : ci + 1; si <= (ultra ? coarseSliceHi[ci] : ci + 1); si++){
    TH2D *h = nullptr; f->GetObject(k < 0. ? Form(fmt, si) : Form(fmt, si, k), h);
    if(!h) return nullptr;
    if(!s){ s = (TH2D*) h->Clone(Form("%s_%d", tag, ci)); s->SetDirectory(nullptr); } else s->Add(h);
  }
  return s;
}
// unfolded / true, numerator errors only (the truth's MC errors are not the method's)
TH1D* ratioTo(TH1D *u, TH1D *t, const char *name){
  TH1D *r = (TH1D*) u->Clone(name); r->SetDirectory(nullptr);
  for(int b = 1; b <= r->GetNbinsX(); b++){ double a = u->GetBinContent(b), c = t->GetBinContent(b);
    if(a > 0. && c > 0.){ r->SetBinContent(b, a/c); r->SetBinError(b, u->GetBinError(b)/c); } else { r->SetBinContent(b, 0.); r->SetBinError(b, 0.); } }
  return r;
}
} // namespace croe
using namespace croe;

void closureReverseUnfold_evenOdd_PF(const char *evenPath = "", const char *oddPath = ""){
  setJetCollection("PFJets");
  TString fe = evenPath, fo = oddPath;
  if(fe == "") fe = findNewest({"PYTHIAHYDJET_response", "_evenEvents_", "leadMuTagEventReweight", "ultraFineCentBins"});
  if(fo == "") fo = findNewest({"PYTHIAHYDJET_response", "_oddEvents_", "leadMuTagEventReweight", "ultraFineCentBins"});
  if(fe == "" || fo == ""){ printf("ERROR: even / odd event-weighted rescan not found in %s -- pass the paths\n", scanDir); return; }
  if(fe == fo) printf("WARNING: the same file for both halves -- train = test, a plumbing check only\n");
  TFile *fE = TFile::Open(fe), *fO = TFile::Open(fo), *fC = TFile::Open(chainPath);
  for(TFile *f : {fE, fO, fC}) if(!f || f->IsZombie()){ printf("ERROR: an input did not open\n"); return; }
  printf("even (pseudo-data) %s\nodd  (response)    %s\n", gSystem->BaseName(fe), gSystem->BaseName(fo));
  initPlotStyle();
  gSystem->mkdir(gSystem->DirName(outPath), true); gSystem->mkdir(gSystem->DirName(figPath), true);
  TFile *out = TFile::Open(outPath, "RECREATE");
  const std::vector<double> extE = bExtEdges(NEdge, edges);
  TH1D *rat[4][NShape][NMeth] = {{{nullptr}}};

  for(int ci = 0; ci < 4; ci++){
    const TString cTag = Form("C%d", ci + 1); const char *c = cTag.Data();   // a TString: Form() rotates its buffer, a bare pointer gets overwritten
    TH1D *meas = nullptr, *Unom = nullptr; fC->GetObject(Form("bJetPt_meas_%s", c), meas); fC->GetObject(Form("bJetPt_unf_%s", c), Unom);
    TH2D *Ro = classMatrix(fO, matFmt, ci, "Ro"), *Re = classMatrix(fE, matFmt, ci, "Re");
    if(!meas || !Unom || !Ro || !Re){ printf("ERROR: inputs missing for %s\n", c); return; }
    clipResponseOutliers(Ro, 100., false, c); clipResponseOutliers(Re, 100., false, c);
    TH2D *RoExt = rebin2DTo(Ro, extE, Form("RoExt_%s", c));
    printf("\n===== PbPb %s =====\n", coarseLabel[ci]);
    for(int k = 0; k < NShape; k++){
      // the even pseudo matrix
      TH2D *P = nullptr; TString sn = shapeName[k];
      if(sn == "none") P = (TH2D*) Re->Clone("P");
      else if(sn.BeginsWith("distTilt")){ P = classMatrix(fE, tiltFmt, ci, "P", sn == "distTilt0.3" ? 0.3 : 0.5); if(P) clipResponseOutliers(P, 100., false, c); }
      else if(sn == "soft0.5") P = curvedTilt(Re, 0.5, 0., "P");
      else if(sn == "soft1.0") P = curvedTilt(Re, 1.0, 0., "P");
      else { TH1D *tMC = genOnEdges(Re, "tMC"); P = dataLikeTilt(Re, Unom, tMC, "P"); delete tMC; }
      if(!P){ printf("  %-12s: pseudo matrix missing in the even file\n", shapeName[k]); continue; }
      P->SetDirectory(nullptr);
      TH1D *pd = recoOnEdges(P, Form("pd_%s_%d", c, k)), *tt = genOnEdges(P, Form("tt_%s_%d", c, k));
      for(int b = 1; b < NEdge; b++){ double m = meas->GetBinContent(b); pd->SetBinError(b, m > 0. ? pd->GetBinContent(b)*meas->GetBinError(b)/m : 0.); }
      TH1D *U[NMeth];
      { RU r = reverseUnfold(Ro, pd, "pow", "extrap", Form("%s_%d_e", c, k)); U[0] = r.T; }
      { RU r = reverseUnfold(Ro, pd, "pow", "freeze", Form("%s_%d_f", c, k)); U[1] = r.T; }
      U[2] = unfoldOnExt<RooUnfoldResponse, RooUnfoldBayes>(RoExt, pd, NEdge, edges, recoFloor, nIterChain[ci], Form("bMC_%s_%d", c, k));
      { auto unfoldFine = [&](TH2D *fine, TH1D *&truthOut){ TH2D *r2 = rebin2DTo(fine, extE, "cR2"); TH1D *u = unfoldOnExt<RooUnfoldResponse, RooUnfoldBayes>(r2, pd, NEdge, edges, recoFloor, nIterChain[ci], "cU", &truthOut); delete r2; return u; };
        const double kt = fitPriorTilt(Ro, unfoldFine, 80., 300., 8, false);
        TH2D *Rt = tiltGenRows(Ro, kt, "cRt"), *Rte = rebin2DTo(Rt, extE, "cRte");
        U[3] = unfoldOnExt<RooUnfoldResponse, RooUnfoldBayes>(Rte, pd, NEdge, edges, recoFloor, nIterChain[ci], Form("bDD_%s_%d", c, k));
        delete Rt; delete Rte; }
      GF g1 = genFit(Ro, pd, "pow", Form("%s_%d_g1", c, k)), g2 = genFit(Ro, pd, "pow2", Form("%s_%d_g2", c, k));
      U[4] = g1.T; U[5] = g2.T;
      const double gChi2[NMeth] = {-1, -1, -1, -1, g1.ndf > 0 ? g1.chi2/g1.ndf : -1, g2.ndf > 0 ? g2.chi2/g2.ndf : -1};
      printf("  %-12s unfolded / true:   ", shapeName[k]); for(int b = 4; b < NEdge - 1; b++) printf("   %3.0f-%3.0f       ", edges[b-1], edges[b]); printf("\n");
      for(int m = 0; m < NMeth; m++){
        rat[ci][k][m] = ratioTo(U[m], tt, Form("closure_%s_%s_%s", methName[m], shapeName[k], c));
        printf("    %-16s", methName[m]);
        for(int b = 4; b < NEdge - 1; b++) printf("  %.3f +- %.3f ", rat[ci][k][m]->GetBinContent(b), rat[ci][k][m]->GetBinError(b));
        if(gChi2[m] >= 0.) printf("   fit chi2/ndf %.2f", gChi2[m]);
        printf("\n");
        out->cd(); rat[ci][k][m]->Write();
      }
      delete P; delete pd; delete tt;
    }
    delete RoExt;
  }
  { out->cd(); TNamed a("evenFile", fe.Data()); a.Write(); TNamed b("oddFile", fo.Data()); b.Write(); }
  out->Close();

  // figure: rows = truth shapes (none dropped), columns = classes; reverse vs Bayes (data prior)
  const int kDraw[5] = {1, 2, 3, 4, 5};
  TCanvas *cv = new TCanvas("ccl", "", 4*400, 5*330); cv->Divide(4, 5, 0.001, 0.001);
  const char *hx[NMeth] = {okabeHex[6], okabeHex[1], okabeHex[5], hexData, okabeHex[3], okabeHex[7]};
  const int mk[NMeth] = {markFilledCircle, markOpenCircle, markOpenSquare, markFilledSquare, markFilledDiamond, markCross};
  const bool drawM[NMeth] = {true, false, false, true, true, true};   // reverse, Bayes (data prior), genFit pow / pow2
  for(int r = 0; r < 5; r++) for(int ci = 0; ci < 4; ci++){
    cv->cd(r*4 + ci + 1); const int k = kDraw[r];
    gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.09); gPad->SetBottomMargin(0.14);
    TH1F *fr = gPad->DrawFrame(80., 0.6, 300., 1.8); fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle("unfolded / true");
    fr->GetXaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleSize(0.055); fr->GetXaxis()->SetLabelSize(0.05); fr->GetYaxis()->SetLabelSize(0.05);
    TLine *l = new TLine(80., 1., 300., 1.); l->SetLineStyle(7); l->SetLineColor(kGray+2); l->Draw();
    TLegend *lg = (r == 0 && ci == 0) ? makeLegend(0.18, 0.62, 0.70, 0.88, 0.050) : nullptr;
    for(int m = 0; m < NMeth; m++){ if(!rat[ci][k][m] || !drawM[m]) continue;
      TH1D *h = (TH1D*) rat[ci][k][m]->Clone(); h->SetDirectory(nullptr);
      for(int b = 1; b < NEdge; b++) if(edges[b-1] < 80. - 1e-6 || edges[b] > 300. + 1e-6 || h->GetBinContent(b) <= 0.){ h->SetBinContent(b, -999.); h->SetBinError(b, 0.); }
      styleH(h, hx[m], mk[m], mk[m] == markFilledDiamond ? 1.6 : 1.1); h->Draw("E1 X0 same"); if(lg) lg->AddEntry(h, methName[m], "pe"); }
    if(lg) lg->Draw();
    TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.055); la.DrawLatex(0.17, 0.93, Form("%s, truth: %s", coarseLabel[ci], shapeName[k]));
  }
  savePdfTight(cv, figPath); delete cv;
  printf("\nwrote %s and %s\n", outPath, figPath);
}
