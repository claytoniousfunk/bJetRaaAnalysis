// b jets per Z and b / inclusive with FORWARD FOLDING ("genFit") instead of Bayes,
// PF MBcaloMatched chain (2026-10-09). Copied from reverseUnfoldSys_PF.C; writes
//   rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_genFit.root
// with the Bayes file's histogram names, so plotSpectrumPerZ_oneClass_PF.C(<cls>,"b",
// "PF_MBcaloMatched_JEUppCorr_genFit") and the other readers draw it unchanged.
//
// Unfolding, per system: the response's gen rows x w(g) = A (g/100)^-(k + t ln(g/100))
// ("pow2"), A, k, t fitted (chi2, reco 70-300 GeV, the measured spectrum's errors) so
// the folded reco matches the measured b spectrum; truth = the gen projection of the
// reweighted response (genFit, reverseUnfoldReweightCore.h). Responses: the current-
// generation event-weighted rescans (PbPb: the full _leadMuTagEventReweight file, the
// configuration of the even/odd closure halves; pp: the PYTHIA _leadMuTagEventReweight
// file). The fit retunes the gen shape, so the event weight only sets its start.
// Nominal = the Bayes file's h_nom x (genFit truth / Bayes unfolded) per system, bin
// by bin (every later correction is a bin-by-bin factor).
//
// Uncertainties, relative:
//   stat.          the measured spectrum's errors through the best-fit reweighted
//                  response, binned (setTruthErrors) -- grows with pT; the fit
//                  covariance would pool all bins (user, 2026-10-08)
//   unfoldingBias  NEW: |closure - 1| on the DATA-LIKE truth, divided by the method's
//                  own no-distortion closure (the even/odd statistical floor), from
//                  src/unfoldTest/closureReverseUnfold_evenOdd_PF.C (genFitPow2), PbPb.
//                  pp has no even/odd halves: same-sample data-like closure (train = test,
//                  no floor), flagged. Uncorrelated between systems
//   dropped        prior, iterations (Bayes only)
//   all others     kept at their Bayes relative size (purity incl. tplStat, JEU, JER,
//                  recoFloor, responseStat, muon eff., tag frequency, N_Z, mass window,
//                  inclusive-side sources)
// NOT included: the function-form choice (pow vs pow2) and the even/odd response-
// statistics floor (5-16%, larger than responseStat) -- both open.
//
// Also: figures/fullChain_PF_MBcaloMatched/13_genFit/bJetsPerZ_genFitOverBayes.pdf
// Usage, from src/calculateBJetsPerZ/ (after the Bayes chain, bJetsPerZSys_PF_PbPb.C and
// the even/odd closure):
//   root -l -b -q -e 'gSystem->Load("/home/clayton/Programs/RooUnfold/build/libRooUnfold.so");
//                     gInterpreter->AddIncludePath("/home/clayton/Programs/RooUnfold/build");' genFitUnfoldSys_PF.C
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TKey.h"
#include "TNamed.h"
#include "TSystem.h"
#include <map>
#include <cmath>
#include "../../headers/plotting/coarseCent.h"
#include "../../headers/functions/clipResponseOutliers.h"
#include "../../headers/functions/jetCollectionInputs.h"
#include "../../headers/plotting/plotStyle.h"
#include "../../headers/functions/reverseUnfoldReweightCore.h"   // namespace rvu: genFit, curvedTilt, dataLikeTilt, projections
#include "TCanvas.h"
#include "TLatex.h"
#include "TBox.h"
#include "TLine.h"

namespace gfs {
const char *base = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const char *rescanPPPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIA/"
  "PYTHIA_DiJet_response_manualJEC_pThat-15_mu12_pTmu-15_tight_jetTrkMaxFilter_doPThatCorrelationFilterTight_leadMuTagEventReweight_2026-10-8.root";
const char *closurePath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/unfoldTest/closureReverseUnfold_evenOdd_PF.root";
const char *gfFigDir = "/home/clayton/Analysis/code/bJetRaaAnalysis/figures/fullChain_PF_MBcaloMatched/13_genFit/";
const char *rescanPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIAHYDJET/"
  "PYTHIAHYDJET_response_DiJet_manualJEC_anaMuTag_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_"
  "jetTrkMaxFilter_doPThatCorrelationFilterTight_leadMuTagEventReweight_2026-10-8_ultraFineCentBins.root";
const int NS5 = 5; const char *sysTag[NS5] = {"pp", "C1", "C2", "C3", "C4"};
const int NQ = 24;
// as bJetsPerZSys_PF_PbPb.C: 0..4 b per Z; 5..8 b PbPb/pp C1..C4; 9..11 b RCP C1..C3;
// 12..15 b/incl PbPb/pp; 16..18 b/incl RCP; 19..23 b fraction per system
void qSys(int q, int &a, int &b, bool &bi){
  if(q >= 19){ bi = true; a = q - 19; b = -1; return; }
  bi = q >= 12;
  int r = bi ? q - 12 + 5 : q;
  if(r < 5){ a = r; b = -1; } else if(r < 9){ a = r - 4; b = 0; } else { a = r - 8; b = 4; }
}
TString qTag(int q){
  int a, b; bool bi; qSys(q, a, b, bi);
  TString p = bi ? "bOverIncl" : "b";
  if(b < 0) return Form("%s_%s", p.Data(), sysTag[a]);
  return Form("%s_%s_C%d", p.Data(), b == 0 ? "PbPbOverPP" : "RCP", a);
}
int bOnlyQ(int q){ return q >= 19 ? q - 19 : (q >= 12 ? q - 7 : q); }   // the b-only quantity of a b / incl one
} // namespace gfs
using namespace gfs;

// stat. errors and truth from the best-fit reweighted response; returns the fit
TH1D* genFitTruth(TH2D *R, TH1D *meas, const char *tag, GF &g){
  g = genFit(R, meas, "pow2", tag);
  TH2D *Rw = curvedTilt(R, g.k, g.t, Form("Rw_%s", tag)); Rw->Scale(g.A);
  TH1D *T = genOnEdges(Rw, Form("T_%s", tag)), *Mr = recoOnEdges(Rw, Form("Mr_%s", tag));
  setTruthErrors(T, Rw, Mr, meas);
  delete Rw; delete Mr;
  return T;
}
TH2D* classMat(TFile *f, int ci, const char *tag){
  TH2D *s = nullptr;
  for(int si = coarseSliceLo[ci]; si <= coarseSliceHi[ci]; si++){
    TH2D *h = nullptr; f->GetObject(Form("h_matchedRecoJetPt_genJetPt_bJets_C%d_muTagged", si), h);
    if(!h) return nullptr;
    if(!s){ s = (TH2D*) h->Clone(Form("%s_%d", tag, ci)); s->SetDirectory(nullptr); } else s->Add(h);
  }
  return s;
}

void genFitUnfoldSys_PF(){
  setJetCollection("PFJets"); initPlotStyle();
  const TString bayesPath = Form("%s/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr.root", base);
  const TString outPath   = Form("%s/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_genFit.root", base);
  TFile *fB = TFile::Open(bayesPath);
  TFile *fC = TFile::Open(Form("%s/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity.root", base));
  TFile *fSpp = TFile::Open(Form("%s/rootFiles/MuTagMuTrigBJetSpectra/Data/bJetSpectrum_PFJets_pp.root", base));
  TFile *fUpp = TFile::Open(Form("%s/rootFiles/CorrectedBJetSpectra/Data/unfoldedBJetSpectrum_PFJets_pp.root", base));
  TFile *fS = TFile::Open(rescanPath), *fSP = TFile::Open(rescanPPPath), *fCl = TFile::Open(closurePath);
  for(TFile *f : {fB, fC, fSpp, fUpp, fS, fSP, fCl}) if(!f || f->IsZombie()){ printf("ERROR: an input did not open\n"); return; }

  TH1D *ref = nullptr; fB->GetObject("h_nom_b_pp", ref);
  if(!ref){ printf("ERROR: h_nom_b_pp missing in the Bayes file\n"); return; }
  const int NB = ref->GetNbinsX();
  std::vector<std::vector<double>> k(NS5, std::vector<double>(NB + 1, 0.)), st(NS5, k[0]), ub(NS5, k[0]);
  TH1D *Tsave[NS5] = {nullptr}, *Usave[NS5] = {nullptr};
  for(int s = 0; s < NS5; s++){
    TH1D *meas = nullptr, *U = nullptr; TH2D *R = nullptr;
    if(s == 0){
      TH1D *hD = nullptr, *hU = nullptr; fSpp->GetObject("h_bJetPt", hD); fUpp->GetObject("h_bJetPt_unfolded", hU);
      TH2D *r = nullptr; fSP->GetObject("h_matchedRecoJetPt_genJetPt_bJets_muTagged", r);
      if(!hD || !hU || !r){ printf("ERROR: pp inputs missing\n"); return; }
      meas = (TH1D*) hD->Clone("meas_pp"); U = (TH1D*) hU->Clone("bayes_pp");
      for(TH1D *h : {meas, U}){ h->SetDirectory(nullptr); for(int b = 1; b <= NB; b++){ double w = h->GetBinWidth(b); h->SetBinContent(b, h->GetBinContent(b)*w); h->SetBinError(b, h->GetBinError(b)*w); } }
      R = (TH2D*) r->Clone("R_pp"); R->SetDirectory(nullptr);
    } else {
      fC->GetObject(Form("bJetPt_meas_%s", sysTag[s]), meas); fC->GetObject(Form("bJetPt_unf_%s", sysTag[s]), U);
      R = classMat(fS, s - 1, "R");
      if(!meas || !U || !R){ printf("ERROR: inputs for %s missing\n", sysTag[s]); return; }
    }
    clipResponseOutliers(R, 100., false, sysTag[s]);
    GF g; TH1D *T = genFitTruth(R, meas, sysTag[s], g);
    // unfolding bias: PbPb from the even/odd closure (data-like / none), pp same-sample data-like closure
    std::vector<double> bias(NB + 1, 0.);
    if(s > 0){
      TH1D *dl = nullptr, *no = nullptr; fCl->GetObject(Form("closure_genFitPow2_dataLike_%s", sysTag[s]), dl); fCl->GetObject(Form("closure_genFitPow2_none_%s", sysTag[s]), no);
      if(!dl || !no){ printf("ERROR: genFitPow2 closure missing for %s -- rerun closureReverseUnfold_evenOdd_PF.C\n", sysTag[s]); return; }
      for(int b = 1; b <= NB; b++) if(dl->GetBinContent(b) > 0. && no->GetBinContent(b) > 0.) bias[b] = fabs(dl->GetBinContent(b)/no->GetBinContent(b) - 1.);
    } else {
      TH1D *tMC = genOnEdges(R, "tMCpp"); TH2D *P = dataLikeTilt(R, U, tMC, "Ppp");
      TH1D *pd = recoOnEdges(P, "pdpp"), *tt = genOnEdges(P, "ttpp");
      for(int b = 1; b <= NB; b++){ double m = meas->GetBinContent(b); pd->SetBinError(b, m > 0. ? pd->GetBinContent(b)*meas->GetBinError(b)/m : 0.); }
      GF gc = genFit(R, pd, "pow2", "ppClo");
      for(int b = 1; b <= NB; b++) if(gc.T->GetBinContent(b) > 0. && tt->GetBinContent(b) > 0.) bias[b] = fabs(gc.T->GetBinContent(b)/tt->GetBinContent(b) - 1.);
      delete tMC; delete P; delete pd; delete tt;
    }
    for(int b = 1; b <= NB; b++){
      double t = T->GetBinContent(b), u = U->GetBinContent(b);
      k[s][b]  = (t > 0. && u > 0.) ? t/u : 0.;
      st[s][b] = t > 0. ? T->GetBinError(b)/t : 0.;
      ub[s][b] = bias[b];
    }
    Tsave[s] = T; Usave[s] = U;
    printf("%-3s genFit: k = %+.3f, t = %+.2f, fit chi2/ndf %.1f/%d\n    genFit / Bayes:", sysTag[s], g.k, g.t, g.chi2, g.ndf);
    for(int b = 1; b <= NB; b++) if(ref->GetBinLowEdge(b) >= 80. - 1e-6 && k[s][b] > 0.) printf("  %3.0f %.3f", ref->GetBinLowEdge(b), k[s][b]);
    printf("\n    stat %%:"); for(int b = 1; b <= NB; b++) if(ref->GetBinLowEdge(b) >= 80. - 1e-6 && k[s][b] > 0.) printf("  %5.1f", 100*st[s][b]);
    printf("\n    unfolding bias %%%s:", s == 0 ? " (same-sample)" : ""); for(int b = 1; b <= NB; b++) if(ref->GetBinLowEdge(b) >= 80. - 1e-6 && k[s][b] > 0.) printf("  %5.1f", 100*ub[s][b]);
    printf("\n");
  }

  // source names present in the Bayes file (from b_pp)
  std::vector<TString> srcNames;
  { TIter it(fB->GetListOfKeys()); TKey *key;
    while((key = (TKey*) it())){ TString n = key->GetName();
      if(n.BeginsWith("h_sysRel_") && n.EndsWith("_b_pp") && n != "h_sysRel_total_b_pp") srcNames.push_back(n(9, n.Length() - 9 - 5)); } }
  printf("Bayes sources:"); for(auto &n : srcNames) printf(" %s", n.Data()); printf("\n");

  TFile *fo = TFile::Open(outPath, "RECREATE");
  auto comb = [&](const std::vector<std::vector<double>> &u, int a, int b, int i){ double x = u[a][i]; double y = b >= 0 ? u[b][i] : 0.; return sqrt(x*x + y*y); };
  auto getH = [&](const TString &n){ TH1D *h = nullptr; fB->GetObject(n, h); return h; };
  for(int q = 0; q < NQ; q++){
    int a, b; bool bi; qSys(q, a, b, bi);
    const TString t = qTag(q), tb = qTag(bOnlyQ(q));
    TH1D *n0 = getH("h_nom_" + t), *s0 = getH("h_statRel_" + t), *s0b = getH("h_statRel_" + tb);
    if(!n0 || !s0 || !s0b){ printf("ERROR: %s missing in the Bayes file\n", t.Data()); return; }
    TH1D *v  = (TH1D*) n0->Clone("h_nom_" + t); v->SetDirectory(nullptr);
    TH1D *sv = (TH1D*) s0->Clone("h_statRel_" + t); sv->SetDirectory(nullptr);
    TH1D *to = (TH1D*) s0->Clone("h_sysRel_total_" + t); to->SetDirectory(nullptr); to->Reset(); to->SetTitle("total systematic;#it{p}_{T}^{jet} [GeV];relative uncertainty");
    std::vector<TH1D*> outS;
    // the b-only Bayes stat. of this quantity, to isolate the inclusive part
    for(int i = 1; i <= NB; i++){
      double y = n0->GetBinContent(i);
      double kk = k[a][i]/(b >= 0 ? k[b][i] : 1.);
      if(y <= 0. || k[a][i] <= 0. || (b >= 0 && k[b][i] <= 0.)){ v->SetBinContent(i, 0.); v->SetBinError(i, 0.); sv->SetBinContent(i, 0.); continue; }
      double incl2 = bi ? TMath::Max(0., pow(s0->GetBinContent(i), 2) - pow(s0b->GetBinContent(i), 2)) : 0.;
      double sr = sqrt(pow(comb(st, a, b, i), 2) + incl2);
      v->SetBinContent(i, y*kk); v->SetBinError(i, y*kk*sr); sv->SetBinContent(i, sr);
    }
    std::vector<double> t2(NB + 1, 0.);
    for(auto &src : srcNames){
      if(src == "prior" || src == "iterations") continue;
      TH1D *h = getH("h_sysRel_" + src + "_" + t), *hb = getH("h_sysRel_" + src + "_" + tb);
      if(!h){ printf("ERROR: h_sysRel_%s_%s missing\n", src.Data(), t.Data()); return; }
      const bool repl = false;   // genFit: every kept source at its Bayes relative size
      TH1D *o = (TH1D*) h->Clone(Form("h_sysRel_%s_%s", src.Data(), t.Data())); o->SetDirectory(nullptr);
      for(int i = 1; i <= NB; i++){
        if(v->GetBinContent(i) <= 0.){ o->SetBinContent(i, 0.); continue; }
        if(repl){
          double incl2 = bi && hb ? TMath::Max(0., pow(h->GetBinContent(i), 2) - pow(hb->GetBinContent(i), 2)) : 0.;
          double nb = 0.;
          o->SetBinContent(i, sqrt(nb*nb + incl2));
        }
        t2[i] += pow(o->GetBinContent(i), 2);
      }
      outS.push_back(o);
    }
    { TH1D *o = (TH1D*) to->Clone("h_sysRel_unfoldingBias_" + t); o->SetDirectory(nullptr); o->Reset();
      o->SetTitle("unfolding bias (data-like closure);#it{p}_{T}^{jet} [GeV];relative uncertainty");
      for(int i = 1; i <= NB; i++){ if(v->GetBinContent(i) <= 0.) continue; double x = comb(ub, a, b, i); o->SetBinContent(i, x); t2[i] += x*x; }   // b only
      outS.push_back(o); }
    for(int i = 1; i <= NB; i++) if(v->GetBinContent(i) > 0.) to->SetBinContent(i, sqrt(t2[i]));
    fo->cd(); v->Write(); sv->Write(); to->Write(); for(auto o : outS) o->Write();
    if(q >= 5 && q <= 8){
      TH1D *tb0 = getH("h_sysRel_total_" + t);
      printf("%-24s  pT    Bayes (stat, sys)          genFit (stat, sys)\n", t.Data());
      for(int i = 1; i <= NB; i++) if(v->GetBinContent(i) > 0. && v->GetBinLowEdge(i) >= 80. - 1e-6)
        printf("   %3.0f-%3.0f  %.3f (%4.1f%%, %4.1f%%)    %.3f (%4.1f%%, %4.1f%%)\n", v->GetBinLowEdge(i), v->GetBinLowEdge(i) + v->GetBinWidth(i),
               n0->GetBinContent(i), 100*s0->GetBinContent(i), 100*tb0->GetBinContent(i), v->GetBinContent(i), 100*sv->GetBinContent(i), 100*to->GetBinContent(i));
    }
  }
  { TNamed m("method", "forward folding (genFit pow2): response gen rows x A (g/100)^-(k + t ln(g/100)) fitted to the measured b spectrum, reco 70-300; "
                       "PbPb = full event-weighted PYTHIA+HYDJET rescan, pp = event-weighted PYTHIA rescan; nominal = Bayes file x genFit/Bayes per system; "
                       "prior and iterations dropped, + unfoldingBias (data-like closure, even/odd for PbPb, same-sample for pp); stat = binned data errors");
    m.Write(); TNamed r("rescanPbPb", rescanPath); r.Write(); TNamed r2("rescanPP", rescanPPPath); r2.Write(); TNamed bp("bayesFile", bayesPath.Data()); bp.Write(); TNamed cl("closureFile", closurePath); cl.Write(); }
  fo->Close();
  printf("wrote %s\n", outPath.Data());

  // figure: genFit / Bayes unfolded b spectrum per system, genFit stat. bars (Bayes stat. as a band)
  { gSystem->mkdir(gfFigDir, true);
    TCanvas *cv = new TCanvas("cgf", "", 3*420, 2*380); cv->Divide(3, 2, 0.001, 0.001);
    const char *lab[NS5] = {"pp", "PbPb 0-10%", "PbPb 10-30%", "PbPb 30-50%", "PbPb 50-80%"};
    for(int s = 0; s < NS5; s++){
      cv->cd(s + 1); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.08); gPad->SetBottomMargin(0.14);
      TH1F *fr = gPad->DrawFrame(80., 0.5, 300., 1.6); fr->GetXaxis()->SetTitle("#it{p}_{T}^{jet} [GeV]"); fr->GetYaxis()->SetTitle("genFit / Bayes (unfolded b jets)");
      fr->GetXaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleSize(0.050); fr->GetYaxis()->SetTitleOffset(1.3);
      TLine *l = new TLine(80., 1., 300., 1.); l->SetLineStyle(7); l->SetLineColor(kGray+2); l->Draw();
      TH1D *r = (TH1D*) Tsave[s]->Clone(Form("gfr%d", s)); r->SetDirectory(nullptr);
      for(int b = 1; b <= NB; b++){ double u = Usave[s]->GetBinContent(b), t = Tsave[s]->GetBinContent(b), lo = r->GetBinLowEdge(b);
        if(u <= 0. || t <= 0. || lo < 80. - 1e-6 || lo >= 300. - 1e-6){ r->SetBinContent(b, -999.); r->SetBinError(b, 0.); continue; }
        r->SetBinContent(b, t/u); r->SetBinError(b, t/u*st[s][b]);
        const double eu = Usave[s]->GetBinError(b)/u;
        TBox *bx = new TBox(lo, 1. - eu, lo + r->GetBinWidth(b), 1. + eu); bx->SetFillColorAlpha(kGray, 0.4); bx->SetLineWidth(0); bx->Draw(); }
      styleH(r, hexCorrected, markFilledCircle, 1.2); r->Draw("E1 X0 same");
      TLatex la; la.SetNDC(); la.SetTextFont(42); la.SetTextSize(0.055); la.DrawLatex(0.18, 0.93, lab[s]);
      if(s == 0){ TLegend *lg = makeLegend(0.18, 0.72, 0.80, 0.88, 0.048); lg->AddEntry(r, "genFit (pow2), stat.", "pe");
        TH1D *bb = (TH1D*) r->Clone("bbLeg"); bb->SetFillColorAlpha(kGray, 0.4); bb->SetLineWidth(0); lg->AddEntry(bb, "Bayes stat.", "f"); lg->Draw(); }
    }
    savePdfTight(cv, Form("%sbJetsPerZ_genFitOverBayes.pdf", gfFigDir)); delete cv; }
}
