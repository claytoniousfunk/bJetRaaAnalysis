// b jets per Z and b / inclusive with the "reverse unfolding" instead of Bayes,
// PF MBcaloMatched chain (2026-10-08). Writes a copy of
//   rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr.root
// (bJetsPerZSys_PF_PbPb.C(true,"PFJets")) with the same histogram names, so the
// results macros draw it unchanged (plotRZ_bVsInclusive_PF.C,
// plotDoubleRatio_bOverIncl_PF.C, plotBJetRZ_vsATLAS_PF.C, variant "reverseUnfold").
//
// NOMINAL b-jet unfolding since 2026-10-09 (user): the results macros read this file
// by default (variant "reverseUnfold"); the Bayes file stays their input.
// Unfolding, per system: the OFFLINE reverse unfolding -- the response's reco
// columns x w(r), w = power-law fit of the measured / MC reco b spectrum on
// 70-300 GeV, extrapolated below the floor; truth = gen projection
// (reverseUnfoldReweight_PF_PbPb.C / _pp.C: bJetPt_reverse_<sys>). A per-jet weight
// on reco pT only, so scaling the reco columns IS the reweighted rescan, with the
// weight refitted to the current data. The 2026-10-08 event-weighted PbPb rescan
// (bJetPt_scanWeighted_<cls>) agrees within ~5% below 200 GeV, but its weights
// were fitted to the pre-2026-10-09 purities (reco now off by 0-20%), so it is
// only a cross-check (until 2026-10-09 it was the PbPb nominal).
// Nominal = the Bayes file's h_nom x (reverse truth / Bayes unfolded) per system,
// bin by bin (every later correction is a bin-by-bin factor): b per Z k_a,
// PbPb/pp and R_CP k_a / k_b, b / incl and the b fraction likewise.
//
// Uncertainties, relative, per quantity:
//   stat.            the method's own: data errors through the weights
//                    (setTruthErrors), the inclusive part of the Bayes stat. kept
//   dropped          prior, iterations (Bayes only)
//   recoFloor (b)    replaced by belowFloorWeight: |w frozen at 70 GeV / w
//                    extrapolated - 1| on the truth, offline, uncorrelated between systems
//   responseStat     kept at its Bayes value (same responses)
//   unfoldingBias    NEW 2026-10-09: the method's non-closure on the DATA-LIKE truth,
//                    |closure(dataLike) / closure(none) - 1|, from the even/odd
//                    closure (closureReverseUnfold_evenOdd_PF.C, method "reverse"),
//                    PbPb; dividing by the no-distortion closure removes the halves'
//                    statistical floor, which stays open (5-16%). pp has no
//                    halves: same-sample data-like closure, flagged. Uncorrelated
//                    between systems; on b / incl only its b part
//   all others       kept at their Bayes relative size (purity, JEU, JER, muon eff.,
//                    tag frequency, N_Z, mass window, inclusive-side sources); JEU and
//                    JER were evaluated with Bayes and are assumed to carry over
// The inclusive part of a replaced source on b / incl is kept: incl^2 = (b/incl)^2 -
// (b only)^2 from the Bayes file.
// NOT included: the closure for truths far from the data (soft tilts: +42-79% at
// 80-100 GeV in 0-10%) and the even/odd response-statistics floor.
//
// Output  rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_reverseUnfold.root
// Usage, from src/calculateBJetsPerZ/ (after both reverseUnfoldReweight macros, PbPb
// with the rescan as 3rd argument):
//   root -l -b -q reverseUnfoldSys_PF.C
//   root -l -b -q 'reverseUnfoldSys_PF.C("_noFlatJEU")'   // from bJetsPerZSys_PF_PbPb.C(true,"PFJets",true)
//   root -l -b -q 'reverseUnfoldSys_PF.C("",true)'         // without unfoldingBias, _noUnfBias file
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
#include "../../headers/functions/reverseUnfoldReweightCore.h"   // namespace rvu: reverseUnfold, dataLikeTilt, projections

namespace rus {
const char *base = "/home/clayton/Analysis/code/bJetRaaAnalysis";
const char *rescanPath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/scanningOuput/PYTHIAHYDJET/"
  "PYTHIAHYDJET_response_DiJet_manualJEC_anaMuTag_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_"
  "jetTrkMaxFilter_doPThatCorrelationFilterTight_leadMuTagEventReweight_2026-10-8_ultraFineCentBins.root";
const char *closurePath = "/home/clayton/Analysis/code/bJetRaaAnalysis/rootFiles/unfoldTest/closureReverseUnfold_evenOdd_PF.root";
const int NS = 5; const char *sysTag[NS] = {"pp", "C1", "C2", "C3", "C4"};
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
} // namespace rus
using namespace rus;

// tag: Bayes-file variant, e.g. "_noFlatJEU" -> ..._JEUppCorr_noFlatJEU.root in, ..._reverseUnfold_noFlatJEU.root out
// noUnfBias: drop the unfoldingBias source (2026-10-20, user: it is the ratio of two
//   closures that share the halves' statistical fluctuations, mostly noise);
//   _noUnfBias appended to the output name
void reverseUnfoldSys_PF(TString tag = "", bool noUnfBias = false){
  setJetCollection("PFJets");
  const TString bayesPath = Form("%s/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr%s.root", base, tag.Data());
  const TString outPath   = Form("%s/rootFiles/systematics/bJetsPerZSys_PF_MBcaloMatched_JEUppCorr_reverseUnfold%s%s.root", base, tag.Data(), noUnfBias ? "_noUnfBias" : "");
  TFile *fB = TFile::Open(bayesPath);
  TFile *fC = TFile::Open(Form("%s/rootFiles/BJetPerZ_PFJets/bJetChain_PFJets_PbPb_dedicatedPurity.root", base));
  TFile *fRP = TFile::Open(Form("%s/rootFiles/BJetPerZ_PFJets/reverseUnfold_PFJets_PbPb.root", base));
  TFile *fRpp = TFile::Open(Form("%s/rootFiles/CorrectedBJetSpectra/Data/reverseUnfold_PFJets_pp.root", base));
  TFile *fCl = TFile::Open(closurePath);
  for(TFile *f : {fB, fC, fRP, fRpp, fCl}) if(!f || f->IsZombie()){ printf("ERROR: an input did not open\n"); return; }

  // per system: k = reverse / Bayes, new stat., below-floor and response-stat sources
  TH1D *ref = nullptr; fB->GetObject("h_nom_b_pp", ref);
  if(!ref){ printf("ERROR: h_nom_b_pp missing in the Bayes file\n"); return; }
  const int NB = ref->GetNbinsX();
  std::vector<std::vector<double>> k(NS, std::vector<double>(NB + 1, 0.)), st(NS, k[0]), bf(NS, k[0]), ub(NS, k[0]), ubRaw(NS, k[0]);
  for(int s = 0; s < NS; s++){
    TH1D *T = nullptr, *U = nullptr, *Tx = nullptr, *Tf = nullptr;
    if(s == 0){ fRpp->GetObject("bJetPt_reverse_pp", T); fRpp->GetObject("bJetPt_bayes_pp", U); Tx = T; fRpp->GetObject("bJetPt_reverseFreeze_pp", Tf); }
    else { fRP->GetObject(Form("bJetPt_reverse_%s", sysTag[s]), T); fC->GetObject(Form("bJetPt_unf_%s", sysTag[s]), U);
           Tx = T; fRP->GetObject(Form("bJetPt_reverseFreeze_%s", sysTag[s]), Tf); }
    if(!T || !U || !Tx || !Tf){ printf("ERROR: inputs for %s missing -- run reverseUnfoldReweight_PF_PbPb.C with the rescan, and _pp.C\n", sysTag[s]); return; }
    if(T->GetNbinsX() != NB || U->GetNbinsX() != NB){ printf("ERROR: %s on another axis\n", sysTag[s]); return; }
    // unfolding bias: PbPb from the even/odd closure, pp from a same-sample data-like closure
    std::vector<double> bias(NB + 1, 0.), biasRaw(NB + 1, 0.);
    if(s > 0){
      TH1D *dl = nullptr, *no = nullptr; fCl->GetObject(Form("closure_reverse_dataLike_%s", sysTag[s]), dl); fCl->GetObject(Form("closure_reverse_none_%s", sysTag[s]), no);
      if(!dl || !no){ printf("ERROR: reverse closure missing for %s -- run closureReverseUnfold_evenOdd_PF.C\n", sysTag[s]); return; }
      for(int b = 1; b <= NB; b++) if(dl->GetBinContent(b) > 0. && no->GetBinContent(b) > 0.){ bias[b] = fabs(dl->GetBinContent(b)/no->GetBinContent(b) - 1.); biasRaw[b] = fabs(dl->GetBinContent(b) - 1.); }
    } else {
      TH2D *R0 = nullptr;
      for(const std::string &fn : ppRespFiles){ TFile *f = TFile::Open(Form("%s%s", ppRespDir, fn.c_str())); TH2D *r = nullptr; if(f && !f->IsZombie()) f->GetObject(ppRespName, r);
        if(!r){ printf("ERROR: pp response missing\n"); return; } if(!R0){ R0 = (TH2D*) r->Clone("R0pp"); R0->SetDirectory(nullptr); } else R0->Add(r); }
      clipResponseOutliers(R0, 100., false, "pp");
      TFile *fSpp = TFile::Open(Form("%s/rootFiles/MuTagMuTrigBJetSpectra/Data/bJetSpectrum_PFJets_pp.root", base)); TH1D *hD = nullptr; if(fSpp) fSpp->GetObject("h_bJetPt", hD);
      if(!hD){ printf("ERROR: pp measured spectrum missing\n"); return; }
      TH1D *tMC = genOnEdges(R0, "tMCpp"); TH2D *P = dataLikeTilt(R0, U, tMC, "Ppp");
      TH1D *pd = recoOnEdges(P, "pdpp"), *tt = genOnEdges(P, "ttpp");
      for(int b = 1; b <= NB; b++){ double m = hD->GetBinContent(b); pd->SetBinError(b, m > 0. ? pd->GetBinContent(b)*hD->GetBinError(b)/m : 0.); }
      RU rc = reverseUnfold(R0, pd, "pow", "extrap", "ppClo");
      for(int b = 1; b <= NB; b++) if(rc.T->GetBinContent(b) > 0. && tt->GetBinContent(b) > 0.) biasRaw[b] = bias[b] = fabs(rc.T->GetBinContent(b)/tt->GetBinContent(b) - 1.);
      delete tMC; delete P; delete pd; delete tt; delete R0;
    }
    for(int b = 1; b <= NB; b++){
      double t = T->GetBinContent(b), u = U->GetBinContent(b);
      k[s][b]  = (t > 0. && u > 0.) ? t/u : 0.;
      st[s][b] = t > 0. ? T->GetBinError(b)/t : 0.;
      bf[s][b] = Tx->GetBinContent(b) > 0. ? fabs(Tf->GetBinContent(b)/Tx->GetBinContent(b) - 1.) : 0.;
      ub[s][b] = bias[b]; ubRaw[s][b] = biasRaw[b];
    }
    printf("%-3s reverse / Bayes:", sysTag[s]); for(int b = 1; b <= NB; b++) if(ref->GetBinLowEdge(b) >= 80. - 1e-6 && k[s][b] > 0.) printf("  %3.0f %.3f", ref->GetBinLowEdge(b), k[s][b]);
    printf("\n    stat %%:"); for(int b = 1; b <= NB; b++) if(ref->GetBinLowEdge(b) >= 80. - 1e-6 && k[s][b] > 0.) printf("  %4.1f", 100*st[s][b]);
    printf("   below-floor %%:"); for(int b = 1; b <= NB; b++) if(ref->GetBinLowEdge(b) >= 80. - 1e-6 && k[s][b] > 0.) printf("  %4.1f", 100*bf[s][b]);
    printf("\n    unfolding bias %%%s:", s == 0 ? " (same-sample)" : " (dataLike / none)"); for(int b = 1; b <= NB; b++) if(ref->GetBinLowEdge(b) >= 80. - 1e-6 && k[s][b] > 0.) printf("  %4.1f", 100*ub[s][b]);
    if(s > 0){ printf("   [|dataLike - 1| %%:"); for(int b = 1; b <= NB; b++) if(ref->GetBinLowEdge(b) >= 80. - 1e-6 && k[s][b] > 0.) printf("  %4.1f", 100*ubRaw[s][b]); printf("]"); }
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
      const bool repl = src == "recoFloor";
      TH1D *o = (TH1D*) h->Clone(Form("h_sysRel_%s_%s", src == "recoFloor" ? "belowFloorWeight" : src.Data(), t.Data())); o->SetDirectory(nullptr);
      if(src == "recoFloor") o->SetTitle("below-floor weight (extrapolated vs frozen at 70 GeV);#it{p}_{T}^{jet} [GeV];relative uncertainty");
      for(int i = 1; i <= NB; i++){
        if(v->GetBinContent(i) <= 0.){ o->SetBinContent(i, 0.); continue; }
        if(repl){
          double incl2 = bi && hb ? TMath::Max(0., pow(h->GetBinContent(i), 2) - pow(hb->GetBinContent(i), 2)) : 0.;
          double nb = comb(bf, a, b, i);
          o->SetBinContent(i, sqrt(nb*nb + incl2));
        }
        t2[i] += pow(o->GetBinContent(i), 2);
      }
      outS.push_back(o);
    }
    if(!noUnfBias){ TH1D *o = (TH1D*) to->Clone("h_sysRel_unfoldingBias_" + t); o->SetDirectory(nullptr); o->Reset();
      o->SetTitle("unfolding non-closure (data-like closure);#it{p}_{T}^{jet} [GeV];relative uncertainty");
      for(int i = 1; i <= NB; i++){ if(v->GetBinContent(i) <= 0.) continue; double x = comb(ub, a, b, i); o->SetBinContent(i, x); t2[i] += x*x; }   // b only
      outS.push_back(o); }
    for(int i = 1; i <= NB; i++) if(v->GetBinContent(i) > 0.) to->SetBinContent(i, sqrt(t2[i]));
    fo->cd(); v->Write(); sv->Write(); to->Write(); for(auto o : outS) o->Write();
    if(q >= 5 && q <= 8){
      TH1D *tb0 = getH("h_sysRel_total_" + t);
      printf("%-24s  pT    Bayes (stat, sys)          reverse (stat, sys)\n", t.Data());
      for(int i = 1; i <= NB; i++) if(v->GetBinContent(i) > 0. && v->GetBinLowEdge(i) >= 80. - 1e-6)
        printf("   %3.0f-%3.0f  %.3f (%4.1f%%, %4.1f%%)    %.3f (%4.1f%%, %4.1f%%)\n", v->GetBinLowEdge(i), v->GetBinLowEdge(i) + v->GetBinWidth(i),
               n0->GetBinContent(i), 100*s0->GetBinContent(i), 100*tb0->GetBinContent(i), v->GetBinContent(i), 100*sv->GetBinContent(i), 100*to->GetBinContent(i));
    }
  }
  { TNamed m("method", Form("reverse unfolding (NOMINAL, 2026-10-09): offline reco-column reweight, w = power-law fit of meas / MC reco on 70-300 GeV, pp and PbPb; "
                       "nominal = Bayes file x reverse/Bayes per system; prior and iterations dropped, recoFloor -> belowFloorWeight%s", noUnfBias ? "; NO unfoldingBias (dropped)" : ", + unfoldingBias (data-like closure: even/odd dataLike/none for PbPb, same-sample for pp)"));
    m.Write(); TNamed cl("closureFile", closurePath); cl.Write(); TNamed bp("bayesFile", bayesPath.Data()); bp.Write(); }
  fo->Close();
  printf("wrote %s\n", outPath.Data());
}
