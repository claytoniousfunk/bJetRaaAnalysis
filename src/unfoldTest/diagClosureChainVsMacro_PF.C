// Diagnostic (2026-11-05): why do the chain's in-chain tilted-truth closure
// (inclusiveJetsPerZSys_PF.C, dataLikeNopt) and unfoldClosureTest.C disagree on the
// same calo-matched PYTHIA+HYDJET response? Replays the CHAIN's closure (fine 5 GeV
// response, reco floor, truth = gen rows x (g/100)^-0.3, pseudo-data = the tilted
// matrix folded, unfolded with the untilted matrix, compared on the reporting axis
// 80-500 GeV) for four response choices:
//   class  : 0-10% (slices 1-2 summed, what the chain uses) or the 0-5% slice alone
//            (what unfoldClosureTest.C reads as "C1" from an ultraFine file)
//   flavor : allJets (the chain) or b + c + ud + s + g, i.e. without the "x" jets of
//            undetermined flavor (unfoldClosureTest.C's default for PF jets)
// Prints B^2 vs N and unfolded / truth per reporting bin at N = 4 and 10.
//
// Usage, from src/unfoldTest/ (RooUnfold loaded):
//   root -l -b -q -e '<load RooUnfold>' 'diagClosureChainVsMacro_PF.C(60.)'

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"
#include "../../headers/plotting/coarseCent.h"

namespace dcc {
const char *respFile = "../../rootFiles/scanningOuput/PYTHIAHYDJET/PYTHIAHYDJET_response_DiJet_manualJEC_caloJetMatched_anaMuTag_pThat-15_mu12_pTmu-15_tight_vzReweight_hiBinReweight_hiBinShift-10_jetTrkMaxFilter_doPThatCorrelationFilterTight_2026-10-6_ultraFineCentBins.root";
const double ed[] = {80, 90, 100, 110, 130, 150, 180, 200, 240, 280, 350, 500};
const int ne = sizeof(ed)/sizeof(ed[0]) - 1;
TH2D* floorR(const TH2D *r, double fl, const char *n){
  TH2D *t = (TH2D*) r->Clone(n); t->SetDirectory(nullptr);
  for(int ix = 0; ix <= t->GetNbinsX()+1; ix++) if(t->GetXaxis()->GetBinUpEdge(ix) <= fl + 1e-6)
    for(int iy = 0; iy <= t->GetNbinsY()+1; iy++){ t->SetBinContent(ix, iy, 0.); t->SetBinError(ix, iy, 0.); }
  return t;
}
TH1D* coarse(const TH1D *h, const char *n){
  TH1D *o = new TH1D(n, "", ne, ed); o->SetDirectory(nullptr);
  for(int i = 1; i <= h->GetNbinsX(); i++){ int j = o->FindBin(h->GetBinCenter(i)); if(j >= 1 && j <= ne) o->AddBinContent(j, h->GetBinContent(i)); }
  return o;
}
TH2D* getResp(TFile *f, bool cls010, bool noX, const char *n){
  const char *fl[5] = {"bJets", "cJets", "udJets", "sJets", "gJets"};
  TH2D *sum = nullptr;
  for(int k = 0; k < (noX ? 5 : 1); k++){
    TString base = Form("h_matchedRecoJetPt_genJetPt_%s", noX ? fl[k] : "allJets");
    TH2D *h = nullptr;
    if(cls010) h = coarseSum2(f, base, 0, Form("%s_%d", n, k));
    else { TH2D *t = nullptr; f->GetObject(base + "_C1", t); if(t){ h = (TH2D*) t->Clone(Form("%s_%d", n, k)); h->SetDirectory(nullptr); } }
    if(!h){ printf("ERROR: %s missing\n", base.Data()); return nullptr; }
    if(!sum) sum = h; else { sum->Add(h); delete h; }
  }
  sum->SetName(n); return sum;
}
}

void diagClosureChainVsMacro_PF(double floor = 60., double tilt = 0.3, bool clamp40 = false, bool only010all = false)
{
  using namespace dcc;
  TFile *f = TFile::Open(respFile);
  if(!f || f->IsZombie()){ printf("ERROR: response file\n"); return; }
  printf("reco floor %.0f GeV, truth weight (g/100)^%+.2f%s, reporting axis 80-500 GeV\n", floor, -tilt, clamp40 ? " (g clamped to [40, 500] as unfoldClosureTest.C)" : "");
  for(int cl = 1; cl >= 0; cl--) for(int nx = 0; nx <= 1; nx++){
    if(only010all && (cl != 1 || nx != 0)) continue;
    TH2D *R = getResp(f, cl == 1, nx == 1, Form("R_%d_%d", cl, nx));
    if(!R) return;
    // tilted copy
    TH2D *P = (TH2D*) R->Clone(Form("P_%d_%d", cl, nx)); P->SetDirectory(nullptr);
    for(int iy = 1; iy <= P->GetNbinsY(); iy++){ const double g = P->GetYaxis()->GetBinCenter(iy); if(g <= 0.) continue;
      const double gg = clamp40 ? TMath::Min(TMath::Max(g, 40.), 500.) : g; const double w = pow(gg/100., -tilt); for(int ix = 0; ix <= P->GetNbinsX()+1; ix++){ P->SetBinContent(ix, iy, P->GetBinContent(ix, iy)*w); P->SetBinError(ix, iy, P->GetBinError(ix, iy)*w); } }
    TH2D *Rf = floorR(R, floor, "Rf"), *Pf = floorR(P, floor, "Pf");
    TH1D *truthR = R->ProjectionY("tR", 1, R->GetNbinsX()); truthR->SetDirectory(nullptr);
    TH1D *mMC = Rf->ProjectionX("mMC", 1, Rf->GetNbinsY()); mMC->SetDirectory(nullptr);
    TH1D *pd = Pf->ProjectionX("pd", 1, Pf->GetNbinsY()); pd->SetDirectory(nullptr);
    TH1D *tt = P->ProjectionY("tt", 1, P->GetNbinsX()); tt->SetDirectory(nullptr);
    TH1D *T = coarse(tt, "T");
    double xFrac = 0.;
    if(nx == 0){ TH2D *Rn = getResp(f, cl == 1, true, "Rn"); xFrac = 1. - Rn->Integral()/R->Integral(); delete Rn; }
    RooUnfoldResponse ru(mMC, truthR, Rf, "ru", "");
    printf("\n== %s, %s%s\n   B^2 vs N:", cl ? "0-10% (slices 1-2)" : "0-5% slice", nx ? "no x jets" : "allJets", nx ? "" : Form(" (x jets %.0f%% of entries)", 100.*xFrac));
    std::vector<TH1D*> keep(21, nullptr);
    for(int N = 1; N <= 20; N++){
      RooUnfoldBayes ub(&ru, pd, N); ub.SetVerbose(0);
      TH1D *u = (TH1D*) ub.Hunfold(); u->SetDirectory(nullptr);
      TH1D *U = coarse(u, Form("U%d", N)); double b2 = 0.;
      if(N == 4 || N == 7){ double fb = 0., fm = 0.; int nb = 0;
        for(int i = 1; i <= u->GetNbinsX(); i++){ const double x = u->GetBinCenter(i); if(x < 80. || x > 500.) continue; const double t = tt->GetBinContent(i); if(t <= 0.) continue;
          const double r = u->GetBinContent(i)/t - 1.; fb += r*r; fm = TMath::Max(fm, fabs(r)); nb++; }
        printf(" [fine N=%d: B2 %.4f over %d bins, max %.1f%%]", N, fb, nb, 100.*fm); }
      for(int i = 1; i <= ne; i++) if(T->GetBinContent(i) > 0.) b2 += pow(U->GetBinContent(i)/T->GetBinContent(i) - 1., 2);
      printf(" %d:%.4f", N, b2);
      keep[N] = U; delete u;
    }
    printf("\n");
    for(int N : {4, 10, 20}){ printf("   u/t-1 (%%) N=%2d:", N); for(int i = 1; i <= 7; i++) printf(" %.0f-%.0f:%+.1f", ed[i-1], ed[i], 100.*(keep[N]->GetBinContent(i)/T->GetBinContent(i) - 1.)); printf("\n"); }
    for(auto h : keep) delete h;
    delete R; delete P; delete Rf; delete Pf; delete truthR; delete mMC; delete pd; delete tt; delete T;
  }
}
