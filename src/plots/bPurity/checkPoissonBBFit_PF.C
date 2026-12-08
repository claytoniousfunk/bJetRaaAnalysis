// Check of headers/functions/poissonBBFit.h against the nominal simple surface fit (2026-12-01).
//
// For pp and the four PbPb classes and every jet-pT window, the window's data and b / c / light templates are built as in
// systematics_simpleSurface_PF.C (csys2d::build, 25 CSVv2 x 25 ptRel cells), copied into TH2Ds, and fitted with
// poissonBBFit(). The result is printed next to ssurf::psimple (p2d::fitWinMinuit). The two should agree.
//
// usage, from src/plots/bPurity/:
//    root -l -b -q -e '#define BJET_PT_7BINS 1' checkPoissonBBFit_PF.C

#include "../../systematics/systematics_simpleSurface_PF.C"
#include "../../../headers/functions/poissonBBFit.h"

using namespace ssurf;


////////////////////  copy one window into TH2Ds  ////////////////////

// x = ptRel, y = CSVv2 bin; counts and MC errors as in the Win struct
// cells without MC: the data are dropped, as psimple does

void windowToHists(const Win &X, TH2D *h_data, TH2D *h_b, TH2D *h_c, TH2D *h_l){

  TH2D *h_tpl[3] = {h_b, h_c, h_l};

  for(int k=0;k<K;k++){
    for(int j=0;j<nPR;j++){

      for(int F=0;F<NF;F++){
	h_tpl[F]->SetBinContent(j+1,k+1,X.t[F].n[k][j]);
	h_tpl[F]->SetBinError(j+1,k+1,sqrt(X.t[F].e2[k][j]));
      }

      double mcSum = X.t[0].n[k][j] + X.t[1].n[k][j] + X.t[2].n[k][j];
      if(mcSum > 0) h_data->SetBinContent(j+1,k+1,X.d[k][j]);
      else h_data->SetBinContent(j+1,k+1,0.0);

    }
  }

}


void checkPoissonBBFit_PF(){

  setvbuf(stdout, nullptr, _IOLBF, 0);
  setUniform();
  nFit = nPR;
  gsMult = 1.175;
  setJetCollection("PFJets");

  fDpp = TFile::Open(Form("%s/%s", repo, dataName));
  fMpp = TFile::Open(Form("%s/%s", repo, mcName));
  fDAA = TFile::Open(Form("%s/%s", repo, dataPbPb));
  for(int s=0;s<NS;s++) fS[s] = TFile::Open(Form("%s/%s", repo, Form(phFmt, sName[s])));

  if(!fDpp || !fMpp || !fDAA || !fS[0] || !fS[1] || !fS[2]){
    cout << "ERROR: missing inputs" << endl;
    return;
  }

  TH2D *h_data = new TH2D("h_data","",nPR,0,5,K,0,1);
  TH2D *h_b    = new TH2D("h_b","",nPR,0,5,K,0,1);
  TH2D *h_c    = new TH2D("h_c","",nPR,0,5,K,0,1);
  TH2D *h_l    = new TH2D("h_l","",nPR,0,5,K,0,1);
  h_data->Sumw2(); h_b->Sumw2(); h_c->Sumw2(); h_l->Sumw2();

  double maxDiff = 0.0;

  for(int ix=0;ix<NSY;ix++){

    int sy = order[ix];

    cout << endl << "::::: " << syName[sy] << " :::::" << endl;
    printf("  window   |  f_b poissonBBFit     |  f_b fitWinMinuit     |  difference  |  dev (this / existing)\n");

    for(int w=0;w<NW;w++){

      static Win X;
      if(!build(sy,w,X)) return;

      // existing fit
      Fit f = psimple(X);

      // this fit
      windowToHists(X,h_data,h_b,h_c,h_l);
      double result[4];
      poissonBBFit(h_data,h_b,h_c,h_l,X.rc,X.truthB,result);

      double diff = result[0] - f.fb;
      if(fabs(diff) > maxDiff) maxDiff = fabs(diff);

      printf("  %3.0f-%3.0f  |  %.4f +- %.4f     |  %.4f +- %.4f     |  %+.5f    |  %.1f / %.1f\n",
	     wLo[w], wHi[w], result[0], result[1], f.fb, f.efb, diff, result[2], f.dev);

    }
  }

  cout << endl << "largest |difference| in f_b = " << maxDiff << endl;

}
