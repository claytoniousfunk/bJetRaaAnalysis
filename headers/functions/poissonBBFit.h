#include <iostream>
#include "TFile.h"
#include "TH2D.h"
#include "TMath.h"
#include "TMinuit.h"
#include <TString.h>

// Poisson + Barlow-Beeston lite template fit of the muon ptRel x CSVv2 surface (2026-12-01).
//
// Same fit as the nominal simple surface fit (systematics_simpleSurface_PF.C, p2d::fitWinMinuit with the "MC" model),
// written out step by step with TMinuit.
//
// model in every cell (i = ptRel bin, j = CSVv2 bin):
//
//    mu_ij = N * [ f_b * b_ij/B  +  (1-f_b) * r_c * c_ij/C  +  (1-f_b) * (1-r_c) * l_ij/L ]
//
//    b_ij, c_ij, l_ij = MC template counts, B, C, L = their totals
//    r_c = c / (c + light) from MC (fixed)
//    N   = set so that sum(mu) = sum(data) in the cells we fit
//    f_b = the only free parameter
//
// Barlow-Beeston lite (Conway, arXiv:1103.0354): each cell gets one factor beta_ij on mu_ij for the MC statistics of the
// templates, with a Gaussian penalty of width sigma_ij = (MC error of mu_ij) / mu_ij. beta_ij is solved in closed form, so
// it never becomes a fit parameter.
//
// cells where no template has an MC entry are left out (data too).
//
// usage:
//
//    double result[4];
//    poissonBBFit(h_data, h_b, h_c, h_l, r_c, 0.4, result);
//    result[0] = f_b, result[1] = error on f_b, result[2] = deviance, result[3] = ndf
//
// histograms: x = ptRel, y = CSVv2, all with the same binning, counts (not normalized), bin errors = MC statistics


// histograms used inside the fcn
TH2D *hFit_data, *hFit_b, *hFit_c, *hFit_l;

double fitC_ratio = 0.0;          // r_c = c / (c + light), fixed
double fitTotalB = 0.0;           // template totals, set once per fit
double fitTotalC = 0.0;
double fitTotalL = 0.0;
double fitDeviance = 0.0;         // deviance of the last fcn call


////////////////////  expected counts in one cell  ////////////////////

// mu   = expected count from the templates
// var  = its variance from the MC statistics of the templates
// the overall normalization N is applied outside

void expectedCell(double fb, int i, int j, double &mu, double &var){

  double fracB = fb;
  double fracC = (1.0 - fb)*fitC_ratio;
  double fracL = (1.0 - fb)*(1.0 - fitC_ratio);

  // weight of one MC count of each flavor (a flavor with no MC contributes nothing)
  double wB = 0.0;
  double wC = 0.0;
  double wL = 0.0;
  if(fitTotalB > 0) wB = fracB/fitTotalB;
  if(fitTotalC > 0) wC = fracC/fitTotalC;
  if(fitTotalL > 0) wL = fracL/fitTotalL;

  mu  = wB*hFit_b->GetBinContent(i,j) + wC*hFit_c->GetBinContent(i,j) + wL*hFit_l->GetBinContent(i,j);

  var = wB*wB*pow(hFit_b->GetBinError(i,j),2) + wC*wC*pow(hFit_c->GetBinError(i,j),2) + wL*wL*pow(hFit_l->GetBinError(i,j),2);

}


////////////////////  is this cell in the fit?  ////////////////////

bool cellHasMC(int i, int j){

  double mcSum = hFit_b->GetBinContent(i,j) + hFit_c->GetBinContent(i,j) + hFit_l->GetBinContent(i,j);

  if(mcSum > 0) return true;
  else return false;

}


////////////////////  -ln(L), the function minuit minimizes  ////////////////////

void fcn_poissonBB(int &npar, double *gin, double &f, double *par, int iflag){

  double fb = par[0];

  int Nx = hFit_data->GetNbinsX();
  int Ny = hFit_data->GetNbinsY();

  // normalization: sum of mu = sum of data, over the cells in the fit
  double sumMu   = 0.0;
  double sumData = 0.0;

  for(int i=1;i<=Nx;i++){
    for(int j=1;j<=Ny;j++){
      if(!cellHasMC(i,j)) continue;
      double mu, var;
      expectedCell(fb,i,j,mu,var);
      sumMu   += mu;
      sumData += hFit_data->GetBinContent(i,j);
    }
  }

  double N = 1.0;
  if(sumMu > 0) N = sumData/sumMu;

  double nll = 0.0;
  double dev = 0.0;

  for(int i=1;i<=Nx;i++){
    for(int j=1;j<=Ny;j++){

      if(!cellHasMC(i,j)) continue;

      double mu, var;
      expectedCell(fb,i,j,mu,var);
      mu  = mu*N;
      var = var*N*N;

      if(mu < 1e-9) mu = 1e-9;

      double n = hFit_data->GetBinContent(i,j);

      if(var > 0){

	// Barlow-Beeston lite: beta solves  n/(mu*beta) - 1 = (beta - 1)/(mu*sigma2)
	double sigma2 = var/(mu*mu);
	double a      = 1.0 - mu*sigma2;
	double beta   = 0.5*(a + sqrt(a*a + 4.0*n*sigma2));

	double muBeta = mu*beta;
	if(muBeta < 1e-9) muBeta = 1e-9;

	double penalty = (beta - 1.0)*(beta - 1.0)/(2.0*sigma2);

	nll += muBeta - n*log(muBeta) + penalty;

	// deviance against the saturated model, with the MC-statistics penalty
	if(n > 0) dev += 2.0*(muBeta - n + n*log(n/muBeta)) + 2.0*penalty;
	else dev += 2.0*muBeta + 2.0*penalty;

      }
      else{

	// no MC error in this cell: plain Poisson
	nll += mu - n*log(mu);

	if(n > 0) dev += 2.0*(mu - n + n*log(n/mu));
	else dev += 2.0*mu;

      }
    }
  }

  fitDeviance = dev;

  f = nll;

}


////////////////////  the fit  ////////////////////

double poissonBBFit(TH2D *h_data,
		    TH2D *h_b,
		    TH2D *h_c,
		    TH2D *h_l,
		    double r_c,
		    double startValue = 0.4,
		    double *result = nullptr,
		    int returnValueIndex = 0
		    ){

  hFit_data = h_data;
  hFit_b    = h_b;
  hFit_c    = h_c;
  hFit_l    = h_l;
  fitC_ratio = r_c;

  fitTotalB = h_b->Integral();
  fitTotalC = h_c->Integral();
  fitTotalL = h_l->Integral();

  if(startValue < 0.1) startValue = 0.1;
  if(startValue > 0.9) startValue = 0.9;

  TMinuit *minuit = new TMinuit(1);
  minuit->SetPrintLevel(-1);
  minuit->SetFCN(fcn_poissonBB);
  minuit->SetErrorDef(0.5);   // -ln(L): one sigma at +0.5

  int ierflg = 0;
  double arglist[2];

  arglist[0] = 1;
  minuit->mnexcm("SET STRATEGY",arglist,1,ierflg);

  // f_b between 0 and 1
  minuit->mnparm(0,"fb",startValue,0.02,0.0,1.0,ierflg);

  arglist[0] = 200000;   // max calls
  arglist[1] = 0.1;      // tolerance
  minuit->mnexcm("MIGRAD",arglist,2,ierflg);
  int migradStatus = ierflg;

  minuit->mnexcm("HESSE",arglist,1,ierflg);

  double fb, fbError;
  minuit->GetParameter(0,fb,fbError);

  if(migradStatus != 0) cout << "::::: poissonBBFit: MIGRAD status " << migradStatus << " :::::" << endl;

  // deviance at the minimum
  int npar = 1;
  double par[1] = {fb};
  double f;
  fcn_poissonBB(npar,nullptr,f,par,3);

  // ndf: every cell in the histograms minus N and f_b (the convention of p2d::fitWinMinuit)
  int ndf = h_data->GetNbinsX()*h_data->GetNbinsY() - 2;

  if(result){
    result[0] = fb;
    result[1] = fbError;
    result[2] = fitDeviance;
    result[3] = ndf;
  }

  delete minuit;

  if(returnValueIndex == 1) return fbError;
  if(returnValueIndex == 2) return fitDeviance;
  if(returnValueIndex == 3) return fitDeviance/ndf;
  return fb;

}
