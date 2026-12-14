#include <iostream>
#include <cmath>
#include "CoulCorrCalc.h"

using namespace std;

int main()
{
  // Create two instances of the CoulCorrCalc class: one without (betaT = 0) and one with the betaT correction
  CoulCorrCalc *cccinstance = new CoulCorrCalc();
  CoulCorrCalc *cccinstance_betaT = new CoulCorrCalc();
  // Declare parameter variables
  double alpha = 1.2;
  double R = 5.3;      // in the betaT case: the source radius in LCMS
  double lambda = 0.8;
  double betaT = 0.9;  // transverse velocity of the pair, betaT = KT/mT (0.9 corresponds to KT = 0.29 GeV/c for pions)
  cccinstance_betaT->SetBetaT(betaT);
  // Start loop for calculating the correlation function
  for(double Q=0.001; Q<0.2; Q+=0.001)
  {
    // Coulomb correction
    double CoulombCorr = cccinstance->CoulCorrValue(alpha, R, Q);
    // Pure (no Coulomb) correlation function, with the specified lambda value
    double PureCorrFunc = cccinstance->PureCorrFuncValueLambda(alpha, R, lambda, Q);
    // Full correlation function, including the Coulomb effect, with the specified lambda value
    double FullCorrFuncLambda = cccinstance->FullCorrFuncValueLambda(alpha, R, lambda, Q);
    // The same with betaT: Q and R are in LCMS, while the Coulomb correction is calculated in PCMS, at
    // QPCMS = QLCMS*sqrt(1-betaT^2/3), with spherical averaging over the source, as in betattest.cc.
    // The Coulomb correction then multiplies the pure (no Coulomb) LCMS correlation function.
    double QPCMS = Q*sqrt(1.-betaT*betaT/3.);
    double CoulombCorr_betaT = cccinstance_betaT->CoulCorrValue(alpha, R, QPCMS);
    double FullCorrFuncLambda_betaT = 1. - lambda + lambda*CoulombCorr_betaT*cccinstance->PureCorrFuncValueLambda(alpha, R, 1.0, Q);
    // Printout (the first four columns are the betaT = 0 results, the last two are the betaT results)
    cout << Q << "\t" << PureCorrFunc << "\t" << FullCorrFuncLambda << "\t" << CoulombCorr;
    cout <<      "\t" << FullCorrFuncLambda_betaT << "\t" << CoulombCorr_betaT << endl;
  }
  // Delete CoulCorrCalc instances and return
  delete cccinstance;
  delete cccinstance_betaT;
  return 0;
}

