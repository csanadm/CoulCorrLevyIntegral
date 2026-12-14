#include "CoulCorrCalc.h"
#include <boost/math/quadrature/gauss_kronrod.hpp>

// Constructor
CoulCorrCalc::CoulCorrCalc()
{
  HypCalculatorInstance = new HypCalculator();
  NMaxIter = 3;
  epsTolerance = 1e-2;
  Mc2 = Mass_Pi*1000.;
  betaT = 0;
  NFuncCalls = 0;
  fs_0 = 0.;
  fs_2k = 0.;
  exp_pieta = 0.;
  mhalf_2kR_alpha = 0.;
}

// Destructor
CoulCorrCalc::~CoulCorrCalc()
{
  delete HypCalculatorInstance;
}

// Set integration properties
void CoulCorrCalc::SetIntegrationProperties(int _NMaxIter, double _epsTolerance)
{
  NMaxIter = _NMaxIter;
  epsTolerance = _epsTolerance;
  
}

// No-Coulomb auxiliary correlation function term, with the pair-radius Rcc
double CoulCorrCalc::f_s(const double q, const double Rcc, const double alpha)
{
  if(betaT==0)
    return exp(-0.5 * pow(fabs(q*Rcc / (HBARC*1000.)), alpha)); // Rcc is in PCMS, spherical symmetry assumed in PCMS
  else
  {
    // Spherical averaging of f_s, with y=cos(theta), with Rcc in LCMS (spherical symmetry assumed in LCMS).
    // The integrand is exp(-0.5 * |q*Rcc/hbarc|^alpha * (1+betaT^2/(1-betaT^2)*y^2)^(alpha/2)); its y-independent
    // factors are computed once here instead of at every integration point (same operations, same order).
    double error = 0.;
    double lowerlim = -1.;
    double upperlim = 1.;
    const double mhalf_qR_alpha = -0.5 * pow(fabs(q*Rcc / (HBARC*1000.)), alpha);
    const double betafactor = betaT*betaT/(1.-betaT*betaT);
    const double halfalpha = alpha/2.;
    auto func = [mhalf_qR_alpha, betafactor, halfalpha](double y) { return exp(mhalf_qR_alpha * pow(1.+betafactor*y*y, halfalpha)); };
    double result = 0.5*boost::math::quadrature::gauss_kronrod<double, NGaussKronrod>::integrate(func, lowerlim, upperlim, NMaxIter, epsTolerance, &error);
    return result;
  }
}

// f_s(2kx) and f_s(2k/x). If betaT != 0 (when each f_s value is itself a numerical integral), the values
// are memoized, as the A1 and A2 integrals are evaluated at (mostly) the same x points.
void CoulCorrCalc::f_s_pair(const double x, const double k, const double Rcc, const double alpha, double& fs_kx, double& fs_kix)
{
  if(betaT == 0)
  {
    // f_s(q) = exp(-0.5*|q*Rcc/hbarc|^alpha), with |2k*x*Rcc/hbarc|^alpha = |2k*Rcc/hbarc|^alpha * x^alpha: one pow instead of two
    const double xalpha = pow(x, alpha);
    fs_kx  = exp(mhalf_2kR_alpha * xalpha);
    fs_kix = exp(mhalf_2kR_alpha / xalpha);
    return;
  }
  auto it = fs_memo.find(x);
  if(it != fs_memo.end())
  {
    fs_kx  = it->second.first;
    fs_kix = it->second.second;
    return;
  }
  fs_kx  = f_s(2.*k*x, Rcc, alpha);
  fs_kix = f_s(2.*k/x, Rcc, alpha);
  fs_memo.emplace(x, std::make_pair(fs_kx, fs_kix));
}

// Exact result for A_1,s
double CoulCorrCalc::A_1_s_wo_int(const double x, const double k, const double Rcc, const double alpha, const double eta)
{
  NFuncCalls++; //This is just for monitoring, can be commented out
  double fs_kx, fs_kix;
  f_s_pair(x, k, Rcc, alpha, fs_kx, fs_kix);
  double fs1_1 = (fs_kx  - fs_0) / x;
  double fs1_2 = (fs_kix - fs_0) / x;
  // pow(1. + 1./x, 2.*eta*I) and pow(1. + x, 2.*eta*I) (positive real base, imaginary exponent) are evaluated by the
  // library as polar(pow(base, 0.), 2.*eta*log(base)), with pow(base, 0.) = 1 exactly; written out here to save two pow calls
  complex<double> func_1 = polar(1., 2.*eta*log(1. + 1./x)) * HypCalculatorInstance->Fplus(1. / (x*x));
  complex<double> func_2 = polar(1., 2.*eta*log(1. + x)) *  HypCalculatorInstance->Fplus(x*x);
  return -2./eta * imag(fs1_1 * func_1 + fs1_2 * func_2);
}

// Exact result for A_2,s
double CoulCorrCalc::A_2_s_wo_int(const double x, const double k, const double Rcc, const double alpha, const double eta)
{
  NFuncCalls++; //This is just for monitoring, can be commented out
  double fs_kx, fs_kix;
  f_s_pair(x, k, Rcc, alpha, fs_kx, fs_kix);
  double func_1 = sin(eta * log((1. + x)/(1. - x))) / (x * (x + 1.));
  double func_2 = x * x * exp_pieta * (fs_kx - fs_2k) / (1. - x);
  double func_3 = (fs_kix - fs_2k) / (1. - x);
  return (2. / eta ) * (func_1 * func_2 - func_1 * func_3);
}

// The A1 numerical integral, with boost::math::quadrature::gauss_kronrod
// (uses the integrand-independent quantities set in FullCorrFuncValue before the call)
double CoulCorrCalc::A1_int(const double k, const double Rcc, const double alpha, const double eta)
{
  HypCalculatorInstance->initialize_eta(eta);

  double error = 0;
  double lowerlim = 0;
  double upperlim = 1;
  auto func = [this, k, Rcc, alpha, eta](double x) { return A_1_s_wo_int(x, k, Rcc, alpha, eta); };

  double result = boost::math::quadrature::gauss_kronrod<double, NGaussKronrod>::integrate(func, lowerlim, upperlim, NMaxIter, epsTolerance, &error);
  return result;
}

// The A2 numerical integral, with boost::math::quadrature::gauss_kronrod
// (uses the integrand-independent quantities set in FullCorrFuncValue before the call; the hypergeometric functions are not needed here)
double CoulCorrCalc::A2_int(const double k, const double Rcc, const double alpha, const double eta)
{
  double error = 0;
  double lowerlim = 0;
  double upperlim = 1;
  auto func = [this, k, Rcc, alpha, eta](double x) { return A_2_s_wo_int(x, k, Rcc, alpha, eta); };

  double result = boost::math::quadrature::gauss_kronrod<double, NGaussKronrod>::integrate(func, lowerlim, upperlim, NMaxIter, epsTolerance, &error);
  return result;
}

// Set the particle mass, argument in GeV/c^2
void CoulCorrCalc::SetParticleMass(const double mc2)
{
  Mc2 = mc2*1000; // Convert to MeV
}

// Set betaT
void CoulCorrCalc::SetBetaT(const double betat)
{
  betaT = betat;
}

// Calculating the Sommerfeld parameter eta
const double CoulCorrCalc::calc_eta(const double k)
{
  return FINESTRUCTURE_CONSTANT * Mc2 * 0.5 / k;
}

// Correlation function, for lambda=1, with Coulomb
double CoulCorrCalc::FullCorrFuncValue(const double alpha, const double R, const double Q)
{
  NFuncCalls = 0;
  double k = Q*500; //k = Q/2, but in MeV here
  double Rcc = R*pow(2.,1./alpha);
  double eta = calc_eta(k);
  double Gamow = (2. * M_PI * eta) / (exp(2. * M_PI * eta) - 1.);
  // Quantities that do not depend on the integration variable: computed once here, not at every integration point
  fs_0      = f_s(0., Rcc, alpha);
  fs_2k     = f_s(2.*k, Rcc, alpha);
  exp_pieta = exp(M_PI * eta);
  mhalf_2kR_alpha = -0.5 * pow(fabs(2.*k*Rcc / (HBARC*1000.)), alpha);
  fs_memo.clear();
  double A1 = A1_int(k, Rcc, alpha, eta);
  double A2 = A2_int(k, Rcc, alpha, eta);
  double value = Gamow * (1. + fs_2k + (eta / M_PI) * (A1 + A2));
  return value;
}

// Correlation function, incorporating the lambda value, via the Bowler-Sinyikov formula
double CoulCorrCalc::FullCorrFuncValueLambda(const double alpha, const double R, double lambda, const double Q)
{
  return 1 - lambda + lambda * FullCorrFuncValue(alpha, R, Q);
}

// Correlation function, without Coulomb, with lambda
double CoulCorrCalc::PureCorrFuncValueLambda(const double alpha, const double R, double lambda, const double Q)
{
  double Rcc = R*pow(2.,1./alpha);
  return 1.0 + lambda * f_s(Q*1000, Rcc, alpha);
}

// Coulomb correction, without the lambda value
double CoulCorrCalc::CoulCorrValue(const double alpha, const double R, const double Q)
{
  double CCvalue = FullCorrFuncValue(alpha, R, Q);
  // = PureCorrFuncValueLambda(alpha, R, 1.0, Q): FullCorrFuncValue has just computed f_s(2k, Rcc, alpha) with k = Q*500,
  // which is exactly f_s(Q*1000, Rcc, alpha), so it is reused here (relevant if betaT != 0, when f_s is an integral)
  double C0value = 1.0 + 1.0 * fs_2k;
  return CCvalue/C0value;
}

