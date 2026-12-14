#ifndef _HypCalculator_h_
#define _HypCalculator_h_

#include "functions.h"
#include <vector>

class HypCalculator
{
 public:
  HypCalculator();
  HypCalculator(const HypCalculator& myHypCalculator) = default; // copies all members (the old one copied only is_eta_initialized)
  ~HypCalculator();
  
  // For the below functions, more details can be found in DLMF: §15.8 at https://dlmf.nist.gov/15.8
  
  // Initializetion of eta, useful if 2F1 is calculated for the same eta for many z values, but at the same eta (from which a, b, c are derived)
  void initialize_eta(const double _eta);

  // Calculation of the final quantity, 2F1(ieta, 1+ieta, 1, x-i0), where x is real
  complex<double> Fplus(const double x);
  
  // Calculation of the final quantity, 2F1(-ieta, 1-ieta, 2, x-i0), where x is real
  complex<double> Fminus(const double x, const bool is_abovecut);
  
 private:
  // Calculation of the Gaussian 2F1 hypergeometric function 2F1(a,b;c;z), using the power series around z=0
  complex<double> Gauss_2F1_series0(const complex<double> a, const complex<double> b, const complex<double> c, const double z);

  // Calculation of the Gaussian 2F1 hypergeometric function 2F1(a,b;c;1-z), using Gauss_2F1_series0
  complex<double> Gauss_2F1_1mZ_noint(const complex<double> a, const complex<double> b, const complex<double> c, const double z); 
  
  // Calculation of the Gaussian 2F1 hypergeometric function 2F1(a,b;c;z, using the power series around z=0, at the initialized a, b, c values
  complex<double> Gauss_2F1_series0(const double z);
  
  // Calculation of the Gaussian 2F1 hypergeometric function 2F1(a,b;c;z, using the power series around z=0, at the initialized a_minus, b_minus, c_minus values
  complex<double> Gauss_2F1_series0_minus(const double z);
  
  // Calculation of the Gaussian 2F1 hypergeometric function 2F1(a,b;c;1-z), using Gauss_2F1_series0, at the initialized a, b, c values
  complex<double> Gauss_2F1_1mZ_noint(const double z);
  
  // Calculation of the Gaussian 2F1 hypergeometric function 2F1(a,b;c;1-z), using Gauss_2F1_series0, at the initialized a_minus, b_minus, c_minus values
  complex<double> Gauss_2F1_1mZ_noint_minus(const double z, const bool is_abovecut);
  
  // Calculation of the Gaussian 2F1 hypergeometric function 2F1(a,b;c;1/z), using Gauss_2F1_series0, at the initialized a, b, c values
  complex<double> Gauss_2F1_1perZ_noint(const double z);
  
  // Calculation of the Gaussian 2F1 hypergeometric function 2F1(a,b;c;1/z), using l'Hospital version of the power series, at a = ieta, b = 1+ieta, c=1.
  complex<double> Gauss_2F1_1perz_spec_c1(const double z);
  
  // Calculation of the Gaussian 2F1 hypergeometric function 2F1(a,b;c;1/z), using l'Hospital version of the power series, at a = -ieta, b = 1-ieta, c=2.
  complex<double> Gauss_2F1_1perz_spec_c2(const double z, const bool is_abovecut);
  
  // Initialization of the eta-dependent constants needed only by Fminus (done lazily, on the first Fminus call for a given eta)
  void initialize_eta_minus();

  // Extends the z-independent coefficient tables used in Gauss_2F1_1perz_spec_c1 up to (at least) index nmax
  void extend_spec_c1_tables(const size_t nmax);

  // Internal constants and variables
  double EPSILON;
  double EPSILON_ABC;
  double euler_gamma;
  bool is_eta_initialized;
  bool is_minus_initialized;

  // eta-dependent, z-independent quantities, precomputed in initialize_eta
  complex<double> pref_1mZ;      // M_PI / sinabc * Gamma_c
  complex<double> c_1mZ_1;       // A+B+1.-C
  complex<double> a_1mZ_2;       // C-A
  complex<double> b_1mZ_2;       // C-B
  complex<double> c_1mZ_2;       // C+1.-A-B
  complex<double> abc_1mZ;       // A+B-C
  complex<double> Ieta;          // I*eta
  complex<double> mIeta;         // -I*eta
  complex<double> Ieta_m1;       // I*eta-1.
  // z-independent per-term factors of the series in Gauss_2F1_1perz_spec_c1 (cached, grown on demand)
  std::vector<complex<double> > spec_c1_X;  // 1. + I*eta/(n+1.)
  std::vector<complex<double> > spec_c1_Y;  // 1. + (I*eta-1.)/(n+2.)
  std::vector<complex<double> > spec_c1_DS; // 2.*eta/(n+1.+I*eta) - eta*(2.*n+3.)/(n*n+3.*n+2.)
  std::vector<complex<double> > spec_c1_P;  // X*Y
  // z-independent ratios of consecutive terms of the power series (cached per eta, grown on demand)
  std::vector<complex<double> > ser0_r;     // (A+n)(B+n)/((n+1)(C+n)), for Gauss_2F1_series0(z)
  std::vector<complex<double> > ser1mZ_r;   // (A+n)(B+n)/((n+1)(A+B+1-C+n)), for Gauss_2F1_1mZ_noint(z)
  complex<double> K1_1mZ;                   // pref_1mZ/Gamma_ab1c/Gamma_ca/Gamma_cb
  complex<double> K2_1mZ;                   // pref_1mZ/Gamma_a/Gamma_b/Gamma_c1ab
  void extend_ratio_table(std::vector<complex<double> >& r, const complex<double> c, const size_t nmax);

  complex<double> sinabc;
  complex<double> sinab;
  complex<double> Gamma_c;
  complex<double> Gamma_ab1c;
  complex<double> Gamma_ca;
  complex<double> Gamma_cb;
  complex<double> Gamma_a;
  complex<double> Gamma_b;
  complex<double> Gamma_c1ab;
  complex<double> A;
  complex<double> B;
  complex<double> C;

  complex<double> sinabc_minus;
  complex<double> sinab_minus;
  complex<double> Gamma_c_minus;
  complex<double> Gamma_ab1c_minus;
  complex<double> Gamma_ca_minus;
  complex<double> Gamma_cb_minus;
  complex<double> Gamma_a_minus;
  complex<double> Gamma_b_minus;
  complex<double> Gamma_c1ab_minus;
  complex<double> A_minus;
  complex<double> B_minus;
  complex<double> C_minus;

  double eta;
  double pieta_cth_pieta;
  complex<double> sinhpieta_pieta;
  complex<double> tilde_s0eta;
  complex<double> tilde_s0eta_c2;
  complex<double> tilde_nu0;
};

#endif // _HypCalculator_h_
