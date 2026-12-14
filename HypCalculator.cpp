#include "HypCalculator.h"

// Exactly equivalent to (abs(t) > eps), but avoids the costly hypot() call behind abs():
// |t|^2 is compared with eps^2 first, and abs() is only called when |t| is within a relative 1e-8
// of eps (or t is not finite), so the decision is always the same as that of abs(t) > eps.
static inline bool abs_greater(const complex<double>& t, const double eps)
{
  const double n2 = t.real()*t.real() + t.imag()*t.imag();
  const double e2 = eps*eps;
  if(n2 > e2*(1.+1e-8)) return true;
  if(n2 < e2*(1.-1e-8)) return false;
  return abs(t) > eps;
}

HypCalculator::HypCalculator()
{
  EPSILON = 1e-12;
  EPSILON_ABC = 1e-6;
  euler_gamma = 0.5772156649;

  complex<double> complex_zero(0., 0.);

  is_eta_initialized = false;
  is_minus_initialized = false;

  sinabc      = complex_zero;
  sinab       = complex_zero;
  Gamma_c     = Gamma(complex<double>(1., 0.)); // = Gamma(C), with C=1 not depending on eta
  Gamma_ab1c  = complex_zero;
  Gamma_ca    = complex_zero;
  Gamma_cb    = complex_zero;
  Gamma_a     = complex_zero;
  Gamma_b     = complex_zero;
  Gamma_c1ab  = complex_zero;

  A = complex_zero;
  B = complex_zero;
  C = complex_zero;

  sinabc_minus     = complex_zero; 
  sinab_minus      = complex_zero;
  Gamma_c_minus    = complex_zero;
  Gamma_ab1c_minus = complex_zero;
  Gamma_ca_minus   = complex_zero;
  Gamma_cb_minus   = complex_zero;
  Gamma_a_minus    = complex_zero;
  Gamma_b_minus    = complex_zero;
  Gamma_c1ab_minus = complex_zero;
  A_minus = complex_zero; 
  B_minus = complex_zero;
  C_minus = complex_zero;

  pieta_cth_pieta = 0.;
  tilde_s0eta = complex_zero;
  tilde_s0eta_c2 = complex_zero;
  tilde_nu0 = complex_zero;
  sinhpieta_pieta = complex_zero;

  pref_1mZ = complex_zero;
  c_1mZ_1  = complex_zero;
  a_1mZ_2  = complex_zero;
  b_1mZ_2  = complex_zero;
  c_1mZ_2  = complex_zero;
  abc_1mZ  = complex_zero;
  Ieta     = complex_zero;
  mIeta    = complex_zero;
  Ieta_m1  = complex_zero;

  eta = 0.;
};

HypCalculator::~HypCalculator()
{
}

// Note: the loop counter n is a double (it was a complex<double> with zero imaginary part before).
// This gives bit-identical results, because adding/dividing by (n,0) is the same as adding/dividing by n,
// but complex/real division is much cheaper than a complex/complex one (a call to __divdc3).
complex<double> HypCalculator::Gauss_2F1_series0(const complex<double> a, const complex<double> b, const complex<double> c, const double z)
{
  complex<double> result(-9999., 0);
  if(abs(z) < 0.9999)
  {
    double n = 0.;
    complex<double> term(1., 0);
    result = term;
    while(abs_greater(term, EPSILON))
    {
      term = term * z / (n + 1.) * (a + n) * (b + n) / (c + n);
      result += term;
      n += 1. ;
    }
  }
  return result;
}

complex<double> HypCalculator::Gauss_2F1_1mZ_noint(const complex<double> a, const complex<double> b, const complex<double> c, const double z)
{
  complex<double> result(-9999., 0);
  if(abs(1. - z) < 0.9999)
  {
    complex<double> _sinabc = sin(M_PI * (c-a-b));
    if(abs(_sinabc) > EPSILON_ABC)
      result = M_PI / _sinabc * Gamma(c) * ( Gauss_2F1_series0(a, b, a+b+1.-c, 1.-z) / Gamma(a+b+1.-c) / Gamma(c-a) / Gamma(c-b)
                                           - Gauss_2F1_series0(c-a, c-b, c+1.-a-b, 1.-z) / Gamma(a) / Gamma(b) / Gamma(c+1.-a-b) / pow(1.-z, a+b-c));
  }
  return result;
}

void HypCalculator::initialize_eta(const double _eta)
{
  // All quantities below depend only on eta: if they are already set for this eta, there is nothing to do
  if(is_eta_initialized && _eta == eta) return;

  eta = _eta;
  is_minus_initialized = false; // the constants needed only by Fminus are computed lazily, see initialize_eta_minus()
  
  complex<double> a(0., eta);
  complex<double> b(1., eta);
  complex<double> c(1., 0.);
  
  sinabc     = sin(M_PI * (c-a-b));  
  sinab      = sin(M_PI * (a-b));  
  // Gamma_c = Gamma(c) is computed in the constructor, as c=1 does not depend on eta
  Gamma_ab1c = Gamma(a+b+1.-c); 
  Gamma_ca   = Gamma(c-a); 
  Gamma_b    = Gamma(b); 
  Gamma_c1ab = Gamma(c+1.-a-b); 
  // a and c-b have zero real part, so Gamma() evaluates them via the reflection formula Gamma(z) = M_PI / sin(M_PI*z) / Gamma(1-z),
  // where 1-a = c-a and 1-(c-b) = b: the same expression is used here, with the already computed Gamma(c-a) and Gamma(b)
  Gamma_cb   = M_PI / sin(M_PI * (c-b)) / Gamma_b;
  Gamma_a    = M_PI / sin(M_PI * a) / Gamma_ca;
  A = a;
  B = b;
  C = c;
  
  if(eta == 0.)
  {
    pieta_cth_pieta = 1.;
    sinhpieta_pieta = 1.;
  }
  else
  {
    pieta_cth_pieta = M_PI * eta / tanh(M_PI * eta);
    sinhpieta_pieta = sinh(M_PI * eta) / (M_PI * eta);
  }
  
  complex<double> s0(2. * eta * euler_gamma - eta , -1. * pieta_cth_pieta);
  tilde_s0eta = s0;
  complex<double> ieta1(1., eta);
  tilde_s0eta += 2. * eta * digamma(ieta1);

  tilde_nu0 = -1. * eta;

  // z-independent combinations, computed with exactly the same expressions as before inside the z-dependent functions
  complex<double> I(0.,1.);
  pref_1mZ = M_PI / sinabc * Gamma_c;
  c_1mZ_1  = A+B+1.-C;
  a_1mZ_2  = C-A;
  b_1mZ_2  = C-B;
  c_1mZ_2  = C+1.-A-B;
  abc_1mZ  = A+B-C;
  Ieta     = I * eta;
  mIeta    = -I * eta;
  Ieta_m1  = I * eta - 1.;
  spec_c1_X.clear();
  spec_c1_Y.clear();
  spec_c1_DS.clear();
  spec_c1_P.clear();
  ser0_r.clear();
  ser1mZ_r.clear();
  K1_1mZ = pref_1mZ / Gamma_ab1c / Gamma_ca / Gamma_cb;
  K2_1mZ = pref_1mZ / Gamma_a / Gamma_b / Gamma_c1ab;

  is_eta_initialized = true;
}

void HypCalculator::initialize_eta_minus()
{
  complex<double> a_minus(0., -eta);
  complex<double> b_minus(1., -eta);
  complex<double> c_minus(2., 0.);

  sinabc_minus     = sin(M_PI * (c_minus-a_minus-b_minus));
  sinab_minus      = sin(M_PI * (a_minus-b_minus));
  Gamma_c_minus    = Gamma(c_minus);
  Gamma_ab1c_minus = Gamma(a_minus+b_minus+1.-c_minus);
  Gamma_ca_minus   = Gamma(c_minus-a_minus);
  Gamma_cb_minus   = Gamma(c_minus-b_minus);
  Gamma_a_minus    = Gamma(a_minus);
  Gamma_b_minus    = Gamma(b_minus);
  Gamma_c1ab_minus = Gamma(c_minus+1.-a_minus-b_minus);
  A_minus = a_minus;
  B_minus = b_minus;
  C_minus = c_minus;

  complex<double> I(0.,1.);
  complex<double> s0_c2(1. - pieta_cth_pieta, 2. * eta * euler_gamma - eta);
  tilde_s0eta_c2 = s0_c2;
  complex<double> mieta1(1., -eta);
  tilde_s0eta_c2 += 2. * I * eta * digamma(mieta1);

  is_minus_initialized = true;
}

void HypCalculator::extend_spec_c1_tables(const size_t nmax)
{
  const size_t newsize = (nmax / 16 + 1) * 16;
  for(size_t k = spec_c1_X.size(); k < newsize; k++)
  {
    const double n = (double)k;
    spec_c1_X.push_back(1. + Ieta / (n + 1.));
    spec_c1_Y.push_back(1. + Ieta_m1 / (n + 2.));
    spec_c1_P.push_back(spec_c1_X.back() * spec_c1_Y.back());
    spec_c1_DS.push_back(2. * eta /(n + 1. + Ieta) - eta * (2. * n + 3.)/(n * n + 3. * n + 2.));
  }
}

void HypCalculator::extend_ratio_table(std::vector<complex<double> >& r, const complex<double> c, const size_t nmax)
{
  const size_t newsize = (nmax / 16 + 1) * 16;
  for(size_t k = r.size(); k < newsize; k++)
  {
    const double n = (double)k;
    if(c.imag() == 0.)
      r.push_back((A + n) * (B + n) / ((n + 1.) * (c.real() + n)));
    else
      r.push_back((A + n) * (B + n) / ((n + 1.) * (c + n)));
  }
}

// Power series around z=0 at the initialized A, B, C, using the tabulated ratios of consecutive terms
complex<double> HypCalculator::Gauss_2F1_series0(const double z)
{
  complex<double> result(-9999., 0);
  if(is_eta_initialized)
  {
    if(abs(z) < 0.9999)
    {
      size_t k = 0;
      complex<double> term(1., 0);
      result = term;
      while(abs_greater(term, EPSILON))
      {
        if(k >= ser0_r.size()) extend_ratio_table(ser0_r, C, k);
        term *= z * ser0_r[k]; // ratio of consecutive terms: z*(A+n)(B+n)/((n+1)(C+n))
        result += term;
        k++;
      }
    }
  }
  return result;
}

// C_minus is real (=2) here, so dividing by its real part is the same as dividing by the complex (C_minus+n), only cheaper
complex<double> HypCalculator::Gauss_2F1_series0_minus(const double z)
{
  complex<double> result(-9999., 0);
  if(is_eta_initialized)
  {
    if(abs(z) < 0.9999)
    {
      const double Cre = C_minus.real();
      double n = 0.;
      complex<double> term(1., 0);
      result = term;
      while(abs_greater(term, EPSILON))
      {
        term = term * z / (n + 1.) * (A_minus + n) * (B_minus + n) / (Cre + n);
        result += term;
        n += 1. ;
      }
    }
  }
  return result;
}

complex<double> HypCalculator::Gauss_2F1_1mZ_noint(const double z)
{
  complex<double> result(-9999., 0);
  if(is_eta_initialized)
  {
    if(abs(1. - z) < 0.9999)
    {
      if(abs(sinabc) > EPSILON_ABC)
      {
        // The second series, 2F1(C-A, C-B; C+1-A-B; 1-z) = 2F1(1-i*eta, -i*eta; 1-2i*eta; 1-z), is the complex conjugate of the
        // first one, 2F1(i*eta, 1+i*eta; 1+2i*eta; 1-z), for real eta and z: only one series has to be summed
        const double w = 1.-z;
        size_t k = 0;
        complex<double> term(1., 0);
        complex<double> S = term;
        while(abs_greater(term, EPSILON))
        {
          if(k >= ser1mZ_r.size()) extend_ratio_table(ser1mZ_r, c_1mZ_1, k);
          term *= w * ser1mZ_r[k];
          S += term;
          k++;
        }
        result = K1_1mZ * S - K2_1mZ * conj(S) / pow(w, abc_1mZ);
      }
    }
  }
  return result;
}

complex<double> HypCalculator::Gauss_2F1_1mZ_noint_minus(const double z, const bool is_abovecut)
{
  complex<double> result(-9999., 0);
  complex<double> aux1(1.-z, 0.);
  complex<double> aux2(z-1., 0.);
  complex<double> aux = (is_abovecut ? aux2 : aux1);
  if(is_eta_initialized)
  {
    if(abs(1. - z) < 0.9999)
    {
      if(abs(sinabc_minus) > EPSILON_ABC)
        result = M_PI / sinabc_minus * Gamma_c_minus * ( Gauss_2F1_series0(A_minus, B_minus, A_minus+B_minus+1.-C_minus, 1.-z) / Gamma_ab1c_minus / Gamma_ca_minus
                                           / Gamma_cb_minus
                                            -Gauss_2F1_series0(C_minus-A_minus, C_minus-B_minus, C_minus+1.-A_minus-B_minus, 1.-z) 
                          / Gamma_a_minus / Gamma_b_minus / Gamma_c1ab_minus / pow( ( is_abovecut ? -1. : 1. ) * aux , A_minus+B_minus-C_minus));
    }
  }
  return result;
}

complex<double> HypCalculator::Gauss_2F1_1perZ_noint(const double z)
{
  complex<double> result(-9999., 0);
  if(is_eta_initialized)
  {
    if(abs(1./z) < 0.9999)
    {
      if(abs(sinab) > EPSILON_ABC)
      {
        result = M_PI / sinab * ( Gauss_2F1_series0(B + 1. -C, B, B + 1. - A, 1./z) / pow(-z, B) / Gamma_a / Gamma_cb - 
                                  Gauss_2F1_series0(A + 1. -C, A, A + 1. - B, 1./z) / pow(-z, A) / Gamma_b / Gamma_ca);
      }
      else
        ;
    }
  }
  return result;
}

// The z-independent per-term factors of the series are taken from tables (computed once per eta),
// so the loop no longer contains complex divisions.
complex<double> HypCalculator::Gauss_2F1_1perz_spec_c1(const double z)
{
  complex<double> result(-9999., 0.);
  complex<double> aux(-z, 0.);
  if(is_eta_initialized)
  {
    if(abs(1./z) < 0.9999)
    {
      const complex<double> logaux = log(aux);
      complex<double> s = - eta * logaux + tilde_s0eta; // ide beírtam egy mínuszt
      complex<double> nu = tilde_nu0 / z;
      const double invz = 1. / z;
      size_t k = 0; // = n
      complex<double> sum = nu * s;
      while(abs_greater(nu * s, EPSILON))
      {
        if(k >= spec_c1_X.size()) extend_spec_c1_tables(k);
        nu *= spec_c1_P[k] * invz;
        s += spec_c1_DS[k];
        sum += (nu * s);
        k++;
      }   
      result = sinhpieta_pieta * exp(mIeta * logaux) * (1. + sum); // = pow(aux, -I*eta), as evaluated by the library, reusing log(aux)
    }
  }
  return result;
}

complex<double> HypCalculator::Gauss_2F1_1perz_spec_c2(const double z, const bool is_abovecut)
{
  complex<double> result(-9999., 0.);
  complex<double> I(0.,1.);
  complex<double> aux1(-z, 0.);
  complex<double> aux2(z, 0.);
  complex<double> aux = (is_abovecut ? aux2 : aux1);
  if(is_eta_initialized)
  {
    if(abs(1./z) < 0.9999)
    {
      complex<double> s = - I * eta * log( ( is_abovecut ? -1. : 1. ) * aux) + tilde_s0eta_c2; // ide beírtam egy mínuszt
      complex<double> nu = 1. / z;
      double n = 0.;
      complex<double> sum = nu * s;
      while(abs_greater(nu * s, EPSILON))
      {
        nu = nu * (1. - (I * eta + 1.) / (n + 1.)) * (1. - (I * eta + 1.)/(n + 2.)) / z;
        s +=  I * eta /(n + 1. - I * eta) + I *eta / (n - I * eta) - I * eta * (2. * n + 3.)/(n * n + 3. * n + 2.);
        sum += (nu * s);
        n += 1.;
      }   
      result = sinhpieta_pieta * pow( ( is_abovecut ? -1. : 1. ) * aux, I * eta) * ( 1. / (1. + I*eta) + sum);
    }
  }
  return result;
}

complex<double> HypCalculator::Fplus(const double x) // -> Fplus ???
{
  complex<double> result(-9999., 0.);
  if(x >= 0. && is_eta_initialized)
  {
    if(x <= 0.6)
      result = Gauss_2F1_series0(x);
    else if(x <= 1.6)
      result = Gauss_2F1_1mZ_noint(x);
    else
      result = Gauss_2F1_1perz_spec_c1(x);
  }
  return result;

}

complex<double> HypCalculator::Fminus(const double x, const bool is_abovecut) // -> Fminus, 
{
  complex<double> result(-9999., 0.);
  if(x >= 0. && is_eta_initialized)
  {
    if(!is_minus_initialized) initialize_eta_minus();
    if(x <= 0.6)
      result = Gauss_2F1_series0_minus(x);
    else if(x <= 1.6)
      result = Gauss_2F1_1mZ_noint_minus(x, is_abovecut);
    else
      result = Gauss_2F1_1perz_spec_c2(x, is_abovecut);
  }
  complex<double> I(0.,1.);
  return (1. + I * eta) * result;

}
