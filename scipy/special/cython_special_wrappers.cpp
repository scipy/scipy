#include "mathieu.h"

#include <cmath>

#include "cython_special_wrappers.h"
#include <xsf/agm.h>
#include <xsf/cpu/airy.h>
#include <xsf/cpu/amos.h>
#include <xsf/cpu/bessel.h>
#include <xsf/beta.h>
#include <xsf/binom.h>
#include <xsf/boxcox.h>
#include <xsf/cdflib.h>
#include <xsf/convex_analysis.h>
#include <xsf/cpu/ellint_carlson.h>
#include <xsf/cpu/stats.h>
#include <xsf/digamma.h>
#include <xsf/digammainv.h>
#include <xsf/ellip.h>
#include <xsf/erf.h>
#include <xsf/cpu/exp.h>
#include <xsf/expint.h>
#include <xsf/cpu/fresnel.h>
#include <xsf/gamma.h>
#include <xsf/cpu/hyp0f1.h>
#include <xsf/hyp2f1.h>
#include <xsf/cpu/hyperu.h>
#include <xsf/cpu/kelvin.h>
#include <xsf/lambertw.h>
#include <xsf/log.h>
#include <xsf/log_exp.h>
#include <xsf/loggamma.h>
#include <xsf/cpu/mathieu_legacy.h>
#include <xsf/ndtri_exp.h>
#include <xsf/orthogonal_eval.h>
#include <xsf/cpu/orthogonal_eval.h>
#include <xsf/cpu/par_cyl.h>
#include <xsf/sici.h>
#include <xsf/cpu/specfun.h>
#include <xsf/spence.h>
#include <xsf/cpu/sph_bessel.h>
#include <xsf/cpu/sph_harm.h>
#include <xsf/cpu/sphd_wave.h>
#include <xsf/stats.h>
#include <xsf/cpu/struve.h>
#include <xsf/trig.h>
#include <xsf/wright_bessel.h>
#include <xsf/wright.h>
#include <xsf/zeta.h>

#include <xsf/cephes/cbrt.h>
#include <xsf/cephes/erfinv.h>
#include <xsf/cephes/expn.h>
#include <xsf/cephes/fresnl.h>
#include <xsf/cephes/hyperg.h>
#include <xsf/cephes/igam.h>
#include <xsf/cephes/igami.h>
#include <xsf/cephes/jv.h>
#include <xsf/cephes/lanczos.h>
#include <xsf/cephes/poch.h>
#include <xsf/cephes/rgamma.h>
#include <xsf/cephes/round.h>
#include <xsf/cephes/scipy_iv.h>
#include <xsf/cephes/trig.h>
#include <xsf/cephes/unity.h>
#include <xsf/cephes/yn.h>


#include "boost_special_functions.h"

using namespace std;

namespace {

complex<double> to_complex(npy_cdouble z) { return {npy_creal(z), npy_cimag(z)}; }

npy_cdouble to_ccomplex(complex<double> z) { return {z.real(), z.imag()}; }

} // namespace

/*
 * xsf functions
 */

npy_cdouble chyp1f1_wrap(double a, double b, npy_cdouble z) { return to_ccomplex(xsf::hyp1f1(a, b, to_complex(z))); }

npy_cdouble special_chyp0f1(double v, npy_cdouble z) { return to_ccomplex(xsf::hyp0f1(v, to_complex(z))); }

double special_hyp0f1(double v, double z) { return xsf::hyp0f1(v, z); }

double hyp1f1_wrap(double a, double b, double x) { return xsf::hyp1f1(a, b, x); }

double special_hyperu(double a, double b, double x) { return xsf::hyperu(a, b, x); }

void special_itairy(double x, double *apt, double *bpt, double *ant, double *bnt) {
    xsf::itairy(x, *apt, *bpt, *ant, *bnt);
}

double xsf_exp1(double x) { return xsf::exp1(x); }

npy_cdouble xsf_cexp1(npy_cdouble z) { return to_ccomplex(xsf::exp1(to_complex(z))); }

double xsf_expi(double x) { return xsf::expi(x); }

npy_cdouble xsf_cexpi(npy_cdouble z) { return to_ccomplex(xsf::expi(to_complex(z))); }

npy_double special_exprel(npy_double x) { return xsf::exprel(x); }

double special_entr(double x) { return xsf::entr(x); }

double special_kl_div(double x, double y) { return xsf::kl_div(x, y); }

double special_rel_entr(double x, double y) { return xsf::rel_entr(x, y); }

double special_huber(double delta, double r) { return xsf::huber(delta, r); }

double special_pseudo_huber(double delta, double r) { return xsf::pseudo_huber(delta, r); }

double special_boxcox(double x, double lmbda) { return xsf::boxcox(x, lmbda); }

double special_boxcox1p(double x, double lmbda) { return xsf::boxcox1p(x, lmbda); }

double special_inv_boxcox(double x, double lmbda) { return xsf::inv_boxcox(x, lmbda); }

double special_inv_boxcox1p(double x, double lmbda) { return xsf::inv_boxcox1p(x, lmbda); }

double special_ndtri_exp(double x) { return xsf::ndtri_exp(x); }

double special_itstruve0(double x) { return xsf::itstruve0(x); }

double special_it2struve0(double x) { return xsf::it2struve0(x); }

double special_itmodstruve0(double x) { return xsf::itmodstruve0(x); }

double special_ber(double x) { return xsf::ber(x); }

double special_bei(double x) { return xsf::bei(x); }

double special_ker(double x) { return xsf::ker(x); }

double special_kei(double x) { return xsf::kei(x); }

double special_berp(double x) { return xsf::berp(x); }

double special_beip(double x) { return xsf::beip(x); }

double special_kerp(double x) { return xsf::kerp(x); }

double special_keip(double x) { return xsf::keip(x); }

void special_ckelvin(double x, npy_cdouble *Be, npy_cdouble *Ke, npy_cdouble *Bep, npy_cdouble *Kep) {
    xsf::kelvin(x, *reinterpret_cast<complex<double> *>(Be), *reinterpret_cast<complex<double> *>(Ke),
                *reinterpret_cast<complex<double> *>(Bep), *reinterpret_cast<complex<double> *>(Kep));
}

void it1j0y0_wrap(double x, double *j0int, double *y0int) { xsf::it1j0y0(x, *j0int, *y0int); }

void it2j0y0_wrap(double x, double *j0int, double *y0int) { xsf::it2j0y0(x, *j0int, *y0int); }

void it1i0k0_wrap(double x, double *i0int, double *k0int) { xsf::it1i0k0(x, *i0int, *k0int); }

void it2i0k0_wrap(double x, double *i0int, double *k0int) { xsf::it2i0k0(x, *i0int, *k0int); }

void xsf_cfresnel(npy_cdouble z, npy_cdouble *zfs, npy_cdouble *zfc) {
    xsf::fresnel(to_complex(z), *reinterpret_cast<complex<double> *>(zfs), *reinterpret_cast<complex<double> *>(zfc));
}

double xsf_eval_chebyc(double n, double x) { return xsf::eval_chebyc(n, x); }

npy_cdouble xsf_ceval_chebyc(double n, npy_cdouble x) {
    return to_ccomplex(xsf::eval_chebyc(n, to_complex(x)));
}

double xsf_eval_chebyc_l(npy_intp n, double x) { return xsf::eval_chebyc(n, x); }

double xsf_eval_chebys(double n, double x) { return xsf::eval_chebys(n, x); }

npy_cdouble xsf_ceval_chebys(double n, npy_cdouble x) {
    return to_ccomplex(xsf::eval_chebys(n, to_complex(x)));
}

double xsf_eval_chebys_l(npy_intp n, double x) { return xsf::eval_chebys(n, x); }

double xsf_eval_chebyt(double n, double x) { return xsf::eval_chebyt(n, x); }

npy_cdouble xsf_ceval_chebyt(double n, npy_cdouble x) {
    return to_ccomplex(xsf::eval_chebyt(n, to_complex(x)));
}

double xsf_eval_chebyt_l(npy_intp n, double x) { return xsf::eval_chebyt(n, x); }

double xsf_eval_chebyu(double n, double x) { return xsf::eval_chebyu(n, x); }

npy_cdouble xsf_ceval_chebyu(double n, npy_cdouble x) {
    return to_ccomplex(xsf::eval_chebyu(n, to_complex(x)));
}

double xsf_eval_chebyu_l(npy_intp n, double x) { return xsf::eval_chebyu(n, x); }

double xsf_eval_gegenbauer(double n, double alpha, double x) { return xsf::eval_gegenbauer(n, alpha, x); }

npy_cdouble xsf_ceval_gegenbauer(double n, double alpha, npy_cdouble x) {
    return to_ccomplex(xsf::eval_gegenbauer(n, alpha, to_complex(x)));
}

double xsf_eval_gegenbauer_l(npy_intp n, double alpha, double x) { return xsf::eval_gegenbauer(n, alpha, x); }

double xsf_eval_genlaguerre(double n, double alpha, double x) { return xsf::eval_genlaguerre(n, alpha, x); }

npy_cdouble xsf_ceval_genlaguerre(double n, double alpha, npy_cdouble x) {
    return to_ccomplex(xsf::eval_genlaguerre(n, alpha, to_complex(x)));
}

double xsf_eval_genlaguerre_l(npy_intp n, double alpha, double x) { return xsf::eval_genlaguerre(n, alpha, x); }

double xsf_eval_hermite(npy_intp n, double x) { return xsf::eval_hermite(n, x); }

double xsf_eval_hermitenorm(npy_intp n, double x) { return xsf::eval_hermitenorm(n, x); }

double xsf_eval_jacobi(double n, double alpha, double beta, double x) { return xsf::eval_jacobi(n, alpha, beta, x); }

npy_cdouble xsf_ceval_jacobi(double n, double alpha, double beta, npy_cdouble x) {
    return to_ccomplex(xsf::eval_jacobi(n, alpha, beta, to_complex(x)));
}

double xsf_eval_jacobi_l(npy_intp n, double alpha, double beta, double x) {
    return xsf::eval_jacobi(n, alpha, beta, x);
}

double xsf_eval_laguerre(double n, double x) { return xsf::eval_laguerre(n, x); }

npy_cdouble xsf_ceval_laguerre(double n, npy_cdouble x) {
    return to_ccomplex(xsf::eval_laguerre(n, to_complex(x)));
}

double xsf_eval_laguerre_l(npy_intp n, double x) { return xsf::eval_laguerre(n, x); }

double xsf_eval_legendre(double n, double x) { return xsf::eval_legendre(n, x); }

npy_cdouble xsf_ceval_legendre(double n, npy_cdouble x) {
    return to_ccomplex(xsf::eval_legendre(n, to_complex(x)));
}

double xsf_eval_legendre_l(npy_intp n, double x) { return xsf::eval_legendre(n, x); }

double xsf_eval_sh_chebyt(double n, double x) { return xsf::eval_sh_chebyt(n, x); }

npy_cdouble xsf_ceval_sh_chebyt(double n, npy_cdouble x) {
    return to_ccomplex(xsf::eval_sh_chebyt(n, to_complex(x)));
}

double xsf_eval_sh_chebyt_l(npy_intp n, double x) { return xsf::eval_sh_chebyt(n, x); }

double xsf_eval_sh_chebyu(double n, double x) { return xsf::eval_sh_chebyu(n, x); }

npy_cdouble xsf_ceval_sh_chebyu(double n, npy_cdouble x) {
    return to_ccomplex(xsf::eval_sh_chebyu(n, to_complex(x)));
}

double xsf_eval_sh_chebyu_l(npy_intp n, double x) { return xsf::eval_sh_chebyu(n, x); }

double xsf_eval_sh_jacobi(double n, double p, double q, double x) { return xsf::eval_sh_jacobi(n, p, q, x); }

npy_cdouble xsf_ceval_sh_jacobi(double n, double p, double q, npy_cdouble x) {
    return to_ccomplex(xsf::eval_sh_jacobi(n, p, q, to_complex(x)));
}

double xsf_eval_sh_jacobi_l(npy_intp n, double p, double q, double x) {
    return xsf::eval_sh_jacobi(n, p, q, x);
}

double xsf_eval_sh_legendre(double n, double x) { return xsf::eval_sh_legendre(n, x); }

npy_cdouble xsf_ceval_sh_legendre(double n, npy_cdouble x) {
    return to_ccomplex(xsf::eval_sh_legendre(n, to_complex(x)));
}

double xsf_eval_sh_legendre_l(npy_intp n, double x) { return xsf::eval_sh_legendre(n, x); }

double cem_cva_wrap(double m, double q) { return xsf::cem_cva(m, q); }

double sem_cva_wrap(double m, double q) { return xsf::sem_cva(m, q); }

void cem_wrap(double m, double q, double x, double *csf, double *csd) { xsf::cem(m, q, x, *csf, *csd); }

void sem_wrap(double m, double q, double x, double *csf, double *csd) { xsf::sem(m, q, x, *csf, *csd); }

void mcm1_wrap(double m, double q, double x, double *f1r, double *d1r) { xsf::mcm1(m, q, x, *f1r, *d1r); }

void msm1_wrap(double m, double q, double x, double *f1r, double *d1r) { xsf::msm1(m, q, x, *f1r, *d1r); }

void mcm2_wrap(double m, double q, double x, double *f2r, double *d2r) { xsf::mcm2(m, q, x, *f2r, *d2r); }

void msm2_wrap(double m, double q, double x, double *f2r, double *d2r) { xsf::msm2(m, q, x, *f2r, *d2r); }

double pmv_wrap(double m, double v, double x) { return xsf::pmv(m, v, x); }

void pbwa_wrap(double a, double x, double *wf, double *wd) { xsf::pbwa(a, x, *wf, *wd); }

void pbdv_wrap(double v, double x, double *pdf, double *pdd) { xsf::pbdv(v, x, *pdf, *pdd); }

void pbvv_wrap(double v, double x, double *pvf, double *pvd) { xsf::pbvv(v, x, *pvf, *pvd); }

double prolate_segv_wrap(double m, double n, double c) { return xsf::prolate_segv(m, n, c); }

double oblate_segv_wrap(double m, double n, double c) { return xsf::oblate_segv(m, n, c); }

double prolate_aswfa_nocv_wrap(double m, double n, double c, double x, double *s1d) {
    double s1f;
    xsf::prolate_aswfa_nocv(m, n, c, x, s1f, *s1d);

    return s1f;
}

double oblate_aswfa_nocv_wrap(double m, double n, double c, double x, double *s1d) {
    double s1f;
    xsf::oblate_aswfa_nocv(m, n, c, x, s1f, *s1d);

    return s1f;
}

void prolate_aswfa_wrap(double m, double n, double c, double cv, double x, double *s1f, double *s1d) {
    xsf::prolate_aswfa(m, n, c, cv, x, *s1f, *s1d);
}

void oblate_aswfa_wrap(double m, double n, double c, double cv, double x, double *s1f, double *s1d) {
    xsf::oblate_aswfa(m, n, c, cv, x, *s1f, *s1d);
}

double prolate_radial1_nocv_wrap(double m, double n, double c, double x, double *r1d) {
    double r1f;
    xsf::prolate_radial1_nocv(m, n, c, x, r1f, *r1d);

    return r1f;
}

double prolate_radial2_nocv_wrap(double m, double n, double c, double x, double *r2d) {
    double r2f;
    xsf::prolate_radial2_nocv(m, n, c, x, r2f, *r2d);

    return r2f;
}

void prolate_radial1_wrap(double m, double n, double c, double cv, double x, double *r1f, double *r1d) {
    xsf::prolate_radial1(m, n, c, cv, x, *r1f, *r1d);
}

void prolate_radial2_wrap(double m, double n, double c, double cv, double x, double *r2f, double *r2d) {
    xsf::prolate_radial2(m, n, c, cv, x, *r2f, *r2d);
}

double oblate_radial1_nocv_wrap(double m, double n, double c, double x, double *r1d) {
    double r1f;
    xsf::oblate_radial1_nocv(m, n, c, x, r1f, *r1d);

    return r1f;
}

double oblate_radial2_nocv_wrap(double m, double n, double c, double x, double *r2d) {
    double r2f;
    xsf::oblate_radial2_nocv(m, n, c, x, r2f, *r2d);

    return r2f;
}

void oblate_radial1_wrap(double m, double n, double c, double cv, double x, double *r1f, double *r1d) {
    xsf::oblate_radial1(m, n, c, cv, x, *r1f, *r1d);
}

void oblate_radial2_wrap(double m, double n, double c, double cv, double x, double *r2f, double *r2d) {
    xsf::oblate_radial2(m, n, c, cv, x, *r2f, *r2d);
}

void modified_fresnel_plus_wrap(double x, npy_cdouble *Fplus, npy_cdouble *Kplus) {
    xsf::modified_fresnel_plus(x, *reinterpret_cast<complex<double> *>(Fplus),
                               *reinterpret_cast<complex<double> *>(Kplus));
}

void modified_fresnel_minus_wrap(double x, npy_cdouble *Fminus, npy_cdouble *Kminus) {
    xsf::modified_fresnel_minus(x, *reinterpret_cast<complex<double> *>(Fminus),
                                *reinterpret_cast<complex<double> *>(Kminus));
}

void special_airy(double x, double *ai, double *aip, double *bi, double *bip) { xsf::airy(x, *ai, *aip, *bi, *bip); }

void special_cairy(npy_cdouble z, npy_cdouble *ai, npy_cdouble *aip, npy_cdouble *bi, npy_cdouble *bip) {
    xsf::airy(to_complex(z), *reinterpret_cast<complex<double> *>(ai), *reinterpret_cast<complex<double> *>(aip),
              *reinterpret_cast<complex<double> *>(bi), *reinterpret_cast<complex<double> *>(bip));
}

void special_airye(double z, double *ai, double *aip, double *bi, double *bip) { xsf::airye(z, *ai, *aip, *bi, *bip); }

void special_cairye(npy_cdouble z, npy_cdouble *ai, npy_cdouble *aip, npy_cdouble *bi, npy_cdouble *bip) {
    xsf::airye(to_complex(z), *reinterpret_cast<complex<double> *>(ai), *reinterpret_cast<complex<double> *>(aip),
               *reinterpret_cast<complex<double> *>(bi), *reinterpret_cast<complex<double> *>(bip));
}

int cephes_fresnl_wrap(double xxa, double *ssa, double *cca) { return xsf::cephes::fresnl(xxa, ssa, cca); }

npy_cdouble special_ccyl_hankel_2(double v, npy_cdouble z) { return to_ccomplex(xsf::cyl_hankel_2(v, to_complex(z))); }

npy_cdouble special_ccyl_hankel_2e(double v, npy_cdouble z) {
    return to_ccomplex(xsf::cyl_hankel_2e(v, to_complex(z)));
}

double special_agm(double a, double b) { return xsf::agm(a, b); }

double xsf_binom(double n, double k) { return xsf::binom(n, k); }

double special_digamma(double z) { return xsf::digamma(z); }

npy_cdouble special_cdigamma(npy_cdouble z) { return to_ccomplex(xsf::digamma(to_complex(z))); }

float special_digammainvf(float y) { return xsf::digammainv(y); }

double special_digammainv(double y) { return xsf::digammainv(y); }

double special_rgamma(double x) { return xsf::rgamma(x); }

npy_cdouble special_crgamma(npy_cdouble z) { return to_ccomplex(xsf::rgamma(to_complex(z))); }

float special_expitf(float x) { return xsf::expit(x); };

double special_expit(double x) { return xsf::expit(x); };

npy_longdouble special_expitl(npy_longdouble x) { return xsf::expit(x); };

float special_log_expitf(float x) { return xsf::log_expit(x); };

double special_log_expit(double x) { return xsf::log_expit(x); };

npy_longdouble special_log_expitl(npy_longdouble x) { return xsf::log_expit(x); };

float special_logitf(float x) { return xsf::logit(x); };

double special_logit(double x) { return xsf::logit(x); };

npy_longdouble special_logitl(npy_longdouble x) { return xsf::logit(x); };

double special_loggamma(double x) { return xsf::loggamma(x); }

npy_cdouble special_cloggamma(npy_cdouble z) { return to_ccomplex(xsf::loggamma(to_complex(z))); }

npy_cdouble special_lambertw(npy_cdouble z, long k, double tol) {
    return to_ccomplex(xsf::lambertw(to_complex(z), k, tol));
}

double cephes_expn_wrap(Py_ssize_t n, double x) { return xsf::cephes::expn(static_cast<int>(n), x); }

double cephes_jv_wrap(double v, double x) { return xsf::cephes::jv(v, x); }

int cephes_ellpj_wrap(double u, double m, double *sn, double *cn, double *dn, double *ph) {
    return xsf::cephes::ellpj(u, m, sn, cn, dn, ph);
}

void xsf_sici(double x, double *si, double *ci) { xsf::sici(x, *si, *ci); }

void xsf_shichi(double x, double *si, double *ci) { xsf::shichi(x, *si, *ci); }

void xsf_csici(npy_cdouble x, npy_cdouble *si, npy_cdouble *ci) {
    xsf::sici(to_complex(x), *reinterpret_cast<complex<double> *>(si),
              *reinterpret_cast<complex<double> *>(ci));
}

void xsf_cshichi(npy_cdouble x, npy_cdouble *shi, npy_cdouble *chi) {
    xsf::shichi(to_complex(x), *reinterpret_cast<complex<double> *>(shi),
                *reinterpret_cast<complex<double> *>(chi));
}

double cephes_yn_wrap(Py_ssize_t n, double x) { return xsf::cephes::yn(static_cast<int>(n), x); }

double special_wright_bessel(double a, double b, double x) { return xsf::wright_bessel(a, b, x); }
double special_log_wright_bessel(double a, double b, double x) { return xsf::log_wright_bessel(a, b, x); }

double xsf_wrightomega(double z) { return xsf::wrightomega(z); }

npy_cdouble xsf_cwrightomega(npy_cdouble z) { return to_ccomplex(xsf::wrightomega(to_complex(z))); }

double special_ellipk(double m) { return xsf::ellipk(m); }

double xsf_elliprc(double x, double y) { return xsf::cpu::elliprc(x, y); }

npy_cdouble xsf_celliprc(npy_cdouble x, npy_cdouble y) {
    return to_ccomplex(xsf::cpu::elliprc(to_complex(x), to_complex(y)));
}

double xsf_elliprd(double x, double y, double z) { return xsf::cpu::elliprd(x, y, z); }

npy_cdouble xsf_celliprd(npy_cdouble x, npy_cdouble y, npy_cdouble z) {
    return to_ccomplex(xsf::cpu::elliprd(to_complex(x), to_complex(y), to_complex(z)));
}

double xsf_elliprf(double x, double y, double z) { return xsf::cpu::elliprf(x, y, z); }

npy_cdouble xsf_celliprf(npy_cdouble x, npy_cdouble y, npy_cdouble z) {
    return to_ccomplex(xsf::cpu::elliprf(to_complex(x), to_complex(y), to_complex(z)));
}

double xsf_elliprg(double x, double y, double z) { return xsf::cpu::elliprg(x, y, z); }

npy_cdouble xsf_celliprg(npy_cdouble x, npy_cdouble y, npy_cdouble z) {
    return to_ccomplex(xsf::cpu::elliprg(to_complex(x), to_complex(y), to_complex(z)));
}

double xsf_elliprj(double x, double y, double z, double p) { return xsf::cpu::elliprj(x, y, z, p); }

npy_cdouble xsf_celliprj(npy_cdouble x, npy_cdouble y, npy_cdouble z, npy_cdouble p) {
    return to_ccomplex(xsf::cpu::elliprj(to_complex(x), to_complex(y), to_complex(z), to_complex(p)));
}

double xsf_beta(double a, double b) { return xsf::beta(a, b); }

double xsf_betaln(double a, double b) { return xsf::betaln(a, b); }

double xsf_cbrt(double x) { return xsf::cephes::cbrt(x); }

double xsf_gamma(double x) { return xsf::gamma(x); }

npy_cdouble xsf_cgamma(npy_cdouble z) { return to_ccomplex(xsf::gamma(to_complex(z))); }

double xsf_gammaln(double x) { return xsf::gammaln(x); }

double xsf_gammasgn(double x) { return xsf::gammasgn(x); }

double xsf_hyp2f1(double a, double b, double c, double x) { return xsf::hyp2f1(a, b, c, x); }

npy_cdouble xsf_chyp2f1(double a, double b, double c, npy_cdouble z) {
    return to_ccomplex(xsf::hyp2f1(a, b, c, to_complex(z)));
}

double cephes_igam(double a, double x) { return xsf::cephes::igam(a, x); }

double cephes_igamc(double a, double x) { return xsf::cephes::igamc(a, x); }

double cephes_igami(double a, double p) { return xsf::cephes::igami(a, p); }

double cephes_igamci(double a, double p) { return xsf::cephes::igamci(a, p); }

double cephes_poch(double x, double m) { return xsf::cephes::poch(x, m); }

double cephes_rgamma(double x) { return xsf::cephes::rgamma(x); }

double xsf_zetac(double x) { return xsf::zetac(x); }

double cephes_expn(int n, double x) { return xsf::cephes::expn(n, x); }

double xsf_ellipe(double x) { return xsf::ellipe(x); }

double xsf_erf(double x) { return xsf::erf(x); }

npy_cdouble xsf_cerf(npy_cdouble z) { return to_ccomplex(xsf::erf(to_complex(z))); }

double xsf_erfc(double x) { return xsf::erfc(x); }

npy_cdouble xsf_cerfc(npy_cdouble z) { return to_ccomplex(xsf::erfc(to_complex(z))); }

double xsf_erfcx(double x) { return xsf::erfcx(x); }

npy_cdouble xsf_cerfcx(npy_cdouble z) { return to_ccomplex(xsf::erfcx(to_complex(z))); }

double xsf_dawsn(double x) { return xsf::dawsn(x); }

npy_cdouble xsf_cdawsn(npy_cdouble z) { return to_ccomplex(xsf::dawsn(to_complex(z))); }

double xsf_erfi(double x) { return xsf::erfi(x); }

npy_cdouble xsf_cerfi(npy_cdouble z) { return to_ccomplex(xsf::erfi(to_complex(z))); }

npy_cdouble xsf_cwofz(npy_cdouble z) { return to_ccomplex(xsf::wofz(to_complex(z))); }

double xsf_voigt_profile(double x, double sigma, double gamma) { return xsf::voigt_profile(x, sigma, gamma); }

double cephes_ellpk(double x) { return xsf::ellipkm1(x); }

double cephes_ellie(double phi, double m) { return xsf::ellipeinc(phi, m); }

double xsf_ellipkinc(double phi, double m) { return xsf::ellipkinc(phi, m); }

double cephes_erfcinv(double y) { return xsf::cephes::erfcinv(y); }

double cephes_round(double x) { return xsf::cephes::round(x); }

double xsf_spence(double x) { return xsf::spence(x); }

npy_cdouble xsf_cspence(npy_cdouble z) { return to_ccomplex(xsf::spence(to_complex(z))); }

double xsf_struve_h(double v, double z) { return xsf::struve_h(v, z); }

double xsf_struve_l(double v, double z) { return xsf::struve_l(v, z); }

double special_mathieu_a(double m, double q) { return special::mathieu_a(m, q); }

double special_mathieu_b(double m, double q) { return special::mathieu_b(m, q); }

void special_mathieu_cem(double m, double q, double x, double *out, double *out_diff) {
   return special::mathieu_cem(m, q, x, *out, *out_diff);
}

void special_mathieu_sem(double m, double q, double x, double *out, double *out_diff) {
   return special::mathieu_sem(m, q, x, *out, *out_diff);
}

void special_mathieu_ce(double m, double q, double x, double *out, double *out_diff) {
   return special::mathieu_ce(m, q, x, *out, *out_diff);
}

void special_mathieu_se(double m, double q, double x, double *out, double *out_diff) {
   return special::mathieu_se(m, q, x, *out, *out_diff);
}

// Exp

double xsf_expm1(double x) { return xsf::expm1(x); }

npy_cdouble xsf_cexpm1(npy_cdouble z) { return to_ccomplex(xsf::expm1(to_complex(z))); }

double xsf_exp2(double x) { return xsf::exp2(x); }

double xsf_exp10(double x) { return xsf::exp10(x); }

// Log

double xsf_log1p(double x) { return xsf::log1p(x); }

npy_cdouble xsf_clog1p(npy_cdouble z) { return to_ccomplex(xsf::log1p(to_complex(z))); }

double xsf_xlogy(double x, double y) { return xsf::xlogy(x, y); }

npy_cdouble xsf_cxlogy(npy_cdouble x, npy_cdouble y) { return to_ccomplex(xsf::xlogy(to_complex(x), to_complex(y))); }

double xsf_xlog1py(double x, double y) { return xsf::xlog1py(x, y); }

npy_cdouble xsf_cxlog1py(npy_cdouble x, npy_cdouble y) {
    return to_ccomplex(xsf::xlog1py(to_complex(x), to_complex(y)));
}

// Cylindrical Bessel

double xsf_i0(double x) { return xsf::cyl_bessel_i0(x); }

double xsf_i0e(double x) { return xsf::cyl_bessel_i0e(x); }

double xsf_i1(double x) { return xsf::cyl_bessel_i1(x); }

double xsf_i1e(double x) { return xsf::cyl_bessel_i1e(x); }

double xsf_iv(double v, double x) { return xsf::cyl_bessel_i(v, x); }

double xsf_j0(double x) { return xsf::cyl_bessel_j0(x); }

double xsf_j1(double x) { return xsf::cyl_bessel_j1(x); }

double xsf_k0(double x) { return xsf::cyl_bessel_k0(x); }

double xsf_k0e(double x) { return xsf::cyl_bessel_k0e(x); }

double xsf_k1(double x) { return xsf::cyl_bessel_k1(x); }

double xsf_k1e(double x) { return xsf::cyl_bessel_k1e(x); }

double xsf_y0(double x) { return xsf::cyl_bessel_y0(x); }

double xsf_y1(double x) { return xsf::cyl_bessel_y1(x); }

double cephes_yn(int n, double x) { return xsf::cephes::yn(n, x); }

double special_cyl_bessel_j(double v, double x) { return xsf::cyl_bessel_j(v, x); }

npy_cdouble special_ccyl_bessel_j(double v, npy_cdouble z) { return to_ccomplex(xsf::cyl_bessel_j(v, to_complex(z))); }

double special_cyl_bessel_je(double v, double z) { return xsf::cyl_bessel_je(v, z); }

npy_cdouble special_ccyl_bessel_je(double v, npy_cdouble z) {
    return to_ccomplex(xsf::cyl_bessel_je(v, to_complex(z)));
}

double special_cyl_bessel_y(double v, double x) { return xsf::cyl_bessel_y(v, x); }

npy_cdouble special_ccyl_bessel_y(double v, npy_cdouble z) { return to_ccomplex(xsf::cyl_bessel_y(v, to_complex(z))); }

double special_cyl_bessel_ye(double v, double z) { return xsf::cyl_bessel_ye(v, z); }

npy_cdouble special_ccyl_bessel_ye(double v, npy_cdouble z) {
    return to_ccomplex(xsf::cyl_bessel_ye(v, to_complex(z)));
}

double special_cyl_bessel_i(double v, double z) { return xsf::cyl_bessel_i(v, z); }

npy_cdouble special_ccyl_bessel_i(double v, npy_cdouble z) { return to_ccomplex(xsf::cyl_bessel_i(v, to_complex(z))); }

double special_cyl_bessel_ie(double v, double z) { return xsf::cyl_bessel_ie(v, z); }

npy_cdouble special_ccyl_bessel_ie(double v, npy_cdouble z) {
    return to_ccomplex(xsf::cyl_bessel_ie(v, to_complex(z)));
}

double special_cyl_bessel_k_int(Py_ssize_t n, double z) { return xsf::cyl_bessel_k(static_cast<double>(n), z); }

double special_cyl_bessel_k(double v, double z) { return xsf::cyl_bessel_k(v, z); }

npy_cdouble special_ccyl_bessel_k(double v, npy_cdouble z) { return to_ccomplex(xsf::cyl_bessel_k(v, to_complex(z))); }

double special_cyl_bessel_ke(double v, double z) { return xsf::cyl_bessel_ke(v, z); }

npy_cdouble special_ccyl_bessel_ke(double v, npy_cdouble z) {
    return to_ccomplex(xsf::cyl_bessel_ke(v, to_complex(z)));
}

npy_cdouble special_ccyl_hankel_1(double v, npy_cdouble z) { return to_ccomplex(xsf::cyl_hankel_1(v, to_complex(z))); }

npy_cdouble special_ccyl_hankel_1e(double v, npy_cdouble z) {
    return to_ccomplex(xsf::cyl_hankel_1e(v, to_complex(z)));
}

double xsf_besselpoly(double a, double lambda, double nu) { return xsf::besselpoly(a, lambda, nu); }

// Spherical Bessel

double special_sph_bessel_j(long n, double x) { return xsf::sph_bessel_j(n, x); }

npy_cdouble special_csph_bessel_j(long n, npy_cdouble z) { return to_ccomplex(xsf::sph_bessel_j(n, to_complex(z))); }

double special_sph_bessel_j_jac(long n, double x) { return xsf::sph_bessel_j_jac(n, x); }

npy_cdouble special_csph_bessel_j_jac(long n, npy_cdouble z) {
    return to_ccomplex(xsf::sph_bessel_j_jac(n, to_complex(z)));
}

double special_sph_bessel_y(long n, double x) { return xsf::sph_bessel_y(n, x); }

npy_cdouble special_csph_bessel_y(long n, npy_cdouble z) { return to_ccomplex(xsf::sph_bessel_y(n, to_complex(z))); }

double special_sph_bessel_y_jac(long n, double x) { return xsf::sph_bessel_y_jac(n, x); }

npy_cdouble special_csph_bessel_y_jac(long n, npy_cdouble z) {
    return to_ccomplex(xsf::sph_bessel_y_jac(n, to_complex(z)));
}

double special_sph_bessel_i(long n, double x) { return xsf::sph_bessel_i(n, x); }

npy_cdouble special_csph_bessel_i(long n, npy_cdouble z) { return to_ccomplex(xsf::sph_bessel_i(n, to_complex(z))); }

double special_sph_bessel_i_jac(long n, double x) { return xsf::sph_bessel_i_jac(n, x); }

npy_cdouble special_csph_bessel_i_jac(long n, npy_cdouble z) {
    return to_ccomplex(xsf::sph_bessel_i_jac(n, to_complex(z)));
}

double special_sph_bessel_k(long n, double x) { return xsf::sph_bessel_k(n, x); }

npy_cdouble special_csph_bessel_k(long n, npy_cdouble z) { return to_ccomplex(xsf::sph_bessel_k(n, to_complex(z))); }

double special_sph_bessel_k_jac(long n, double x) { return xsf::sph_bessel_k_jac(n, x); }

npy_cdouble special_csph_bessel_k_jac(long n, npy_cdouble z) {
    return to_ccomplex(xsf::sph_bessel_k_jac(n, to_complex(z)));
}

// Stats

double xsf_bdtr(double k, int n, double p) { return xsf::bdtr(k, n, p); }

double xsf_bdtri(double k, int n, double y) { return xsf::bdtri(k, n, y); }

double xsf_bdtrc(double k, int n, double p) { return xsf::bdtrc(k, n, p); }

double xsf_chdtr(double df, double x) { return xsf::chdtr(df, x); }

double xsf_chdtrc(double df, double x) { return xsf::chdtrc(df, x); }

double xsf_chdtri(double df, double y) { return xsf::chdtri(df, y); }

double xsf_gdtr(double a, double b, double x) { return xsf::gdtr(a, b, x); }

double xsf_gdtrc(double a, double b, double x) { return xsf::gdtrc(a, b, x); }

double xsf_gdtria(double p, double b, double x) { return xsf::gdtria(p, b, x); }

double xsf_gdtrib(double a, double p, double x) { return xsf::gdtrib(a, p, x); }

double xsf_gdtrix(double a, double b, double p) { return xsf::gdtrix(a, b, p); }

double xsf_kolmogorov(double x) { return xsf::cpu::kolmogorov(x); }

double xsf_kolmogi(double x) { return xsf::cpu::kolmogi(x); }

double xsf_nbdtr(int k, int n, double p) { return xsf::nbdtr(k, n, p); }

double xsf_nbdtrc(int k, int n, double p) { return xsf::nbdtrc(k, n, p); }

double xsf_nbdtri(int k, int n, double p) { return xsf::nbdtri(k, n, p); }

double xsf_ndtr(double x) { return xsf::ndtr(x); }

npy_cdouble xsf_cndtr(npy_cdouble x) { return to_ccomplex(xsf::ndtr(to_complex(x))); }

double xsf_log_ndtr(double x) { return xsf::log_ndtr(x); }

npy_cdouble xsf_clog_ndtr(npy_cdouble x) { return to_ccomplex(xsf::log_ndtr(to_complex(x))); }

double xsf_ndtri(double x) { return xsf::ndtri(x); }

double xsf_nrdtrimn(double p, double std, double x) { return xsf::nrdtrimn(p, std, x); }

double xsf_nrdtrisd(double mean, double p, double x) { return xsf::nrdtrisd(mean, p, x); }

double xsf_owens_t(double h, double a) { return xsf::owens_t(h, a); }

double xsf_pdtr(double k, double m) { return xsf::pdtr(k, m); }

double xsf_pdtrc(double k, double m) { return xsf::pdtrc(k, m); }

double xsf_pdtri(int k, double y) { return xsf::pdtri(k, y); }

double xsf_smirnov(int n, double x) { return xsf::cpu::smirnov(n, x); }

double xsf_smirnovc(int n, double x) { return xsf::cpu::smirnovc(n, x); }

double xsf_smirnovi(int n, double x) { return xsf::cpu::smirnovi(n, x); }

double xsf_smirnovci(int n, double x) { return xsf::cpu::smirnovci(n, x); }

double xsf_smirnovp(int n, double x) { return xsf::cpu::smirnovp(n, x); }

double xsf_tukeylambdacdf(double x, double lmbda) { return xsf::tukeylambdacdf(x, lmbda); }

double cephes_bdtr_wrap(double k, Py_ssize_t n, double p) { return xsf::bdtr(k, static_cast<int>(n), p); }

double cephes_bdtri_wrap(double k, Py_ssize_t n, double y) { return xsf::bdtri(k, static_cast<int>(n), y); }

double cephes_bdtrc_wrap(double k, Py_ssize_t n, double p) { return xsf::bdtrc(k, static_cast<int>(n), p); }

double cephes_nbdtr_wrap(Py_ssize_t k, Py_ssize_t n, double p) {
    return xsf::cephes::nbdtr(static_cast<int>(k), static_cast<int>(n), p);
}

double cephes_nbdtrc_wrap(Py_ssize_t k, Py_ssize_t n, double p) {
    return xsf::cephes::nbdtrc(static_cast<int>(k), static_cast<int>(n), p);
}

double cephes_nbdtri_wrap(Py_ssize_t k, Py_ssize_t n, double p) {
    return xsf::cephes::nbdtri(static_cast<int>(k), static_cast<int>(n), p);
}

double cephes_ndtr_wrap(double x) { return xsf::cephes::ndtr(x); }

double cephes_ndtri_wrap(double x) { return xsf::cephes::ndtri(x); }

double cephes_pdtri_wrap(Py_ssize_t k, double y) { return xsf::cephes::pdtri(static_cast<int>(k), y); }

double cephes_smirnov_wrap(Py_ssize_t n, double x) { return xsf::cephes::smirnov(static_cast<int>(n), x); }

double cephes_smirnovc_wrap(Py_ssize_t n, double x) { return xsf::cephes::smirnovc(static_cast<int>(n), x); }

double cephes_smirnovi_wrap(Py_ssize_t n, double x) { return xsf::cephes::smirnovi(static_cast<int>(n), x); }

double cephes_smirnovci_wrap(Py_ssize_t n, double x) { return xsf::cephes::smirnovci(static_cast<int>(n), x); }

double cephes_smirnovp_wrap(Py_ssize_t n, double x) { return xsf::cephes::smirnovp(static_cast<int>(n), x); }

// Trig

double xsf_sinpi(double x) { return xsf::sinpi(x); }

npy_cdouble xsf_csinpi(npy_cdouble z) { return to_ccomplex(xsf::sinpi(to_complex(z))); }

double xsf_cospi(double x) { return xsf::cospi(x); }

double xsf_cosm1(double x) { return xsf::cosm1(x); }

double xsf_sindg(double x) { return xsf::sindg(x); }

double xsf_cosdg(double x) { return xsf::cosdg(x); }

double xsf_tandg(double x) { return xsf::tandg(x); }

double xsf_cotdg(double x) { return xsf::cotdg(x); }

double xsf_radian(double d, double m, double s) { return xsf::radian(d, m, s); }

/*
 * Boost functions
 */

double boost_bdtrik(double y, double n, double p) { return sf_result_value("bdtrik", boost_call<bdtrik_double>(y, n, p)); }

double boost_bdtrin(double k, double y, double p) { return sf_result_value("bdtrin", boost_call<bdtrin_double>(k, y, p)); }

float boost_betainc_float(float a, float b, float x) { return sf_result_value("betainc", boost_call<ibeta_float>(a, b, x)); }

double boost_betainc_double(double a, double b, double x) { return sf_result_value("betainc", boost_call<ibeta_double>(a, b, x)); }

float boost_betaincc_float(float a, float b, float x) { return sf_result_value("betaincc", boost_call<ibetac_float>(a, b, x)); }

double boost_betaincc_double(double a, double b, double x) { return sf_result_value("betaincc", boost_call<ibetac_double>(a, b, x)); }

float boost_betainccinv_float(float a, float b, float y) { return sf_result_value("betainccinv", boost_call<ibetac_inv_float>(a, b, y)); }

double boost_betainccinv_double(double a, double b, double y) { return sf_result_value("betainccinv", boost_call<ibetac_inv_double>(a, b, y)); }

float boost_betaincinv_float(float a, float b, float y) { return sf_result_value("betaincinv", boost_call<ibeta_inv_float>(a, b, y)); }

double boost_betaincinv_double(double a, double b, double y) { return sf_result_value("betaincinv", boost_call<ibeta_inv_double>(a, b, y)); }

float boost_btdtria_float(float p, float b, float x) { return sf_result_value("btdtria", boost_call<ibeta_inva_float>(p, b, x)); }

double boost_btdtria_double(double p, double b, double x) { return sf_result_value("btdtria", boost_call<ibeta_inva_double>(p, b, x)); }

float boost_btdtrib_float(float a, float p, float x) { return sf_result_value("btdtrib", boost_call<ibeta_invb_float>(a, p, x)); }

double boost_btdtrib_double(double a, double p, double x) { return sf_result_value("btdtrib", boost_call<ibeta_invb_double>(a, p, x)); }

float boost_chdtriv_float(float p, float x) { return sf_result_value("chdtriv", boost_call<chdtriv_float>(p, x)); }

double boost_chdtriv_double(double p, double x) { return sf_result_value("chdtriv", boost_call<chdtriv_double>(p, x)); }

float boost_chndtr_float(float x, float df, float nc) { return sf_result_value("chndtr", boost_call<ncx2_cdf_float>(x, df, nc)); }

double boost_chndtr_double(double x, double df, double nc) { return sf_result_value("chndtr", boost_call<ncx2_cdf_double>(x, df, nc)); }

float boost_chndtridf_float(float x, float p, float nc)
{
    return sf_result_value("chndtridf", boost_call<ncx2_find_degrees_of_freedom_float>(x, p, nc));
}

double boost_chndtridf_double(double x, double p, double nc)
{
    return sf_result_value("chndtridf", boost_call<ncx2_find_degrees_of_freedom_double>(x, p, nc));
}

float boost_chndtrinc_float(float x, float df, float p) { return sf_result_value("chndtrinc", boost_call<ncx2_find_noncentrality_float>(x, df, p)); }

double boost_chndtrinc_double(double x, double df, double p)
{
    return sf_result_value("chndtrinc", boost_call<ncx2_find_noncentrality_double>(x, df, p));
}

float boost_chndtrix_float(float p, float df, float nc) { return sf_result_value("chndtrix", boost_call<ncx2_ppf_float>(p, df, nc)); }

double boost_chndtrix_double(double p, double df, double nc) { return sf_result_value("chndtrix", boost_call<ncx2_ppf_double>(p, df, nc)); }

float boost_erfinv_float(float x) { return sf_result_value("erfinv", boost_call<erfinv_float>(x)); }

double boost_erfinv_double(double x) { return sf_result_value("erfinv", boost_call<erfinv_double>(x)); }

float boost_fdtr_float(float dfn, float dfd, float x) { return sf_result_value("fdtr", boost_call<f_cdf_float>(dfn, dfd, x)); }

double boost_fdtr_double(double dfn, double dfd, double x) { return sf_result_value("fdtr", boost_call<f_cdf_double>(dfn, dfd, x)); }

float boost_fdtrc_float(float dfn, float dfd, float x) { return sf_result_value("fdtrc", boost_call<f_sf_float>(dfn, dfd, x)); }

double boost_fdtrc_double(double dfn, double dfd, double x) { return sf_result_value("fdtrc", boost_call<f_sf_double>(dfn, dfd, x)); }

float boost_fdtri_float(float dfn, float dfd, float p) { return sf_result_value("fdtri", boost_call<f_ppf_float>(dfn, dfd, p)); }

double boost_fdtri_double(double dfn, double dfd, double p) { return sf_result_value("fdtri", boost_call<f_ppf_double>(dfn, dfd, p)); }

double boost_hyp1f1_double(double a, double b, double x) { return sf_result_value("hyp1f1", boost_call<hyp1f1_double>(a, b, x)); }

float boost_log_gammainc_float(float a, float x) { return sf_result_value("log_gammainc", boost_call<lgamma_p_float>(a, x)); }

double boost_log_gammainc_double(double a, double x) { return sf_result_value("log_gammainc", boost_call<lgamma_p_double>(a, x)); }

float boost_log_gammaincc_float(float a, float x) { return sf_result_value("log_gammaincc", boost_call<lgamma_q_float>(a, x)); }

double boost_log_gammaincc_double(double a, double x) { return sf_result_value("log_gammaincc", boost_call<lgamma_q_double>(a, x)); }

double boost_nbdtrik(double y, double n, double p) { return sf_result_value("nbdtrik", boost_call<nbdtrik_double>(y, n, p)); }

double boost_nbdtrin(double k, double y, double p) { return sf_result_value("nbdtrin", boost_call<nbinom_invn_double>(k, y, p)); }

float boost_ncfdtr_float(float dfn, float dfd, float nc, float f) { return sf_result_value("ncfdtr", boost_call<ncf_cdf_float>(dfn, dfd, nc, f)); }

double boost_ncfdtr_double(double dfn, double dfd, double nc, double f)
{
    return sf_result_value("ncfdtr", boost_call<ncf_cdf_double>(dfn, dfd, nc, f));
}

float boost_ncfdtri_float(float dfn, float dfd, float nc, float p) { return sf_result_value("ncfdtri", boost_call<ncf_ppf_float>(dfn, dfd, nc, p)); }

double boost_ncfdtri_double(double dfn, double dfd, double nc, double p)
{
    return sf_result_value("ncfdtri", boost_call<ncf_ppf_double>(dfn, dfd, nc, p));
}

double boost_ncfdtrinc(double dfn, double dfd, double p, double f)
{
    return sf_result_value("ncfdtrinc", boost_call<ncf_find_non_centrality_double>(dfn, dfd, p, f));
}

float boost_nctdtr_float(float df, float nc, float t) { return sf_result_value("nctdtr", boost_call<nct_cdf_float>(df, nc, t)); }

double boost_nctdtr_double(double df, double nc, double t) { return sf_result_value("nctdtr", boost_call<nct_cdf_double>(df, nc, t)); }

double boost_nctdtridf(double p, double nc, double t)
{
    return sf_result_value("nctdtridf", boost_call<nct_find_degrees_of_freedom_double>(p, nc, t));
}

double boost_nctdtrinc(double df, double p, double t)
{
    return sf_result_value("nctdtrinc", boost_call<nct_find_non_centrality_double>(df, p, t));
}

float boost_nctdtrit_float(float df, float nc, float p) { return sf_result_value("nctdtrit", boost_call<nct_ppf_float>(df, nc, p)); }

double boost_nctdtrit_double(double df, double nc, double p) { return sf_result_value("nctdtrit", boost_call<nct_ppf_double>(df, nc, p)); }

float boost_pdtrik_float(float p, float m) { return sf_result_value("pdtrik", boost_call<pdtrik_float>(p, m)); }

double boost_pdtrik_double(double p, double m) { return sf_result_value("pdtrik", boost_call<pdtrik_double>(p, m)); }

float boost_powm1_float(float x, float y) { return sf_result_value("powm1", boost_call<powm1_float>(x, y)); }

double boost_powm1_double(double x, double y) { return sf_result_value("powm1", boost_call<powm1_double>(x, y)); }

float boost_stdtr_float(float df, float t) { return sf_result_value("stdtr", boost_call<t_cdf_float>(df, t)); }

double boost_stdtr_double(double df, double t) { return sf_result_value("stdtr", boost_call<t_cdf_double>(df, t)); }

double boost_stdtridf_double(double p, double t) { return sf_result_value("stdtridf", boost_call<stdtridf_double>(p, t)); }

float boost_stdtrit_float(float df, float p) { return sf_result_value("stdtrit", boost_call<t_ppf_float>(df, p)); }

double boost_stdtrit_double(double df, double p) { return sf_result_value("stdtrit", boost_call<t_ppf_double>(df, p)); }
