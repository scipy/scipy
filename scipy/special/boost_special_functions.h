#ifndef BOOST_SPECIAL_FUNCTIONS_H
#define BOOST_SPECIAL_FUNCTIONS_H

#include <cmath>
#include <stdexcept>
#include "sf_error.h"

#include "boost/math/special_functions/beta.hpp"
#include "boost/math/special_functions/erf.hpp"
#include "boost/math/special_functions/powm1.hpp"
#include "boost/math/special_functions/gamma.hpp"
#include "boost/math/special_functions/hypergeometric_1F1.hpp"
#include "boost/math/special_functions/hypergeometric_pFq.hpp"

#include "boost/math/distributions.hpp"
#include <boost/math/distributions/inverse_gaussian.hpp>

typedef boost::math::policies::policy<
    boost::math::policies::promote_float<false >,
    boost::math::policies::promote_double<false >,
    boost::math::policies::max_root_iterations<400 >,
    boost::math::policies::discrete_quantile<boost::math::policies::real > > SpecialPolicy;

// Round up to achieve correct ppf(cdf) round-trips for discrete distributions
typedef boost::math::policies::policy<
    boost::math::policies::domain_error<boost::math::policies::ignore_error >,
    boost::math::policies::overflow_error<boost::math::policies::user_error >,
    boost::math::policies::evaluation_error<boost::math::policies::user_error >,
    boost::math::policies::promote_float<false >,
    boost::math::policies::promote_double<false >,
    boost::math::policies::discrete_quantile<
        boost::math::policies::integer_round_up > > StatsPolicy;

// Raise a RuntimeWarning making users aware that something went wrong during
// evaluation of the function, but return the best guess
template <class RealType>
RealType
boost::math::policies::user_evaluation_error(const char* function, const char* message, const RealType& val) {
    std::string msg("Error in function ");
    std::string haystack {function};
    const std::string needle {"%1%"};
    msg += haystack.replace(haystack.find(needle), needle.length(), typeid(RealType).name()) + ": ";
    // "message" may have %1%, but arguments don't always contain all
    // required information, so don't call boost::format for now
    msg += message;
    PyGILState_STATE save = PyGILState_Ensure();
    PyErr_WarnEx(PyExc_RuntimeWarning, msg.c_str(), 1);
    PyGILState_Release(save);
    return val;
}


template <class RealType>
RealType
boost::math::policies::user_overflow_error(const char* function, const char* message, const RealType& val) {
    std::string msg("Error in function ");
    std::string haystack {function};
    const std::string needle {"%1%"};
    msg += haystack.replace(haystack.find(needle), needle.length(), typeid(RealType).name()) + ": ";
    // From Boost docs: "overflow and underflow messages do not contain this %1% specifier
    //                   (since the value of value is immaterial in these cases)."
    if (message) {
        msg += message;
    }
    PyGILState_STATE save = PyGILState_Ensure();
    PyErr_SetString(PyExc_OverflowError, msg.c_str());
    PyGILState_Release(save);
    return 0;
}

template<typename Real>
static inline
Real ibeta_wrap(Real a, Real b, Real x)
{
    Real y;

    if (std::isnan(a) || std::isnan(b) || std::isnan(x)) {
        return NAN;
    }

    if ((a < 0) || (b < 0) || (x < 0) || (x > 1)) {
        sf_error("betainc", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }

    /* In limiting cases, SciPy treats `betainc` as a two parameter family
     * of functions of a single variable `x`, rather than as a function of
     * three variables `a`, `b`, `x`. The limit ``(a, b) -> (a0, b0)`` of
     * ``betainc(a, b, x)`` is treated as the pointwise limit in `x`.
     */

    if (((a == 0) && (b == 0)) || (std::isinf(a) && std::isinf(b))) {
        /* In the limit (a, b) -> (0+, 0+), the Beta distribution converges
         * to a Bernoulli(p) distribution, where p depends on the path in
         * which (a, b) approaches (0+, 0+).
         * e.g. if a = t*b then the limiting distribution will be
         * Bernoulli(t / (t + 1)). The a = 0, b = 0 case is thus indeterminate.
         * A similar statement can be made for the limit (a, b) -> (inf, inf).
         */
        return NAN;
    }

    if ((a == 0) || std::isinf(b)) {
        /* Distribution in the limit a -> 0+, b > 0 is a point distribution
         * at x = 0. The same is true in the limit b -> inf for fixed a.
         */
        return x > 0 ? 1 : 0;
    }

    if ((b == 0) || std::isinf(a)) {
        /* Distribution in the limit b -> 0+, a > 0 is a point distribution
         * at x = 1. The same is true in the limit a -> inf for fixed b.
         */
        return x < 1 ? 0 : 1;
    }

    try {
        y = boost::math::ibeta(a, b, x, SpecialPolicy());
    } catch (const std::domain_error& e) {
        sf_error("betainc", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("betainc", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("betainc", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (...) {
        sf_error("betainc", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    return y;
}

float
ibeta_float(float a, float b, float x)
{
    return ibeta_wrap(a, b, x);
}

double
ibeta_double(double a, double b, double x)
{
    return ibeta_wrap(a, b, x);
}


template<typename Real>
static inline
Real ibetac_wrap(Real a, Real b, Real x)
{
    Real y;

    if (std::isnan(a) || std::isnan(b) || std::isnan(x)) {
        return NAN;
    }

    if ((a < 0) || (b < 0) || (x < 0) || (x > 1)) {
        sf_error("betaincc", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }

    /* In limiting cases, SciPy treats `betaincc` as a two parameter family
     * of functions of a single variable `x`, rather than as a function of
     * three variables `a`, `b`, `x`. The limit ``(a, b) -> (a0, b0)`` of
     * ``betaincc(a, b, x)`` is treated as the pointwise limit in `x`.
     */

    if (((a == 0) && (b == 0)) || (std::isinf(a) && std::isinf(b))) {
        /* In the limit (a, b) -> (0+, 0+), the Beta distribution converges
         * to a Bernoulli(p) distribution, where p depends on the path in
         * which (a, b) approaches (0+, 0+).
         * e.g. if a = t*b then the limiting distribution will be
         * Bernoulli(t / (t + 1)). The a = 0, b = 0 case is thus indeterminate.
         * A similar statement can be made for the limit (a, b) -> (inf, inf).
         */
        return NAN;
    }

    if ((a == 0) || std::isinf(b)) {
        /* Distribution in the limit a -> 0+, b > 0 is a point distribution
         * at x = 0. The same is true in the limit b -> inf for fixed a.
         */
        return x > 0 ? 0 : 1;
    }

    if ((b == 0) || std::isinf(a)) {
        /* Distribution in the limit b -> 0+, a > 0 is a point distribution
         * at x = 1.  The same is true in the limit a -> inf for fixed b.
         */
        return x < 1 ? 1 : 0;
    }

    try {
        y = boost::math::ibetac(a, b, x, SpecialPolicy());
    } catch (const std::domain_error& e) {
        sf_error("betaincc", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("betaincc", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("betaincc", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (...) {
        sf_error("betaincc", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    return y;
}

float
ibetac_float(float a, float b, float x)
{
    return ibetac_wrap(a, b, x);
}

double
ibetac_double(double a, double b, double x)
{
    return ibetac_wrap(a, b, x);
}


template<typename Real>
static inline
Real ibeta_inv_wrap(Real a, Real b, Real p)
{
    Real y;

    if (std::isnan(a) || std::isnan(b) || std::isnan(p)) {
        return NAN;
    }
    if ((a <= 0) || (b <= 0) || (p < 0) || (p > 1)) {
        sf_error("betaincinv", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    try {
        y = boost::math::ibeta_inv(a, b, p, SpecialPolicy());
    } catch (const std::domain_error& e) {
        sf_error("betaincinv", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("betaincinv", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("betaincinv", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (...) {
        sf_error("betaincinv", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    return y;
}

float
ibeta_inv_float(float a, float b, float p)
{
    return ibeta_inv_wrap(a, b, p);
}

double
ibeta_inv_double(double a, double b, double p)
{
    return ibeta_inv_wrap(a, b, p);
}

template<typename Real>
static inline
Real ibeta_inva_wrap(Real p, Real b, Real x)
{
    Real y;

    if (std::isnan(p) || std::isnan(b) || std::isnan(x)) {
        return NAN;
    }
    if ((b <= 0) || (x <= 0) || (p < 0) || (p > 1)) {
        sf_error("btdtria", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    try {
        y = boost::math::ibeta_inva(b, x, p, SpecialPolicy());
    } catch (const std::domain_error& e) {
        sf_error("btdtria", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("btdtria", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("btdtria", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (...) {
        sf_error("btdtria", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    return y;
}

float
ibeta_inva_float(float p, float b, float x)
{
    return ibeta_inva_wrap(p, b, x);
}

double
ibeta_inva_double(double p, double b, double x)
{
    return ibeta_inva_wrap(p, b, x);
}

template<typename Real>
static inline
Real ibeta_invb_wrap(Real a, Real p, Real x)
{
    Real y;

    if (std::isnan(p) || std::isnan(a) || std::isnan(x)) {
        return NAN;
    }
    if ((a <= 0) || (x <= 0) || (p < 0) || (p > 1)) {
        sf_error("btdtrib", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    try {
        y = boost::math::ibeta_invb(a, x, p, SpecialPolicy());
    } catch (const std::domain_error& e) {
        sf_error("btdtrib", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("btdtrib", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("btdtrib", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (...) {
        sf_error("btdtrib", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    return y;
}

float
ibeta_invb_float(float a, float p, float x)
{
    return ibeta_invb_wrap(a, p, x);
}

double
ibeta_invb_double(double a, double p, double x)
{
    return ibeta_invb_wrap(a, p, x);
}

template<typename Real>
static inline
Real ibetac_inv_wrap(Real a, Real b, Real p)
{
    Real y;

    if (std::isnan(a) || std::isnan(b) || std::isnan(p)) {
        return NAN;
    }
    if ((a <= 0) || (b <= 0) || (p < 0) || (p > 1)) {
        sf_error("betainccinv", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    try {
        y = boost::math::ibetac_inv(a, b, p, SpecialPolicy());
    } catch (const std::domain_error& e) {
        sf_error("betainccinv", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("betainccinv", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("betainccinv", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (...) {
        sf_error("betainccinv", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    return y;
}

float
ibetac_inv_float(float a, float b, float p)
{
    return ibetac_inv_wrap(a, b, p);
}

double
ibetac_inv_double(double a, double b, double p)
{
    return ibetac_inv_wrap(a, b, p);
}

template<typename Real>
static inline
Real erfinv_wrap(Real x)
{
    Real y;

    if (x == -1) {
        return -INFINITY;
    }
    if (x == 1) {
        return INFINITY;
    }

    try {
        y = boost::math::erf_inv(x, SpecialPolicy());
    } catch (const std::domain_error& e) {
        sf_error("erfinv", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("erfinv", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("erfinv", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (...) {
        sf_error("erfinv", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    return y;
}

float
erfinv_float(float x)
{
    return erfinv_wrap(x);
}

double
erfinv_double(double x)
{
    return erfinv_wrap(x);
}


template<typename Real>
static inline
Real powm1_wrap(Real x, Real y)
{
    Real z;

    // Handle edge cases here instead of relying on boost.  This gives
    // better control of how we call sf_error().
    if (y == 0 || x == 1) {
        // (anything)**0 is 1
        // 1**(anything) is 1
        // This includes the case 0**0, and 'anything' includes inf and nan.
        return 0;
    }
    if (x == 0) {
        if (y < 0) {
            sf_error("powm1", SF_ERROR_DOMAIN, NULL);
            return INFINITY;
        }
        else if (y > 0) {
            return -1;
        }
    }
    if (x < 0 && std::trunc(y) != y) {
        // To compute x**y with x < 0, y must be an integer.
        sf_error("powm1", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }

    try {
        z = boost::math::powm1(x, y, SpecialPolicy());
    } catch (const std::domain_error& e) {
        sf_error("powm1", SF_ERROR_DOMAIN, NULL);
        z = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("powm1", SF_ERROR_OVERFLOW, NULL);

        // See: https://en.cppreference.com/w/cpp/numeric/math/pow
        if (x > 0) {
            if (y < 0) {
                z = 0;
            }
            else if (y == 0) {
                z = 1;
            }
            else {
                z = INFINITY;
            }
        }
        else if (x == 0) {
            z = INFINITY;
        }
        else {
            if (y < 0) {
                if (std::fmod(y, 2) == 0) {
                    z = 0;
                }
                else {
                    z = -0;
                }
            }
            else if (y == 0) {
                z = 1;
            }
            else {
                if (std::fmod(y, 2) == 0) {
                    z = INFINITY;
                }
                else {
                    z = -INFINITY;
                }
            }
        }
    } catch (const std::underflow_error& e) {
        sf_error("powm1", SF_ERROR_UNDERFLOW, NULL);
        z = 0;
    } catch (...) {
        sf_error("powm1", SF_ERROR_OTHER, NULL);
        z = NAN;
    }
    return z;
}

float
powm1_float(float x, float y)
{
    return powm1_wrap(x, y);
}

double
powm1_double(double x, double y)
{
    return powm1_wrap(x, y);
}


//
// This wrapper of hypergeometric_pFq is here because there are a couple
// edge cases where hypergeometric_1F1 in Boost version 1.80 and earlier
// has either a bug or an inconsistent behavior.  It turns out that
// hypergeometric_pFq does the right thing in those cases, so we'll use
// it until our copy of Boost is updated.
//
template<typename Real>
static inline
Real call_hypergeometric_pFq(Real a, Real b, Real x)
{
    Real y;

    try {
        Real p_abs_error = 0;
        y = boost::math::hypergeometric_pFq({a}, {b}, x, &p_abs_error, SpecialPolicy());
    } catch (const std::domain_error& e) {
        // The string "hyp1f1" is correct--don't change it to something like
        // "hypqfq".  The string refers to the SciPy special function, not the
        // underlying Boost function that is being called.
        sf_error("hyp1f1", SF_ERROR_DOMAIN, NULL);
        y = INFINITY;
    } catch (const std::overflow_error& e) {
        sf_error("hyp1f1", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("hyp1f1", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (...) {
        sf_error("hyp1f1", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    return y;
}

template<typename Real>
static inline
Real hyp1f1_boost_wrap(Real a, Real b, Real x)
{
    Real y;

    if (std::isnan(a) || std::isnan(b) || std::isnan(x)) {
        return NAN;
    }
    if (b <= 0 && std::trunc(b) == b) {
        // b is a non-positive integer.
        // Note: The code here is designed to preserve the historical behavior
        // of hyp1f1 in this edge case.  Other software, such as Boost, mpmath and
        // Mathematica, use a different convention for some of the subcases.
        if (b != 0  && a == b) {
            // In this case, use the Boost function hypergeometric_pFq
            // instead of hypergeometric_1F1.  This avoids an inconsistency
            // in Boost 1.80 and earlier; for details, see
            // https://github.com/boostorg/math/issues/829.
            return call_hypergeometric_pFq(a, b, x);
        }
        if (!(a < 0 && std::trunc(a) == a && a >= b)) {
            return INFINITY;
        }
        // Fall through and let the Boost function handle the remaining
        // cases.
    }
    if (a < 0 && std::trunc(a) == a && b > 0 && b == x) {
        // Avoid a bug in hypergeometric_1F1 in Boost 1.80 and earlier
        // that occurs when `a` is a negative integer, `b` is positive
        // and `b` == `x`.  hypergeometric_1F1 incorrectly sets a
        // floating point exception flag in this case; see
        // https://github.com/boostorg/math/issues/833.
        return call_hypergeometric_pFq(a, b, x);
    }

    // Use Boost's hypergeometric_1F1 for the basic calculation.  It should
    // also handle correctly any other special cases not covered above.
    // Catch all exceptions and handle them using the `special` error
    // handling function.
    try {
        // Real p_abs_error = 0;
        y = boost::math::hypergeometric_1F1(a, b, x, SpecialPolicy());
    } catch (const std::domain_error& e) {
        sf_error("hyp1f1", SF_ERROR_DOMAIN, NULL);
        y = INFINITY;
    } catch (const std::overflow_error& e) {
        sf_error("hyp1f1", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("hyp1f1", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (...) {
        sf_error("hyp1f1", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    return y;
}

double
hyp1f1_double(double a, double b, double x)
{
    return hyp1f1_boost_wrap(a, b, x);
}

float
hyp1f1_float(float a, float b, float x)
{
    return static_cast<float>(hyp1f1_double(a, b, x));
}

// patch for boost::math::beta_distribution throwing exception for
// x = 1, beta < 1 as well as x = 0, alpha < 1
template<typename Real>
Real beta_pdf_wrap(const Real x, const Real a, const Real b)
{
    if (std::isfinite(x)) {
        if ((x >= 1) && (b < 1)) {
            // x>1 should really be 0, but rv_continuous will do that for us
            return INFINITY;
        }
        else if ((x <= 0) && (a < 1)) {
            return INFINITY;
        }
        return boost::math::pdf(
            boost::math::beta_distribution<Real, StatsPolicy>(a, b), x);
    }
    return NAN;
}

float
beta_pdf_float(float x, float a, float b)
{
    return beta_pdf_wrap(x, a, b);
}

double
beta_pdf_double(double x, double a, double b)
{
    return beta_pdf_wrap(x, a, b);
}

template<typename Real>
Real
invgauss_ppf_wrap(const Real x, const Real mu, const Real s)
{
    return boost::math::quantile(
        boost::math::inverse_gaussian_distribution<Real, StatsPolicy>(mu, s), x);
}

float
invgauss_ppf_float(float x, float mu, float s)
{
    return invgauss_ppf_wrap(x, mu, s);
}

double
invgauss_ppf_double(double x, double mu, double s)
{
    return invgauss_ppf_wrap(x, mu, s);
}

template<typename Real>
Real
invgauss_isf_wrap(const Real x, const Real mu, const Real s)
{
    return boost::math::quantile(boost::math::complement(
        boost::math::inverse_gaussian_distribution<Real, StatsPolicy>(mu, s), x));
}

float
invgauss_isf_float(float x, float mu, float s)
{
    return invgauss_isf_wrap(x, mu, s);
}

double
invgauss_isf_double(double x, double mu, double s)
{
    return invgauss_isf_wrap(x, mu, s);
}

template<typename Real>
Real
cauchy_ppf_wrap(const Real p, const Real loc, const Real scale)
{
    return boost::math::quantile(
        boost::math::cauchy_distribution<Real, StatsPolicy>(loc, scale), p);
}

float
cauchy_ppf_float(float p, float loc, float scale)
{
    return cauchy_ppf_wrap(p, loc, scale);
}

double
cauchy_ppf_double(double p, double loc, double scale)
{
    return cauchy_ppf_wrap(p, loc, scale);
}

template<typename Real>
Real
cauchy_isf_wrap(const Real p, const Real loc, const Real scale)
{
    return boost::math::quantile(boost::math::complement(
        boost::math::cauchy_distribution<Real, StatsPolicy>(loc, scale), p));
}

float
cauchy_isf_float(float p, float loc, float scale)
{
    return cauchy_isf_wrap(p, loc, scale);
}

double
cauchy_isf_double(double p, double loc, double scale)
{
    return cauchy_isf_wrap(p, loc, scale);
}

template<typename Real>
Real
ncx2_pdf_wrap(const Real x, const Real k, const Real l)
{
    if (std::isfinite(x)) {
        try {
            using namespace boost::math;
            return pdf(
                non_central_chi_squared_distribution<Real, SpecialPolicy>(k, l), x);
        }
        catch (const std::overflow_error& e) {
            sf_error("_ncx2_pdf", SF_ERROR_OVERFLOW, NULL);
            return INFINITY;
        }
        catch (const std::underflow_error& e) {
            sf_error("_ncx2_pdf", SF_ERROR_UNDERFLOW, NULL);
            return 0;
        }
        catch (...) {
            sf_error("_ncx2_pdf", SF_ERROR_OTHER, NULL);
            return NAN;
        }
    }
    return NAN; // inf or -inf returns NAN
}

float
ncx2_pdf_float(float x, float k, float l)
{
    return ncx2_pdf_wrap(x, k, l);
}

double
ncx2_pdf_double(double x, double k, double l)
{
    return ncx2_pdf_wrap(x, k, l);
}

template<typename Real>
Real
ncx2_cdf_wrap(const Real x, const Real k, const Real l)
{
    if (std::isnan(x) || std::isnan(k) || std::isnan(l)) {
        return NAN;
    }
    if (k < 0 || x < 0 || l < 0) {
        sf_error("chndtr", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    // Special case handling for zero noncentrality
    // to get the same edge case behaviour as chdtr.
    if (l == 0 && (k == 0 || std::isinf(x))) {
        return 1;
    }
    if (l == 0 && std::isinf(k)) {
        return 0;
    }
    /* Edge case handling including noncentrality*/
    if (k == 0 || (!std::isinf(l) && std::isinf(k))) {
        return NAN;
    }
    if (std::isinf(l)) {
        return (std::isinf(x)) ? NAN : 0;
    }
    if (std::isinf(x) && !std::isinf(k)) {
        return 1;
    }
    Real y;
    try {
        using namespace boost::math;
        y = cdf(non_central_chi_squared_distribution<Real, SpecialPolicy>(k, l), x);
    } catch (...) {
        /* Boost was unable to produce a result. */
        sf_error("chndtr", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    if (y < 0 || y > 1) {
        // Result must be between 0 and 1 to be a valid CDF value.
        // Return NAN if the result is out of bounds because the answer
        // cannot be trusted.
        sf_error("chndtr", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
ncx2_cdf_float(float x, float k, float l)
{
    return ncx2_cdf_wrap(x, k, l);
}

double
ncx2_cdf_double(double x, double k, double l)
{
    return ncx2_cdf_wrap(x, k, l);
}

template<typename Real>
Real
ncx2_ppf_wrap(const Real x, const Real k, const Real l)
{
    if (std::isnan(x) || std::isnan(k) || std::isnan(l)) {
        return NAN;
    }
    if (k < 0 || x < 0 || l < 0 || x > 1) {
        sf_error("chndtrix", SF_ERROR_DOMAIN, NULL);
    return NAN;
    }
    Real y;
    try {
        y = boost::math::quantile(
            boost::math::non_central_chi_squared_distribution<Real, SpecialPolicy>(k, l), x);
    } catch (const std::domain_error& e) {
        sf_error("chndtrix", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("chndtrix", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("chndtrix", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (...) {
        sf_error("chndtrix", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    if (y < 0) {
        sf_error("chndtrix", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
ncx2_ppf_float(float x, float k, float l)
{
    return ncx2_ppf_wrap(x, k, l);
}

double
ncx2_ppf_double(double x, double k, double l)
{
    return ncx2_ppf_wrap(x, k, l);
}

template<typename Real>
Real
ncx2_find_noncentrality_wrap(const Real x, const Real k, const Real p)
{
    if (std::isnan(x) || std::isnan(k) || std::isnan(p)) {
        return NAN;
    }
    if (k < 0 || x < 0 || p < 0 || p > 1) {
        sf_error("chndtrinc", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    Real y;
    try {
        y = boost::math::non_central_chi_squared_distribution<Real, SpecialPolicy>::find_non_centrality(k, x, p);
    } catch (const std::domain_error& e) {
        sf_error("chndtrinc", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("chndtrinc", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("chndtrinc", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (...) {
        sf_error("chndtrinc", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    if (y < 0) {
        sf_error("chndtrinc", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
ncx2_find_noncentrality_float(float x, float k, float p)
{
    return ncx2_find_noncentrality_wrap(x, k, p);
}

double
ncx2_find_noncentrality_double(double x, double k, double p)
{
    return ncx2_find_noncentrality_wrap(x, k, p);
}

template<typename Real>
Real
ncx2_find_degrees_of_freedom_wrap(const Real x, const Real p, const Real l)
{
    if (std::isnan(x) || std::isnan(l) || std::isnan(p)) {
        return NAN;
    }
    if (l < 0 || x < 0 || p < 0 || p > 1) {
        sf_error("chndtridf", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    Real y;
    try {
        y = boost::math::non_central_chi_squared_distribution<Real, SpecialPolicy>::find_degrees_of_freedom(l, x, p);
    } catch (const std::domain_error& e) {
        sf_error("chndtridf", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("chndtridf", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("chndtridf", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (...) {
        sf_error("chndtridf", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    if (y < 0) {
        sf_error("chndtridf", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
ncx2_find_degrees_of_freedom_float(float x, float p, float l)
{
    return ncx2_find_degrees_of_freedom_wrap(x, p, l);
}

double
ncx2_find_degrees_of_freedom_double(double x, double p, double l)
{
    return ncx2_find_degrees_of_freedom_wrap(x, p, l);
}

template<typename Real>
Real
ncx2_sf_wrap(const Real x, const Real k, const Real l)
{
    return boost::math::cdf(boost::math::complement(
        boost::math::non_central_chi_squared_distribution<Real, StatsPolicy>(k, l), x));
}

float
ncx2_sf_float(float x, float k, float l)
{
    return ncx2_sf_wrap(x, k, l);
}

double
ncx2_sf_double(double x, double k, double l)
{
    return ncx2_sf_wrap(x, k, l);
}

template<typename Real>
Real
ncx2_isf_wrap(const Real x, const Real k, const Real l)
{
    return boost::math::quantile(boost::math::complement(
        boost::math::non_central_chi_squared_distribution<Real, StatsPolicy>(k, l), x));
}

float
ncx2_isf_float(float x, float k, float l)
{
    return ncx2_isf_wrap(x, k, l);
}

double
ncx2_isf_double(double x, double k, double l)
{
    return ncx2_isf_wrap(x, k, l);
}

template<typename Real>
Real
ncf_pdf_wrap(const Real x, const Real v1, const Real v2, const Real l)
{
    if (std::isfinite(x)) {
        return boost::math::pdf(
            boost::math::non_central_f_distribution<Real, StatsPolicy>(v1, v2, l), x);
    }
    return NAN; // inf or -inf returns NAN
}

float
ncf_pdf_float(float x, float v1, float v2, float l)
{
    return ncf_pdf_wrap(x, v1, v2, l);
}

double
ncf_pdf_double(double x, double v1, double v2, double l)
{
    return ncf_pdf_wrap(x, v1, v2, l);
}

template<typename Real>
Real
ncf_cdf_wrap(const Real v1, const Real v2, const Real l, const Real x)
{
    if (std::isnan(x) || std::isnan(v1) || std::isnan(v2) || std::isnan(l)) {
        return NAN;
    }
    if ((v1 <= 0) || (v2 <= 0) || (l < 0) || (x < 0)) {
        sf_error("ncfdtr", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    if (std::isinf(x)) {
        // inf => 1. We've already returned if x < 0, so this can only be +inf.
        return 1.0;
    }
    Real y;
    try {
        using namespace boost::math;
        y = cdf(non_central_f_distribution<Real, SpecialPolicy>(v1, v2, l), x);
    } catch (...) {
        /* Boost was unable to produce a result. Can happen when one or both
         * of v1 and v2 is very small and x is very large. e.g.
         * ncdtr(1e-100, 3, 1.5, 1e100). */
        sf_error("ncfdtr", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    if ((y < 0) || (y > 1)) {
        /* Boost can return results far out of bounds when dfd and dfn are both large
         * and of similar magnitude. Return NAN if the result is out of bounds because
         * the answer cannot be trusted. */
        sf_error("ncfdtr", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
ncf_cdf_float(float v1, float v2, float l, float x)
{
    return ncf_cdf_wrap(v1, v2, l, x);
}

double
ncf_cdf_double(double v1, double v2, double l, double x)
{
    return ncf_cdf_wrap(v1, v2, l, x);
}

template<typename Real>
Real
ncf_ppf_wrap(const Real v1, const Real v2, const Real l, const Real x)
{
    if (std::isnan(x) || std::isnan(v1) || std::isnan(v2) || std::isnan(l)) {
        return NAN;
    }
    if ((v1 <= 0) || (v2 <= 0) || (l < 0) || (x < 0) || (x > 1)) {
        sf_error("ncfdtri", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    Real y;
    try {
        using namespace boost::math;
        y = quantile<Real, SpecialPolicy>(
                non_central_f_distribution<Real, SpecialPolicy>(v1, v2, l), x);
    } catch (const std::domain_error& e) {
        sf_error("ncfdtri", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("ncfdtri", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("ncfdtri", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (...) {
        sf_error("ncfdtri", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
ncf_ppf_float(float v1, float v2, float l, float x)
{
    return ncf_ppf_wrap(v1, v2, l, x);
}

double
ncf_ppf_double(double v1, double v2, double l, double x)
{
    return ncf_ppf_wrap(v1, v2, l, x);
}

template<typename Real>
Real
ncf_sf_wrap(const Real x, const Real v1, const Real v2, const Real l)
{
    return boost::math::cdf(boost::math::complement(
        boost::math::non_central_f_distribution<Real, StatsPolicy>(v1, v2, l), x));
}

float
ncf_sf_float(float x, float v1, float v2, float l)
{
    return ncf_sf_wrap(x, v1, v2, l);
}

double
ncf_sf_double(double x, double v1, double v2, double l)
{
    return ncf_sf_wrap(x, v1, v2, l);
}

template<typename Real>
Real
ncf_isf_wrap(const Real x, const Real v1, const Real v2, const Real l)
{
    return boost::math::quantile(boost::math::complement(
        boost::math::non_central_f_distribution<Real, StatsPolicy>(v1, v2, l), x));
}

float
ncf_isf_float(float x, float v1, float v2, float l)
{
    return ncf_isf_wrap(x, v1, v2, l);
}

double
ncf_isf_double(double x, double v1, double v2, double l)
{
    return ncf_isf_wrap(x, v1, v2, l);
}

// Wrapper for Boost noncentral F find_non_centrality
template<typename Real>
Real
ncf_find_non_centrality_wrap(const Real dfn, const Real dfd, const Real p, const Real f)
{
    if (std::isnan(dfn) || std::isnan(dfd) || std::isnan(p) || std::isnan(f)) {
        return NAN;
    }
    if (dfn <= 0 || dfd <= 0 || p < 0 || p > 1 || f < 0) {
        sf_error("ncfdtrinc", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    Real y;
    try {
        y = boost::math::non_central_f_distribution<Real, SpecialPolicy>::find_non_centrality(f, dfn, dfd, p);
    } catch (const std::domain_error& e) {
        sf_error("ncfdtrinc", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::underflow_error& e) {
        sf_error("ncfdtrinc", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (const std::overflow_error& e) {
        sf_error("ncfdtrinc", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (...) {
        sf_error("ncfdtrinc", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    if (y < 0) {
        sf_error("ncfdtrinc", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
ncf_find_non_centrality_float(float dfn, float dfd, float p, float f)
{
    return ncf_find_non_centrality_wrap(dfn, dfd, p, f);
}

double
ncf_find_non_centrality_double(double dfn, double dfd, double p, double f)
{
    return ncf_find_non_centrality_wrap(dfn, dfd, p, f);
}

// p, dfd, nc, f

template<typename Real>
Real
ncf_find_dfd_wrap(const Real dfn, const Real p, const Real nc, const Real f)
{
    if (std::isnan(p) || std::isnan(dfn) || std::isnan(nc) || std::isnan(f)) {
        return NAN;
    }
    if (p < 0 || p > 1 || dfn <= 0 || f < 0) {
        sf_error("ncfdtridfd", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    Real y;
    try {
        y = boost::math::non_central_f_distribution<Real, SpecialPolicy>::find_v2(f, dfn, nc, p);
    } catch (const std::domain_error& e) {
        sf_error("ncfdtridfd", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::underflow_error& e) {
        sf_error("ncfdtridfd", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (const std::overflow_error& e) {
        sf_error("ncfdtridfd", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (...) {
        sf_error("ncfdtridfd", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    if (y < 0) {
        sf_error("ncfdtridfd", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

double ncf_find_dfd_double(double p, double dfn, double nc, double f)
{
    return ncf_find_dfd_wrap(p, dfn, nc, f);
}

float ncf_find_dfd_float(float p, float dfn, float nc, float f)
{
    return ncf_find_dfd_wrap(p, dfn, nc, f);
}

// SciPy argument order: p, dfd, nc, f

template<typename Real>
Real
ncf_find_dfn_wrap(const Real p, const Real dfd, const Real nc, const Real f)
{
    if (std::isnan(p) || std::isnan(dfd) || std::isnan(nc) || std::isnan(f)) {
        return NAN;
    }
    if (p < 0 || p > 1 || dfd <= 0 || f < 0) {
        sf_error("ncfdtridfn", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    Real y;
    try {
        y = boost::math::non_central_f_distribution<Real, SpecialPolicy>::find_v1(f, dfd, nc, p);
    } catch (const std::domain_error& e) {
        sf_error("ncfdtridfn", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::underflow_error& e) {
        sf_error("ncfdtridfn", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (const std::overflow_error& e) {
        sf_error("ncfdtridfn", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (...) {
        sf_error("ncfdtridfn", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    if (y < 0) {
        sf_error("ncfdtridfn", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

double ncf_find_dfn_double(double p, double dfd, double nc, double f)
{
    return ncf_find_dfn_wrap(p, dfd, nc, f);
}

float ncf_find_dfn_float(float p, float dfd, float nc, float f)
{
    return ncf_find_dfn_wrap(p, dfd, nc, f);
}

#define RETURN_NAN(v, c) if( v <= c ) { \
        return NAN; \
    } \

float
ncf_mean_float(float v1, float v2, float l)
{
    RETURN_NAN(v2, 2.0);
    return boost::math::mean(boost::math::non_central_f_distribution<float, StatsPolicy>(v1, v2, l));
}

double
ncf_mean_double(double v1, double v2, double l)
{
    RETURN_NAN(v2, 2.0);
    return boost::math::mean(boost::math::non_central_f_distribution<double, StatsPolicy>(v1, v2, l));
}

float
ncf_variance_float(float v1, float v2, float l)
{
    RETURN_NAN(v2, 4.0);
    return boost::math::variance(boost::math::non_central_f_distribution<float, StatsPolicy>(v1, v2, l));
}

double
ncf_variance_double(double v1, double v2, double l)
{
    RETURN_NAN(v2, 4.0);
    return boost::math::variance(boost::math::non_central_f_distribution<double, StatsPolicy>(v1, v2, l));
}

float
ncf_skewness_float(float v1, float v2, float l)
{
    RETURN_NAN(v2, 6.0);
    return boost::math::skewness(boost::math::non_central_f_distribution<float, StatsPolicy>(v1, v2, l));
}

double
ncf_skewness_double(double v1, double v2, double l)
{
    RETURN_NAN(v2, 6.0);
    return boost::math::skewness(boost::math::non_central_f_distribution<double, StatsPolicy>(v1, v2, l));
}

float
ncf_kurtosis_excess_float(float v1, float v2, float l)
{
    RETURN_NAN(v2, 8.0);
    return boost::math::kurtosis_excess(boost::math::non_central_f_distribution<float, StatsPolicy>(v1, v2, l));
}

double
ncf_kurtosis_excess_double(double v1, double v2, double l)
{
    RETURN_NAN(v2, 8.0);
    return boost::math::kurtosis_excess(boost::math::non_central_f_distribution<double, StatsPolicy>(v1, v2, l));
}

template<typename Real>
Real
nct_cdf_wrap(const Real v, const Real l, const Real x)
{
    if (std::isnan(x) || std::isnan(v) || std::isnan(l)) {
        return NAN;
    }
    if (v <= 0) {
        sf_error("nctdtr", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    if (std::isinf(x)) {
        return (x > 0) ? 1.0 : 0.0;
    }
    Real y;
    try {
        using namespace boost::math;
        y = cdf(non_central_t_distribution<Real, SpecialPolicy>(v, l), x);
    } catch (...) {
        /* Boost was unable to produce a result. */
        sf_error("nctdtr", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    if ((y < 0) || (y > 1)) {
        // Result must be between 0 and 1 to be a valid CDF value.
        // Return NAN if the result is out of bounds because the answer
        // cannot be trusted.
        sf_error("nctdtr", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
nct_cdf_float(float v, float l, float x)
{
    return nct_cdf_wrap(v, l, x);
}

double
nct_cdf_double(double v, double l, double x)
{
    return nct_cdf_wrap(v, l, x);
}

template<typename Real>
Real
nct_pdf_wrap(const Real x, const Real v, const Real l)
{
    if (std::isfinite(x)) {
        return boost::math::pdf(
            boost::math::non_central_t_distribution<Real, StatsPolicy>(v, l), x);
    }
    return NAN;
}

float
nct_pdf_float(float x, float v, float l)
{
    return nct_pdf_wrap(x, v, l);
}

double
nct_pdf_double(double x, double v, double l)
{
    return nct_pdf_wrap(x, v, l);
}

template<typename Real>
Real
nct_ppf_wrap(const Real v, const Real l, const Real x)
{
    if (std::isnan(x) || std::isnan(v) || std::isnan(l)) {
        return NAN;
    }
    if (v <= 0 || x < 0 || x > 1) {
        sf_error("nctdtrit", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    Real y;
    try {
        y = boost::math::quantile(
            boost::math::non_central_t_distribution<Real, SpecialPolicy>(v, l), x);
    }
    catch (const std::domain_error& e) {
        sf_error("nctdtrit", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("nctdtrit", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("nctdtrit", SF_ERROR_UNDERFLOW, NULL);
        y = 0; 
    } catch (...) {
        /* Boost was unable to produce a result. */
        sf_error("nctdtrit", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
nct_ppf_float(float v, float l, float x)
{
    return nct_ppf_wrap(v, l, x);
}

double
nct_ppf_double(double v, double l, double x)
{
    return nct_ppf_wrap(v, l, x);
}

template<typename Real>
Real
nct_sf_wrap(const Real x, const Real v, const Real l)
{
    return boost::math::cdf(boost::math::complement(
        boost::math::non_central_t_distribution<Real, StatsPolicy>(v, l), x));
}

float
nct_sf_float(float x, float v, float l)
{
    return nct_sf_wrap(x, v, l);
}

double
nct_sf_double(double x, double v, double l)
{
    return nct_sf_wrap(x, v, l);
}

template<typename Real>
Real
nct_isf_wrap(const Real x, const Real v, const Real l)
{
    return boost::math::quantile(boost::math::complement(
        boost::math::non_central_t_distribution<Real, StatsPolicy>(v, l), x));
}

float
nct_isf_float(float x, float v, float l)
{
    return nct_isf_wrap(x, v, l);
}

double
nct_isf_double(double x, double v, double l)
{
    return nct_isf_wrap(x, v, l);
}

// Wrapper for Boost noncentral T find_non_centrality
template<typename Real>
Real
nct_find_non_centrality_wrap(const Real v, const Real p, const Real x)
{
    if (std::isnan(v) || std::isnan(x) || std::isnan(p)) {
        return NAN;
    }
    if (v <= 0 || p < 0 || p > 1) {
        sf_error("nctdtrinc", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    Real y;
    try {
        y = boost::math::non_central_t_distribution<Real, SpecialPolicy>::find_non_centrality(v, x, p);
    } catch (const std::domain_error& e) {
        sf_error("nctdtrinc", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::underflow_error& e) {
        sf_error("nctdtrinc", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (...) {
        sf_error("nctdtrinc", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    return y;
}

float nct_find_non_centrality_float(float v, float p, float x)
{
    return nct_find_non_centrality_wrap(v, p, x);
}

double nct_find_non_centrality_double(double v, double p, double x)
{
    return nct_find_non_centrality_wrap(v, p, x);
}

// Wrapper for Boost noncentral T find_degrees_of_freedom
template<typename Real>
Real
nct_find_degrees_of_freedom_wrap(const Real p, const Real nc, const Real t)
{
    if (std::isnan(p) || std::isnan(nc) || std::isnan(t)) {
        return NAN;
    }
    if (p < 0 || p > 1) {
        sf_error("nctdtridf", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    Real y;
    try {
        // Boost signature: find_degrees_of_freedom(delta, x, p)
        y = boost::math::non_central_t_distribution<Real, SpecialPolicy>::find_degrees_of_freedom(nc, t, p);
    } catch (const std::domain_error& e) {
        sf_error("nctdtridf", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::underflow_error& e) {
        sf_error("nctdtridf", SF_ERROR_UNDERFLOW, NULL);
        y = std::numeric_limits<Real>::min();
    } catch (...) {
        sf_error("nctdtridf", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    if (y <= 0) {
        sf_error("nctdtridf", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
nct_find_degrees_of_freedom_float(float p, float nc, float t)
{
    return nct_find_degrees_of_freedom_wrap(p, nc, t);
}

double
nct_find_degrees_of_freedom_double(double p, double nc, double t)
{
    return nct_find_degrees_of_freedom_wrap(p, nc, t);
}

float
nct_mean_float(float v, float l)
{
    RETURN_NAN(v, 1.0);
    return boost::math::mean(boost::math::non_central_t_distribution<float, StatsPolicy>(v, l));
}

double
nct_mean_double(double v, double l)
{
    RETURN_NAN(v, 1.0);
    return boost::math::mean(boost::math::non_central_t_distribution<double, StatsPolicy>(v, l));
}

float
nct_variance_float(float v, float l)
{
    RETURN_NAN(v, 2.0);
    return boost::math::variance(boost::math::non_central_t_distribution<float, StatsPolicy>(v, l));
}

double
nct_variance_double(double v, double l)
{
    RETURN_NAN(v, 2.0);
    return boost::math::variance(boost::math::non_central_t_distribution<double, StatsPolicy>(v, l));
}

float
nct_skewness_float(float v, float l)
{
    RETURN_NAN(v, 3.0);
    return boost::math::skewness(boost::math::non_central_t_distribution<float, StatsPolicy>(v, l));
}

double
nct_skewness_double(double v, double l)
{
    RETURN_NAN(v, 3.0);
    return boost::math::skewness(boost::math::non_central_t_distribution<double, StatsPolicy>(v, l));
}

float
nct_kurtosis_excess_float(float v, float l)
{
    RETURN_NAN(v, 4.0);
    return boost::math::kurtosis_excess(boost::math::non_central_t_distribution<float, StatsPolicy>(v, l));
}

double
nct_kurtosis_excess_double(double v, double l)
{
    RETURN_NAN(v, 4.0);
    return boost::math::kurtosis_excess(boost::math::non_central_t_distribution<double, StatsPolicy>(v, l));
}

template<typename Real>
Real
t_cdf_wrap(const Real v, const Real x)
{
    if (std::isnan(x) || std::isnan(v)) {
        return NAN;
    }
    if (v <= 0) {
        sf_error("stdtr", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    if (std::isinf(x)) {
        return  (x > 0) ? 1.0 : 0.0;
    }
    Real y;
    try {
        y = boost::math::cdf(
                boost::math::students_t_distribution<Real, SpecialPolicy>(v), x);
    } catch (...) {
        /* Boost was unable to produce a result. */
        sf_error("stdtr", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    if ((y < 0) || (y > 1)) {
        /* Result must be between 0 and 1 to be a valid CDF value.
           Return NAN if the result is out of bounds because the answer cannot be trusted. */
        sf_error("stdtr", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
t_cdf_float(float v, float x)
{
    return t_cdf_wrap(v, x);
}

double
t_cdf_double(double v, double x)
{
    return t_cdf_wrap(v, x);
}

template<typename Real>
Real
t_ppf_wrap(const Real v, const Real x)
{
    if (std::isnan(x) || std::isnan(v)) {
        return NAN;
    }
    if (v <= 0 || x < 0 || x > 1) {
        sf_error("stdtrit", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    Real y;
    try {
        y = boost::math::quantile(
            boost::math::students_t_distribution<Real, SpecialPolicy>(v), x);
    }
    catch (const std::domain_error& e) {
        sf_error("stdtrit", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("stdtrit", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("stdtrit", SF_ERROR_UNDERFLOW, NULL);
        y = 0; 
    } catch (...) {
        /* Boost was unable to produce a result. */
        sf_error("stdtrit", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
t_ppf_float(float v, float x)
{
    return t_ppf_wrap(v, x);
}

double
t_ppf_double(double v, double x)
{
    return t_ppf_wrap(v, x);
}

template<typename Real>
Real
skewnorm_cdf_wrap(const Real x, const Real l, const Real sc, const Real sh)
{
    if (std::isfinite(x)) {
        return boost::math::cdf(
            boost::math::skew_normal_distribution<Real, StatsPolicy>(l, sc, sh), x);
    }
    // -inf => 0, inf => 1
    return 1 - std::signbit(x);
}

float
skewnorm_cdf_float(float x, float l, float sc, float sh)
{
    return skewnorm_cdf_wrap(x, l, sc, sh);
}

double
skewnorm_cdf_double(double x, double l, double sc, double sh)
{
    return skewnorm_cdf_wrap(x, l, sc, sh);
}

template<typename Real>
Real
skewnorm_ppf_wrap(const Real x, const Real l, const Real sc, const Real sh)
{
    return boost::math::quantile(
        boost::math::skew_normal_distribution<Real, StatsPolicy>(l, sc, sh), x);
}

float
skewnorm_ppf_float(float x, float l, float sc, float sh)
{
    return skewnorm_ppf_wrap(x, l, sc, sh);
}

double
skewnorm_ppf_double(double x, double l, double sc, double sh)
{
    return skewnorm_ppf_wrap(x, l, sc, sh);
}

template<typename Real>
Real
skewnorm_isf_wrap(const Real x, const Real l, const Real sc, const Real sh)
{
    return boost::math::quantile(boost::math::complement(
        boost::math::skew_normal_distribution<Real, StatsPolicy>(l, sc, sh), x));
}

float
skewnorm_isf_float(float x, float l, float sc, float sh)
{
    return skewnorm_isf_wrap(x, l, sc, sh);
}

double
skewnorm_isf_double(double x, double l, double sc, double sh)
{
    return skewnorm_isf_wrap(x, l, sc, sh);
}

template<typename Real>
Real
binom_pmf_wrap(const Real x, const Real n, const Real p)
{
    if (std::isfinite(x)) {
        return boost::math::pdf(
            boost::math::binomial_distribution<Real, StatsPolicy>(n, p), x);
    }
    return NAN; // inf or -inf returns NAN
}

float
binom_pmf_float(float x, float n, float p)
{
    return binom_pmf_wrap(x, n, p);
}

double
binom_pmf_double(double x, double n, double p)
{
    return binom_pmf_wrap(x, n, p);
}

template<typename Real>
Real
binom_cdf_wrap(const Real x, const Real n, const Real p)
{

    if (std::isfinite(x)) {
        try {
            return boost::math::cdf(
                boost::math::binomial_distribution<Real, StatsPolicy>(n, p), x);
        } catch (...) {
            /* Boost was unable to produce a result. */
            return NAN;
        }
    }
    if (std::isnan(x)) {
        return NAN;
    }
    // -inf => 0, inf => 1
    return 1 - std::signbit(x);
}

float
binom_cdf_float(float x, float n, float p)
{
    return binom_cdf_wrap(x, n, p);
}

double
binom_cdf_double(double x, double n, double p)
{
    return binom_cdf_wrap(x, n, p);
}


// Binomial distribution quantile is wrapped once
// for special.bdtrik
// and once for stats due to different rounding policies
template<typename Real, typename Policy>
Real
bdtrik_wrap(const Real x, const Real n, const Real p, const Policy& policy_)
{
    if (std::isnan(x) || std::isnan(n) || std::isnan(p)) {
        return NAN;
    }
    if (n < 0 || p < 0 || p > 1 || x < 0 || x > 1) {
        sf_error("bdtrik", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    Real y;
    try {
         y = boost::math::quantile(
            boost::math::binomial_distribution<Real, Policy>(n, p), x);
    } catch (const std::domain_error& e) {
        sf_error("bdtrik", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("bdtrik", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("bdtrik", SF_ERROR_UNDERFLOW, NULL);
        y = 0; 
    } catch (...) {
        sf_error("bdtrik", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    if (y < 0 || y > n) {
        sf_error("bdtrik", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
bdtrik_float(float x, float n, float p)
{
    return bdtrik_wrap(x, n, p, SpecialPolicy());
}

double
bdtrik_double(double x, double n, double p)
{
    return bdtrik_wrap(x, n, p, SpecialPolicy());
}

float 
binom_ppf_float(float x, float n, float p)
{
    return bdtrik_wrap(x, n, p, StatsPolicy());
}

double
binom_ppf_double(double x, double n, double p)
{
    return bdtrik_wrap(x, n, p, StatsPolicy());
}

template<typename Real>
Real
binom_sf_wrap(const Real x, const Real n, const Real p)
{
    try {
        return boost::math::cdf(boost::math::complement(
            boost::math::binomial_distribution<Real, StatsPolicy>(n, p), x));
    } catch (...) {
        /* Boost was unable to produce a result. */
        return NAN;
    }
}

float
binom_sf_float(float x, float n, float p)
{
    return binom_sf_wrap(x, n, p);
}

double
binom_sf_double(double x, double n, double p)
{
    return binom_sf_wrap(x, n, p);
}

template<typename Real>
Real
binom_isf_wrap(const Real x, const Real n, const Real p)
{
    try {
        return boost::math::quantile(boost::math::complement(
            boost::math::binomial_distribution<Real, StatsPolicy>(n, p), x));
    } catch (...) {
        /* Boost was unable to produce a result. */
        return NAN;
    }
}

float
binom_isf_float(float x, float n, float p)
{
    return binom_isf_wrap(x, n, p);
}

double
binom_isf_double(double x, double n, double p)
{
    return binom_isf_wrap(x, n, p);
}

template<typename Real>
Real
bdtrin_wrap(const Real k, const Real y, const Real p)
{
    if (std::isnan(p) || std::isnan(k) || std::isnan(y)) {
        return NAN;
    }
    if (k < 0 || y < 0 || y > 1 || p < 0 || p > 1) {
        sf_error("bdtrin", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    Real n;
    try {
        n = boost::math::binomial_distribution<Real, SpecialPolicy>::find_minimum_number_of_trials(
            k, p, y);
    } catch (const std::domain_error& e) {
        sf_error("bdtrin", SF_ERROR_DOMAIN, NULL);
        n = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("bdtrin", SF_ERROR_OVERFLOW, NULL);
        n = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("bdtrin", SF_ERROR_UNDERFLOW, NULL);
        n = 0;
    } catch (...) {
        sf_error("bdtrin", SF_ERROR_OTHER, NULL);
        n = NAN;
    }
    if (n < 0) {
        sf_error("bdtrin", SF_ERROR_NO_RESULT, NULL);
        n = NAN;
    }
    return n;
}

double bdtrin_double(double k, double y, double p)
{
    return bdtrin_wrap(k, y, p);
}

float bdtrin_float(float k, float y, float p)
{
    return bdtrin_wrap(k, y, p);
}

template<typename Real>
Real
nbinom_pmf_wrap(const Real x, const Real r, const Real p)
{
    if (std::isfinite(x)) {
        return boost::math::pdf(
            boost::math::negative_binomial_distribution<Real, StatsPolicy>(r, p), x);
    }
    return NAN; // inf or -inf returns NAN
}

float
nbinom_pmf_float(float x, float r, float p)
{
    return nbinom_pmf_wrap(x, r, p);
}

double
nbinom_pmf_double(double x, double r, double p)
{
    return nbinom_pmf_wrap(x, r, p);
}

template<typename Real>
Real
nbinom_cdf_wrap(const Real x, const Real r, const Real p)
{
    if (std::isfinite(x)) {
        return boost::math::cdf(
            boost::math::negative_binomial_distribution<Real, StatsPolicy>(r, p), x);
    }
    // -inf => 0, inf => 1
    return 1 - std::signbit(x);
}

float
nbinom_cdf_float(float x, float r, float p)
{
    return nbinom_cdf_wrap(x, r, p);
}

double
nbinom_cdf_double(double x, double r, double p)
{
    return nbinom_cdf_wrap(x, r, p);
}

// Neg. binomial distribution quantile is wrapped once
// for special.nbdtrik
// and once for stats due to different rounding policies
template<typename Real, typename Policy>
Real
nbdtrik_wrap(const Real x, const Real n, const Real p, const Policy& policy_)
{
    if (std::isnan(x) || std::isnan(n) || std::isnan(p)) {
        return NAN;
    }
    if (n < 0 || p < 0 || p > 1 || x < 0 || x > 1) {
        sf_error("nbdtrik", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    Real y;
    try {
         y = boost::math::quantile(
            boost::math::negative_binomial_distribution<Real, Policy>(n, p), x);
    } catch (const std::domain_error& e) {
        sf_error("nbdtrik", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("nbdtrik", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("nbdtrik", SF_ERROR_UNDERFLOW, NULL);
        y = 0; 
    } catch (...) {
        sf_error("nbdtrik", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    if (y < 0) {
        sf_error("nbdtrik", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
nbdtrik_float(float x, float n, float p)
{
    return nbdtrik_wrap(x, n, p, SpecialPolicy());
}

double
nbdtrik_double(double x, double n, double p)
{
    return nbdtrik_wrap(x, n, p, SpecialPolicy());
}

float 
nbinom_ppf_float(float x, float n, float p)
{
    return nbdtrik_wrap(x, n, p, StatsPolicy());
}

double
nbinom_ppf_double(double x, double n, double p)
{
    return nbdtrik_wrap(x, n, p, StatsPolicy());
}

template<typename Real>
Real
nbinom_sf_wrap(const Real x, const Real r, const Real p)
{
    return boost::math::cdf(boost::math::complement(
        boost::math::negative_binomial_distribution<Real, StatsPolicy>(r, p), x));
}

float
nbinom_sf_float(float x, float r, float p)
{
    return nbinom_sf_wrap(x, r, p);
}

double
nbinom_sf_double(double x, double r, double p)
{
    return nbinom_sf_wrap(x, r, p);
}

template<typename Real>
Real
nbinom_isf_wrap(const Real x, const Real r, const Real p)
{
    return boost::math::quantile(boost::math::complement(
        boost::math::negative_binomial_distribution<Real, StatsPolicy>(r, p), x));
}

float
nbinom_isf_float(float x, float r, float p)
{
    return nbinom_isf_wrap(x, r, p);
}

double
nbinom_isf_double(double x, double r, double p)
{
    return nbinom_isf_wrap(x, r, p);
}

float
nbinom_mean_float(float r, float p)
{
    return boost::math::mean(boost::math::negative_binomial_distribution<float, StatsPolicy>(r, p));
}

double
nbinom_mean_double(double r, double p)
{
    return boost::math::mean(boost::math::negative_binomial_distribution<double, StatsPolicy>(r, p));
}

float
nbinom_variance_float(float r, float p)
{
    return boost::math::variance(boost::math::negative_binomial_distribution<float, StatsPolicy>(r, p));
}

double
nbinom_variance_double(double r, double p)
{
    return boost::math::variance(boost::math::negative_binomial_distribution<double, StatsPolicy>(r, p));
}

float
nbinom_skewness_float(float r, float p)
{
    return boost::math::skewness(boost::math::negative_binomial_distribution<float, StatsPolicy>(r, p));
}

double
nbinom_skewness_double(double r, double p)
{
    return boost::math::skewness(boost::math::negative_binomial_distribution<double, StatsPolicy>(r, p));
}

float
nbinom_kurtosis_excess_float(float r, float p)
{
    return boost::math::kurtosis_excess(boost::math::negative_binomial_distribution<float, StatsPolicy>(r, p));
}

double
nbinom_kurtosis_excess_double(double r, double p)
{
    return boost::math::kurtosis_excess(boost::math::negative_binomial_distribution<double, StatsPolicy>(r, p));
}

template<typename Real>
static inline
Real nbinom_invn_wrap(Real k, Real y, Real p)
{
    Real n;
    Real num_trials;

    if (std::isnan(k) || std::isnan(y) || std::isnan(p)) {
        return NAN;
    }
    // The edge cases of p=0,1 is handled in boost 
    if ((k < 0) || (y <= 0) || (y >= 1) || (p < 0) || (p > 1)) {
        sf_error("nbdtrin", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    try {
        num_trials = boost::math::negative_binomial_distribution<Real, SpecialPolicy>::find_minimum_number_of_trials(k, p, y);
        n = num_trials - k;
    } catch (const std::domain_error& e) {
        sf_error("nbdtrin", SF_ERROR_DOMAIN, NULL);
        n = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("nbdtrin", SF_ERROR_OVERFLOW, NULL);
        n = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("nbdtrin", SF_ERROR_UNDERFLOW, NULL);
        n = 0;
    } catch (...) {
        sf_error("nbdtrin", SF_ERROR_OTHER, NULL);
        n = NAN;
    }
    if (n < 0) {
        n = NAN;
    }
    return n;
}

float
nbinom_invn_float(float k, float y, float p)
{
    return nbinom_invn_wrap(k, y, p);
}

double
nbinom_invn_double(double k, double y, double p)
{
    return nbinom_invn_wrap(k, y, p);
}

template<typename Real>
Real
hypergeom_pmf_wrap(const Real k, const Real n, const Real N, const Real M)
{
    if (std::isfinite(k)) {
        return boost::math::pdf(
            boost::math::hypergeometric_distribution<Real, StatsPolicy>(n, N, M), k);
    }
    return NAN; // inf or -inf returns NAN
}

float
hypergeom_pmf_float(float k, float n, float N, float M)
{
    return hypergeom_pmf_wrap(k, n, N, M);
}

double
hypergeom_pmf_double(double k, double n, double N, double M)
{
    return hypergeom_pmf_wrap(k, n, N, M);
}

template<typename Real>
Real
hypergeom_cdf_wrap(const Real k, const Real n, const Real N, const Real M)
{
    if (std::isfinite(k)) {
        return boost::math::cdf(
            boost::math::hypergeometric_distribution<Real, StatsPolicy>(n, N, M), k);
    }
    // -inf => 0, inf => 1
    return 1 - std::signbit(k);
}

float
hypergeom_cdf_float(float k, float n, float N, float M)
{
    return hypergeom_cdf_wrap(k, n, N, M);
}

double
hypergeom_cdf_double(double k, double n, double N, double M)
{
    return hypergeom_cdf_wrap(k, n, N, M);
}

template<typename Real>
Real
hypergeom_sf_wrap(const Real k, const Real n, const Real N, const Real M)
{
    return boost::math::cdf(boost::math::complement(
        boost::math::hypergeometric_distribution<Real, StatsPolicy>(n, N, M), k));
}

float
hypergeom_sf_float(float k, float n, float N, float M)
{
    return hypergeom_sf_wrap(k, n, N, M);
}

double
hypergeom_sf_double(double k, double n, double N, double M)
{
    return hypergeom_sf_wrap(k, n, N, M);
}

float
hypergeom_mean_float(float n, float N, float M)
{
    return boost::math::mean(boost::math::hypergeometric_distribution<float, StatsPolicy>(n, N, M));
}

double
hypergeom_mean_double(double n, double N, double M)
{
    return boost::math::mean(boost::math::hypergeometric_distribution<double, StatsPolicy>(n, N, M));
}

float
hypergeom_variance_float(float n, float N, float M)
{
    return boost::math::variance(boost::math::hypergeometric_distribution<float, StatsPolicy>(n, N, M));
}

double
hypergeom_variance_double(double n, double N, double M)
{
    return boost::math::variance(boost::math::hypergeometric_distribution<double, StatsPolicy>(n, N, M));
}

float
hypergeom_skewness_float(float n, float N, float M)
{
    return boost::math::skewness(boost::math::hypergeometric_distribution<float, StatsPolicy>(n, N, M));
}

double
hypergeom_skewness_double(double n, double N, double M)
{
    return boost::math::skewness(boost::math::hypergeometric_distribution<double, StatsPolicy>(n, N, M));
}

template<typename Real>
Real
landau_pdf_wrap(const Real x, const Real loc, const Real scale)
{
    if (std::isfinite(x)) {
        return boost::math::pdf(
            boost::math::landau_distribution<Real, StatsPolicy>(loc, scale), x);
    }
    return NAN;
}

float
landau_pdf_float(float x, float loc, float scale)
{
    return landau_pdf_wrap(x, loc, scale);
}

double
landau_pdf_double(double x, double loc, double scale)
{
    return landau_pdf_wrap(x, loc, scale);
}

template<typename Real>
Real
landau_cdf_wrap(const Real x, const Real loc, const Real scale)
{
    if (std::isfinite(x)) {
        return boost::math::cdf(
            boost::math::landau_distribution<Real, StatsPolicy>(loc, scale), x);
    }
    return NAN;
}

float
landau_cdf_float(float x, float loc, float scale)
{
    return landau_cdf_wrap(x, loc, scale);
}

double
landau_cdf_double(double x, double loc, double scale)
{
    return landau_cdf_wrap(x, loc, scale);
}

template<typename Real>
Real
landau_sf_wrap(const Real x, const Real loc, const Real scale)
{
    if (std::isfinite(x)) {
        return boost::math::cdf(boost::math::complement(
            boost::math::landau_distribution<Real, StatsPolicy>(loc, scale), x));
    }
    return NAN;
}

float
landau_sf_float(float x, float loc, float scale)
{
    return landau_sf_wrap(x, loc, scale);
}

double
landau_sf_double(double x, double loc, double scale)
{
    return landau_sf_wrap(x, loc, scale);
}

template<typename Real>
Real
landau_ppf_wrap(const Real p, const Real loc, const Real scale)
{
    if (std::isfinite(p)) {
        return boost::math::quantile(
            boost::math::landau_distribution<Real, StatsPolicy>(loc, scale), p);
    }
    return NAN;
}

float
landau_ppf_float(float p, float loc, float scale)
{
    return landau_ppf_wrap(p, loc, scale);
}

double
landau_ppf_double(double p, double loc, double scale)
{
    return landau_ppf_wrap(p, loc, scale);
}

template<typename Real>
Real
landau_isf_wrap(const Real p, const Real loc, const Real scale)
{
    if (std::isfinite(p)) {
        return boost::math::quantile(boost::math::complement(
            boost::math::landau_distribution<Real, StatsPolicy>(loc, scale), p));
    }
    return NAN;
}

float
landau_isf_float(float p, float loc, float scale)
{
    return landau_isf_wrap(p, loc, scale);
}

double
landau_isf_double(double p, double loc, double scale)
{
    return landau_isf_wrap(p, loc, scale);
}


template<typename Real>
Real
f_cdf_wrap(const Real dfn, const Real dfd, const Real x)
{
    if (std::isnan(x) || std::isnan(dfn) || std::isnan(dfd)) {
        return NAN;
    }
    if ((dfn <= 0) || (dfd <= 0) || (x < 0)) {
        sf_error("fdtr", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    if (std::isinf(x)) {
        // inf => 1. We've already returned if x < 0, so this can only be +inf.
        return 1.0;
    }
    Real y;
    try {
        using namespace boost::math;
        y = cdf(fisher_f_distribution<Real, SpecialPolicy>(dfn, dfd), x);
    } catch (...) {
        /* Boost was unable to produce a result. */
        sf_error("fdtr", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    if ((y < 0) || (y > 1)) {
        sf_error("fdtr", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
f_cdf_float(float dfn, float dfd, float x)
{
    return f_cdf_wrap(dfn, dfd, x);
}

double
f_cdf_double(double dfn, double dfd, double x)
{
    return f_cdf_wrap(dfn, dfd, x);
}

template<typename Real>
Real
f_ppf_wrap(const Real dfn, const Real dfd, const Real x)
{
    if (std::isnan(x) || std::isnan(dfn) || std::isnan(dfd)) {
        return NAN;
    }
    if ((dfn <= 0) || (dfd <= 0) || (x < 0) || (x > 1)) {
        sf_error("fdtri", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    Real y;
    try {
        using namespace boost::math;
        y = quantile<Real, SpecialPolicy>(
                fisher_f_distribution<Real, SpecialPolicy>(dfn, dfd), x);
    } catch (const std::domain_error& e) {
        sf_error("fdtri", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("fdtri", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("fdtri", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (...) {
        sf_error("fdtri", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    if (y < 0) {
        sf_error("fdtri", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
f_ppf_float(float dfn, float dfd, float x)
{
    return f_ppf_wrap(dfn, dfd, x);
}

double
f_ppf_double(double dfn, double dfd, double x)
{
    return f_ppf_wrap(dfn, dfd, x);
}

// SciPy argument order: dfn, p, f
template<typename Real>
Real
f_find_dfd_wrap(const Real dfn, const Real p, const Real f)
{
    if (std::isnan(dfn) || std::isnan(p) || std::isnan(f)) {
        return NAN;
    }
    if (dfn <= 0 || p < 0 || p > 1 || f < 0) {
        sf_error("fdtridfd", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    Real y;
    try {
        y = boost::math::fisher_f_distribution<Real, SpecialPolicy>::find_v2(f, dfn, p);
    } catch (const std::domain_error& e) {
        sf_error("fdtridfd", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::underflow_error& e) {
        sf_error("fdtridfd", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (const std::overflow_error& e) {
        sf_error("fdtridfd", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (...) {
        sf_error("fdtridfd", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    if (y < 0) {
        sf_error("fdtridfd", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
f_find_dfd_float(float dfn, float p, float f)
{
    return f_find_dfd_wrap(dfn, p, f);
}

double
f_find_dfd_double(double dfn, double p, double f)
{
    return f_find_dfd_wrap(dfn, p, f);
}

template<typename Real>
Real
f_sf_wrap(const Real dfn, const Real dfd, const Real x)
{
    if (std::isnan(x) || std::isnan(dfn) || std::isnan(dfd)) {
        return NAN;
    }
    if ((dfn <= 0) || (dfd <= 0) || (x < 0)) {
        sf_error("fdtrc", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    if (std::isinf(x)) {
        // inf => 0. We've already returned if x < 0, so this can only be +inf.
        return 0.0;
    }
    Real y;
    try {
        using namespace boost::math;
        y = cdf(complement(fisher_f_distribution<Real, SpecialPolicy>(dfn, dfd), x));
    } catch (...) {
        sf_error("fdtrc", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    if ((y < 0) || (y > 1)) {
        sf_error("fdtrc", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
f_sf_float(float dfn, float dfd, float x)
{
    return f_sf_wrap(dfn, dfd, x);
}

double
f_sf_double(double dfn, double dfd, double x)
{
    return f_sf_wrap(dfn, dfd, x);
}

template<typename Real>
Real
chdtriv_wrap(const Real p, const Real x)
{
    if (std::isnan(p) || std::isnan(x)) {
        return NAN;
    }
    if ((x <= 0) || (p < 0) || (p > 1)) {
        sf_error("chdtriv", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    if (p == 1) {
        return 0.0;
    }
    Real y;
    try {
        y = 2 * boost::math::gamma_p_inva<Real>(0.5 * x, p, SpecialPolicy());
    } catch (const std::domain_error& e) {
        sf_error("chdtriv", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("chdtriv", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("chdtriv", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (...) {
        sf_error("chdtriv", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    // In theory, y should never be negative, but with an overabundance of caution
    // we check and return NAN if it happens.
    if (y < 0) {
        sf_error("chdtriv", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
chdtriv_float(float p, float x)
{
    return chdtriv_wrap(p, x);
}

double
chdtriv_double(double p, double x)
{
    return chdtriv_wrap(p, x);
}

template<typename Real>
Real
poisson_ppf_wrap(const Real p, const Real n)
{
    if (std::isnan(p) || std::isnan(n)) {
        return NAN;
    }
    // validate input
    if ((n < 0) || (p < 0) || (p > 1)) {
        sf_error("pdtrik", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    // cdflib returns nan for p == 1, so we do the same
    // for backwards compatibility
    if (p == 1) {
        return NAN;
    }
    // keep backwards compatible with cdflib which returns 0
    // for p==0 or n==0
    if ((p == 0) || (n == 0)) {
        return 0.0;
    }
    Real y;
    try {
        y = boost::math::gamma_q_inva<Real>(n, p, SpecialPolicy()) - 1;
    } catch (const std::domain_error&) {
        sf_error("pdtrik", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error&) {
        sf_error("pdtrik", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error&) {
        sf_error("pdtrik", SF_ERROR_UNDERFLOW, NULL);
        y = 0;
    } catch (...) {
        sf_error("pdtrik", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    // In the unlikely case that the computation becomes smaller
    // than -1, we return NAN. This should never happen.
    if (y < -1) {
        sf_error("pdtrik", SF_ERROR_NO_RESULT, NULL);
        return NAN;
    }
    // For small p, the direct formula yields values
    // between -1 and 0. 
    // For the Poisson distribution though, the bottom limit is 0,
    // so we return 0 in that case.
    if (y < 0) {
        return 0.0;
    }
    return y;
}

float
pdtrik_float(float p, float x)
{
    return poisson_ppf_wrap(p, x);
}

double
pdtrik_double(double p, double x)
{
    return poisson_ppf_wrap(p, x);
}

template<typename Real>
static inline
Real lgamma_p_wrap(Real a, Real z)
{
    if (std::isnan(a) || std::isnan(z)) {
        return NAN;
    }
    if (a <= 0 || z < 0) {
        sf_error("log_gammainc", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    if (std::isinf(a) && std::isinf(z)) {
        /* Indeterminate: limit depends on the path to (inf, inf). */
        return NAN;
    }
    if (z == 0) {
        /* P(a, 0) = 0, log(0) = -inf */
        sf_error("log_gammainc", SF_ERROR_OVERFLOW, NULL);
        return -INFINITY;
    }
    if (std::isinf(z)) {
        /* P(a, inf) = 1, log(1) = 0 */
        return 0.0;
    }
    if (std::isinf(a)) {
        /* P(inf, z) = 0 for finite z >= 0, log(0) = -inf */
        sf_error("log_gammainc", SF_ERROR_OVERFLOW, NULL);
        return -INFINITY;
    }
    Real y;
    try {
        y = boost::math::lgamma_p(a, z, SpecialPolicy());
    } catch (const std::domain_error& e) {
        sf_error("log_gammainc", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::underflow_error& e) {
        sf_error("log_gammainc", SF_ERROR_UNDERFLOW, NULL);
        y = -INFINITY;
    } catch (...) {
        sf_error("log_gammainc", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    if (y > 0) {
        sf_error("log_gammainc", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
lgamma_p_float(float a, float z)
{
    return lgamma_p_wrap(a, z);
}

double
lgamma_p_double(double a, double z)
{
    return lgamma_p_wrap(a, z);
}

template<typename Real>
static inline
Real lgamma_q_wrap(Real a, Real z)
{
    if (std::isnan(a) || std::isnan(z)) {
        return NAN;
    }
    if (a <= 0 || z < 0) {
        sf_error("log_gammaincc", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    if (std::isinf(a) && std::isinf(z)) {
        return NAN;
    }
    if (z == 0) {
        /* Q(a, 0) = 1, log(1) = 0 */
        return 0.0;
    }
    if (std::isinf(z)) {
        /* Q(a, inf) = 0, log(0) = -inf */
        sf_error("log_gammaincc", SF_ERROR_OVERFLOW, NULL);
        return -INFINITY;
    }
    if (std::isinf(a)) {
        /* Q(inf, z) = 1 for finite z >= 0, log(1) = 0 */
        return 0.0;
    }
    Real y;
    try {
        y = boost::math::lgamma_q(a, z, SpecialPolicy());
    } catch (const std::domain_error& e) {
        sf_error("log_gammaincc", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::underflow_error& e) {
        sf_error("log_gammaincc", SF_ERROR_UNDERFLOW, NULL);
        y = -INFINITY;
    } catch (...) {
        sf_error("log_gammaincc", SF_ERROR_OTHER, NULL);
        y = NAN;
    }
    if (y > 0) {
        sf_error("log_gammaincc", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

float
lgamma_q_float(float a, float z)
{
    return lgamma_q_wrap(a, z);
}

double
lgamma_q_double(double a, double z)
{
    return lgamma_q_wrap(a, z);
}

template<typename Real>
static inline
Real stdtridf_wrap(Real p, Real t)
{
    if (std::isnan(p) || std::isnan(t)) {
        return NAN;
    }
    if (p < 0 || p > 1) {
        sf_error("stdtridf", SF_ERROR_DOMAIN, NULL);
        return NAN;
    }
    Real y;
    try {
        y = boost::math::students_t_distribution<Real, SpecialPolicy>::find_degrees_of_freedom(t, p);
    }
    catch (const std::domain_error& e) {
        sf_error("stdtridf", SF_ERROR_DOMAIN, NULL);
        y = NAN;
    } catch (const std::overflow_error& e) {
        sf_error("stdtridf", SF_ERROR_OVERFLOW, NULL);
        y = INFINITY;
    } catch (const std::underflow_error& e) {
        sf_error("stdtridf", SF_ERROR_UNDERFLOW, NULL);
        y = std::numeric_limits<Real>::min(); 
    } catch (...) {
        /* Boost was unable to produce a result. */
        sf_error("stdtridf", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    if (y <= 0) {
        sf_error("stdtridf", SF_ERROR_NO_RESULT, NULL);
        y = NAN;
    }
    return y;
}

double
stdtridf_double(double p, double t)
{
    return stdtridf_wrap(p, t);
}

float
stdtridf_float(float p, float t)
{
    return stdtridf_wrap(p, t);
}

#endif
