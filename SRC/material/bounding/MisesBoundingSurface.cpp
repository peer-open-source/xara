//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2025, OpenSees/Xara Developers
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
// J2 bounding-surface plasticity with Prager's translation rule
//
// Details and references are provided in the header file MisesBoundingSurface.h.
// Equation and Box numbers refer to Montans and Borja (2002).
//
//===----------------------------------------------------------------------===//
//
// Written: Claudio M. Perez
//
#include "MisesBoundingSurface.h"
#include <VectorND.h>
#include <Voigt.hpp>
#include <MatrixND.h>
#include <Logging.h>
#include <cmath>
#include <limits>
#include <cstring>
#include <algorithm>

using namespace OpenSees;

static const double EPS_DBL = std::numeric_limits<double>::epsilon();
static const double INF_DBL = std::numeric_limits<double>::infinity();
// Tolerance on the dimensionless radius p
static constexpr double P_TOL  = 1.0e-12;


MisesBoundingSurface::MisesBoundingSurface(int tag,
                     double E_, double nu_,
                     double R, double r,
                     double Hy,
                     CurveType curve,
                     double h, double m, double H0,
                     double density,
                     double tol,
                     int MaxIter)
: NDMaterial(tag, 0),
  E(E_), nu(nu_),
  R_(R), r_(r),
  density_(density),
  newton_tolerance(tol), MaxIter_(MaxIter),
  retInitialTangent(Ce), retTangent(C),
  retStress(pres.sig), retStrain(eps)
{
  G = E/2./(1. +    nu);
  K = E/3./(1. - 2.*nu);

  pe_     = r_/R_;
  Hy_inv_ = (Hy > 0.0 && std::isfinite(Hy)) ? 1.0/Hy : 0.0;

  hard_.curve = curve;
  hard_.h  = h;
  hard_.m  = m;
  hard_.H0 = H0;

  this->revertToStart();
  this->commitState();
}

MisesBoundingSurface::~MisesBoundingSurface() = default;


//
// Hardening curve: compliance Cb = 1/H_b(p) and its derivative Cp = 1/H_p(p)
//
int
MisesBoundingSurface::hardening(double p, double& Cb, double& Cp) const
{
  Cb = 0.0;
  Cp = 0.0;

  switch (hard_.curve) {

  case CurveType::Exponential: {
    // H_b(p) = h x^m + H0,   x = 1/pt - 1,   pt = (p - pe)/(1 - pe)       (74a), (83)
    //
    // Cb = 1/H_b
    // Cp = -H_b'/H_b^2 = kappa h m x^(m-1) / (pt^2 H_b^2),   kappa = 1/(1 - pe)
    //
    // For H0 = 0, Cp is 1/H_p with H_p of (74b) times (1 - pe), so that (73)
    // holds exactly.
    const double h  = hard_.h;
    const double m  = hard_.m;
    const double H0 = hard_.H0;
    const double kappa = 1.0/(1.0 - pe_);
    const double pt = (p - pe_)*kappa;

    if (pt <= 0.0) {
      // p -> pe: Cb -> 0; Cp -> 0 (m > 1), kappa/h (m = 1), infinite (m < 1)
      Cb = 0.0;
      Cp = (m > 1.0) ? 0.0 : ((m == 1.0) ? kappa/h : INF_DBL);
      return 0;
    }

    if (pt >= 1.0) {
      // p -> 1: Cb -> 1/H0; Cp -> 0 (m > 1), kappa h/H0^2 (m = 1), infinite (m < 1)
      if (H0 <= 0.0) {
        Cb = INF_DBL;
        Cp = INF_DBL;
        return -1;
      }
      Cb = 1.0/H0;
      Cp = (m > 1.0) ? 0.0 : ((m == 1.0) ? kappa*h/(H0*H0) : INF_DBL);
      return 0;
    }

    const double x   = (1.0 - pt)/pt;
    const double xm1 = std::pow(x, m - 1.0);
    const double Hb  = h*xm1*x + H0;

    Cb = 1.0/Hb;
    Cp = kappa*h*m*xm1/(pt*pt*Hb*Hb);
    return std::isfinite(Cb) ? 0 : -1;
  }

  }
  return -1;
}


//
// Box III: homology (sig0, b) of the hardening surface with normalized radius p
//
void
MisesBoundingSurface::homology(const State& s, double p,
                               VectorND<9>& sig0, VectorND<9>& b) const
{
  if (p >= 1.0) {
    sig0 = s.beta;
    b.zero();
    return;
  }
  if (p < pe_)
    p = pe_;

  // Walk the list (1, beta), (p^i, alpha^i), (p_b, alpha_b), (pe, alpha) of
  // decreasing radius and find the pair (hi, lo) with p_hi > p >= p_lo.
  const VectorND<9>* a_hi = &s.beta;
  const VectorND<9>* a_lo = nullptr;
  double p_hi = 1.0;
  double p_lo = 0.0;

  auto take = [&](const VectorND<9>& a, double pl) -> bool {
    if (pl >= p_hi)        // degenerate entry, skip
      return false;
    if (p >= pl) {
      a_lo = &a;
      p_lo = pl;
      return true;
    }
    a_hi = &a;
    p_hi = pl;
    return false;
  };

  bool found = false;
  if constexpr (MaxMemorySurfaces > 0) {
    for (int i=0; i<s.nmem && !found; i++)
      found = take(s.mem_a[i], s.mem_p[i]);
  }
  if (!found)
    found = take(s.alpha_b, s.p_b);
  if (!found)
    found = take(s.alpha, pe_);

  if (!found) {
    // Not reachable for pe < 1; concentric fallback
    sig0 = *a_hi;
    b.zero();
    return;
  }

  // (86), (87):  b = (alpha^i - alpha^{i+1})/(p^i - p^{i+1}),  sig0 = alpha^{i+1} - p^{i+1} b
  b = (*a_hi - *a_lo)*(1.0/(p_hi - p_lo));
  sig0 = *a_lo - b*p_lo;
}


//
// Box I "need for new homology" and Box II "save"
//
void
MisesBoundingSurface::reversal(State& s, const VectorND<9>& mhat_n) const
{
  if constexpr (MaxMemorySurfaces == 0) {
    // No reversal history: the bounding surface itself is placed at the
    // virtual position beta = sigma_0 - R m^, sigma_0 = alpha + r m^ (Section 2.2)
    s.beta = s.alpha + mhat_n*(r_ - R_);
  }
  else {
    // The last hardened surface becomes a memory surface. Nothing has to be
    // stored when it coincides with the yield surface (nothing hardened since
    // the last reversal) or with the bounding surface (already stored).
    if (s.p_b > pe_ + P_TOL && s.p_b < 1.0 - P_TOL) {

      if (s.nmem == MaxMemorySurfaces) {
        // Eliminate the surface closest to its neighbours, Eq. (133)
        int    istar = 0;
        double dmin  = INF_DBL;
        for (int i=0; i<s.nmem; i++) {
          const double pprev = (i == 0)        ? 1.0   : s.mem_p[i-1];
          const double pnext = (i == s.nmem-1) ? s.p_b : s.mem_p[i+1];
          const double di = std::hypot(s.mem_p[i] - pprev, s.mem_p[i] - pnext);
          if (di < dmin) {
            dmin  = di;
            istar = i;
          }
        }
        for (int i=istar; i<s.nmem-1; i++) {
          s.mem_p[i] = s.mem_p[i+1];
          s.mem_a[i] = s.mem_a[i+1];
        }
        s.nmem--;
      }

      s.mem_p[s.nmem] = s.p_b;
      s.mem_a[s.nmem] = s.alpha_b;
      s.nmem++;
    }
  }

  // The yield surface is now the last hardened surface
  s.p_b     = pe_;
  s.alpha_b = s.alpha;
}


//
// Box I: residual Error(p) and its derivative for a trial p_{n+1}
//
int
MisesBoundingSurface::evaluate(const State& s, const Step& st, double p, Iterate& it) const
{
  const double R  = R_;
  const double pe = pe_;
  const VectorND<9>& nhat = st.nhat;
  const double c_el = 1.0/(2.0*G) + Hy_inv_;

  it.p    = p;
  it.pbar = std::min(p, 1.0);
  const bool moving = (p < 1.0);  // nodes of the last segment depend on p

  // Smallest surface that does not harden during the step, (57)
  VectorND<9> sig0;
  this->homology(s, p, sig0, it.bvec);
  it.alpha_b = sig0 + it.bvec*p;

  // Consistency parameter from the tangency condition (65)-(68)
  const VectorND<9> d = s.alpha - it.alpha_b;
  const double bbar = nhat.dot(d);
  const double cbar = d.dot(d) - (p - pe)*(p - pe)*R*R;
  double disc = bbar*bbar - cbar;
  if (disc < 0.0)
    disc = 0.0;
  it.dlam = -bbar + std::sqrt(disc);
  if (it.dlam < 0.0)
    it.dlam = 0.0;

  // Updated yield surface and contact direction, (66), (56)
  it.alpha = s.alpha + nhat*it.dlam;
  it.m     = it.alpha - it.alpha_b;
  it.mnorm = it.m.norm();

  if (it.mnorm <= P_TOL*R) {
    // p == pe: the yield surface is the last hardened surface, nothing is engaged
    it.mhat   = nhat;
    it.Cmn    = 1.0;
    it.bsc    = it.dlam + bbar;
    it.asc    = (p - pe)*R*R + it.m.dot(it.bvec);
    it.Cs1    = 0.0;
    it.ab.zero();
    it.dgam_b = 0.0;
    it.error  = (st.ntr - r_)/(2.0*G) - c_el*it.dlam;
    it.derror = -INF_DBL;
    it.Xi     = 0.0;
    it.phi_b  = 0.0;
    it.zeta2_inv = c_el;
    return 0;
  }

  it.mhat = it.m*(1.0/it.mnorm);
  it.Cmn  = it.mhat.dot(nhat);
  if (it.Cmn < 0.0)
    it.Cmn = 0.0;
  it.bsc = it.dlam + bbar;                        // (92), = m:n^
  it.asc = (p - pe)*R*R + it.m.dot(it.bvec);      // (91)



  //
  // Integration over the hardening surfaces
  //
  // On each homology piece Delta alpha_p = u + p v, (62), so that
  //
  //   int Delta alpha_p / H_p dp = u M0 + v M1,   M0 = int dp/H_p,  M1 = int p dp/H_p
  //
  // with M0 = [1/H_b] exact and M1 = [p/H_b] - int 1/H_b dp (composite Simpson).
  //
  // Segments: [pe, p_b] (surfaces in contact at step n), then between the
  // memory surfaces crossed during the step, then [p^s, pbar] whose Simpson
  // nodes move with p (Box IV)
  double      Cs1 = 0.0;
  VectorND<9> ab{};
#if 1
  bool last;
  double dCmt;
  int istatus = this->integrate_hardening(Cs1,ab,last,dCmt,  st,s,it,pe,moving);
  if (istatus == -2) {
    it.Cs1    = INF_DBL;
    it.dgam_b = INF_DBL;
    it.error  = -INF_DBL;
    it.derror = -INF_DBL;
    return -1;
  }

#else
  const VectorND<9> dmhat = it.mhat - st.mhat_n;  // m^_{n+1} - m^_n

  struct Segment {
    double pa, pc;
    bool   contact;    // [pe, p_b]
    bool   moving;
  };
  Segment segs[MaxMemorySurfaces + 2];
  int nseg = 0;
  if (s.p_b > pe + P_TOL)
    segs[nseg++] = Segment{pe, s.p_b, true, false};
  double ps = s.p_b;
  if constexpr (MaxMemorySurfaces > 0) {
    for (int i=s.nmem-1; i>=0; i--) {
      if (s.mem_p[i] < it.pbar - P_TOL) {
        segs[nseg++] = Segment{ps, s.mem_p[i], false, false};
        ps = s.mem_p[i];
      }
      else
        break;
    }
  }
  const bool last = (it.pbar > ps + P_TOL);
  if (last)
    segs[nseg++] = Segment{ps, it.pbar, false, moving};

  constexpr int NI = 2*SimpsonN;                  // intervals per segment
  double      delta1 = 0.0;                       // quadrature defect, moving segment
  double      Cmt    = 0.0;                       // m^:t, (98), moving segment
  VectorND<9> u, v, s0, b;

  for (int k=0; k<nseg; k++) {
    const Segment& sg = segs[k];
    const double len = sg.pc - sg.pa;
    const double h   = len/NI;

    // Composite Simpson of 1/H_b over the segment, and of xi dp_q/dp 1/H_p
    double S = 0.0, Sx = 0.0;
    double Cb_a = 0.0, Cb_c = 0.0;
    for (int q=0; q<=NI; q++) {
      const double pq = (q == NI) ? sg.pc : sg.pa + q*h;
      const double wq = (q == 0 || q == NI) ? 1.0 : ((q & 1) ? 4.0 : 2.0);
      double Cb, Cp;
      if (this->hardening(pq, Cb, Cp) != 0) {
        // infinite compliance: this p is beyond the admissible range
        it.Cs1    = INF_DBL;
        it.dgam_b = INF_DBL;
        it.error  = -INF_DBL;
        it.derror = -INF_DBL;
        return -1;
      }
      S += wq*Cb;
      if (sg.moving && q > 0)
        Sx += wq*(double(q)/NI)*Cp;
      if (q == 0)  Cb_a = Cb;
      if (q == NI) Cb_c = Cb;
    }
    S  *= h/3.0;
    Sx *= h/3.0;

    const double M0 = Cb_c - Cb_a;
    const double M1 = sg.pc*Cb_c - sg.pa*Cb_a - S;

    if (sg.contact) {
      // (62a): Delta alpha_p = Delta lambda n^ - (p - pe) R (m^_{n+1} - m^_n)
      u = nhat*it.dlam + dmhat*(pe*R);
      v = dmhat*(-R);
    }
    else {
      // (62b): new position (55) minus old position (58)
      this->homology(s, 0.5*(sg.pa + sg.pc), s0, b);
      u = it.alpha - s0 + it.mhat*(pe*R);
      v = (it.mhat*R + b)*(-1.0);
      if (sg.moving) {
        Cmt    = 1.0 + it.mhat.dot(b)/R;
        delta1 = Cb_c - S/len - Sx;
      }
    }

    Cs1 += M0;
    ab.addVector(1.0, u, M0);
    ab.addVector(1.0, v, M1);
  }
  double dCmt = Cmt*delta1;
#endif

  it.Cs1 = Cs1;
  it.ab  = ab;

  //
  // Residual, (69), (71), (72)
  //
  const double mab = it.mhat.dot(ab);
  it.dgam_b = it.Cmn*mab;
  it.error  = (st.ntr - r_)/(2.0*G) - c_el*it.dlam - it.dgam_b;

  //
  // Derivatives: Delta gamma_b = Delta gamma_b(Delta lambda, p, n^)
  //   Xi    = partial wrt Delta lambda     (bracket of (126))
  //   phi_b = partial wrt p                (127)
  //
  const double CnPn = 1.0 - it.Cmn*it.Cmn;                  // (122h)
  const double nab  = nhat.dot(ab);
  const double mb   = it.mhat.dot(it.bvec);
  const double nb   = nhat.dot(it.bvec);
  const double CnPb = nb - it.Cmn*mb;                       // (122i)
  const double bab  = it.bvec.dot(ab);
  const double im   = 1.0/it.mnorm;

  it.Xi = im*(CnPn*mab + it.Cmn*(nab - it.Cmn*mab)) + it.Cmn*it.Cmn*Cs1;

  double phi = -im*(CnPb*mab + it.Cmn*(bab - mb*mab));
  if (moving && last)
    phi -= R*it.Cmn*dCmt;
  it.phi_b = phi;

  // (126), and dError/dp = -(2 zeta)^-1 dlambda/dp with dlambda/dp = a/b, (90)
  it.zeta2_inv = c_el + it.Xi;
  if (std::fabs(it.asc) > EPS_DBL*R*R)
    it.zeta2_inv += phi*it.bsc/it.asc;

  if (it.bsc > EPS_DBL*R)
    it.derror = -(it.asc/it.bsc)*(c_el + it.Xi) - phi;
  else
    it.derror = -INF_DBL;

  return 0;
}


int
MisesBoundingSurface::integrate_hardening(double& Cs1, VectorND<9>& ab,
                                          bool& last,
                                          double& dCmt,
                                          const Step& st,
                                          const State& s, 
                                          const Iterate& it,
                                          double pe, bool moving) const
{
  Cs1 = 0.0;
  ab.zero();
  dCmt = 0.0;

  const double R  = R_;
  const VectorND<9>& nhat = st.nhat;
  const VectorND<9> dmhat = it.mhat - st.mhat_n; // m^_{n+1} - m^_n

  struct Segment {
    double pa, pc;
    bool   contact;    // [pe, p_b]
    bool   moving;
  };
  Segment segs[MaxMemorySurfaces + 2];
  int nseg = 0;
  if (s.p_b > pe + P_TOL)
    segs[nseg++] = Segment{pe, s.p_b, true, false};

  double ps = s.p_b;
  if constexpr (MaxMemorySurfaces > 0) {
    for (int i=s.nmem-1; i>=0; i--) {
      if (s.mem_p[i] < it.pbar - P_TOL) {
        segs[nseg++] = Segment{ps, s.mem_p[i], false, false};
        ps = s.mem_p[i];
      }
      else
        break;
    }
  }
  last = (it.pbar > ps + P_TOL);
  if (last)
    segs[nseg++] = Segment{ps, it.pbar, false, moving};

  constexpr int NI = 2*SimpsonN;                  // intervals per segment
  double      delta1 = 0.0;                       // quadrature defect, moving segment
  double      Cmt    = 0.0;                       // m^:t, (98), moving segment
  VectorND<9> u, v, s0, b;

  for (int k=0; k<nseg; k++) {
    const Segment& sg = segs[k];
    const double len = sg.pc - sg.pa;
    const double h   = len/NI;

    // Composite Simpson of 1/H_b over the segment, and of xi dp_q/dp 1/H_p
    double S = 0.0, Sx = 0.0;
    double Cb_a = 0.0, Cb_c = 0.0;
    for (int q=0; q<=NI; q++) {
      const double pq = (q == NI) ? sg.pc : sg.pa + q*h;
      const double wq = (q == 0 || q == NI) ? 1.0 : ((q & 1) ? 4.0 : 2.0);
      double Cb, Cp;
      if (this->hardening(pq, Cb, Cp) != 0) {
        // infinite compliance: this p is beyond the admissible range
        return -2;
      }
      S += wq*Cb;
      if (sg.moving && q > 0)
        Sx += wq*(double(q)/NI)*Cp;
      if (q == 0)  Cb_a = Cb;
      if (q == NI) Cb_c = Cb;
    }
    S  *= h/3.0;
    Sx *= h/3.0;

    const double M0 = Cb_c - Cb_a;
    const double M1 = sg.pc*Cb_c - sg.pa*Cb_a - S;

    if (sg.contact) {
      // (62a): Delta alpha_p = Delta lambda n^ - (p - pe) R (m^_{n+1} - m^_n)
      u = nhat*it.dlam + dmhat*(pe*R);
      v = dmhat*(-R);
    }
    else {
      // (62b): new position (55) minus old position (58)
      this->homology(s, 0.5*(sg.pa + sg.pc), s0, b);
      u = it.alpha - s0 + it.mhat*(pe*R);
      v = (it.mhat*R + b)*(-1.0);
      if (sg.moving) {
        Cmt    = 1.0 + it.mhat.dot(b)/R;
        delta1 = Cb_c - S/len - Sx;
      }
    }

    Cs1 += M0;
    ab.addVector(1.0, u, M0);
    ab.addVector(1.0, v, M1);
  }

  dCmt = Cmt*delta1;
  return 0;
}

//
// Scalar solve for p_{n+1}: bracketing followed by safeguarded Newton
//
int
MisesBoundingSurface::solve(const State& s, const Step& st, Iterate& it) const
{
  const double E0 = (st.ntr - r_)/(2.0*G);   // Error at p = p_b (Delta lambda = 0), positive
  const double gtol = std::max(newton_tolerance*R_/(2.0*G),
                               256.0*EPS_DBL*std::max(E0, R_/(2.0*G)));

  // With H0 = 0 the compliance is singular at p = 1 and the solution is p < 1
  const double p_cap = (hard_.H0 > 0.0) ? s.p_b + 1.0e3 : 1.0 - 1.0e-12;

  double p_lo = s.p_b;
  double E_lo = E0;
  double p_hi = p_lo;
  double E_hi = E0;

  // Bracket: in proportional loading p_{n+1} - p_n <= Delta lambda / R <= (ntr - r)/R
  double dp = std::max((st.ntr - r_)/R_, 1.0e-6*(1.0 - pe_));
  bool bracketed = false;
  for (int k=0; k<64; k++) {
    p_hi = std::min(p_lo + dp, p_cap);
    const int status = this->evaluate(s, st, p_hi, it);
    E_hi = it.error;
    if (status == 0 && std::fabs(E_hi) <= gtol)
      return 0;
    if (status != 0 || !(E_hi > 0.0)) {
      bracketed = true;
      break;
    }
    if (p_hi >= p_cap)
      break;
    p_lo = p_hi;
    E_lo = E_hi;
    dp  *= 2.0;
  }
  if (!bracketed)
    return -1;

  // Newton within the bracket, bisection when the step leaves it (Section 6.3)
  double p = 0.5*(p_lo + p_hi);
  if (std::isfinite(E_hi) && E_lo > E_hi) {
    const double pf = p_lo + (p_hi - p_lo)*E_lo/(E_lo - E_hi);
    if (pf > p_lo && pf < p_hi)
      p = pf;
  }

  for (int iter=0; iter<MaxIter_; iter++) {
    const int status = this->evaluate(s, st, p, it);
    const double Ep = it.error;

    if (status == 0 && std::fabs(Ep) <= gtol)
      return 0;

    if (status != 0 || !(Ep > 0.0)) {
      p_hi = p;
      E_hi = Ep;
    }
    else {
      p_lo = p;
      E_lo = Ep;
    }

    double pn = p;
    if (status == 0 && std::isfinite(it.derror) && it.derror != 0.0)
      pn = p - Ep/it.derror;
    if (!(pn > p_lo && pn < p_hi))
      pn = 0.5*(p_lo + p_hi);

    if (p_hi - p_lo <= 4.0*EPS_DBL*std::max(1.0, p_hi)) {
      // bracket exhausted; accept if the residual is reasonable
      this->evaluate(s, st, pn, it);
      return (std::fabs(it.error) <= 1.0e3*gtol) ? 0 : -1;
    }
    p = pn;
  }

  return -1;
}


//
// Core state determination
//
int
MisesBoundingSurface::updateState(const VectorND<6> &eps)
{
  const double R  = R_;
  const double pe = pe_;

  // Deviatoric strain
  const VectorND<6> eps_dev = Voigt::Dev(eps);
  const double      eps_vol = Voigt::Trace(eps);

  // Trial deviatoric stress s_tr = 2G * (eps_dev - eps_p_d)
  const VectorND<6> eps_p_d = Voigt::Dev(past.eps_p);
  VectorND<9> s_tr{};
  s_tr.addVector(0.0, Voigt::ExpandVector(eps_dev),  2.0*G);
  s_tr.addVector(1.0, Voigt::ExpandVector(eps_p_d), -2.0*G);

  // Trial normal (50)
  const VectorND<9> n_tr = s_tr - past.alpha;
  const double ntr = n_tr.norm();
  const double f_tr = ntr - r_;

  double g_tol, f_tol;
  this->scale_tolerance(ntr, g_tol, f_tol);

  // Elastic admissible?
  if (f_tr <= f_tol) {
    pres = past;
    pres.sig = Voigt::ReduceVector(s_tr);
    Voigt::AddVol(pres.sig, K*eps_vol);
    pres.eps = eps;

    // Elastic tangent
    C.zero();
    Voigt::AddVol(C,     K);
    Voigt::AddDev(C, 2.0*G);
    return 0;
  }

  //
  // Plastic step (Box I)
  //
  pres = past;

  Step st;
  st.nhat = n_tr*(1.0/ntr);
  st.ntr  = ntr;

  // Contact direction m^_n between the yield surface and the last hardened surface (60)
  bool check_reversal = true;
  {
    const VectorND<9> m_n = past.alpha - past.alpha_b;
    const double mn = m_n.norm();
    if (mn > P_TOL*R) {
      st.mhat_n = m_n*(1.0/mn);
    }
    else {
      // The yield surface is the last hardened surface (p_b = pe). The contact
      // point is the unloading stress of the current homology; the contact
      // direction points away from it (into the nested surfaces).
      VectorND<9> sig0, b;
      this->homology(past, pe, sig0, b);
      const VectorND<9> dd = past.alpha - sig0;
      const double dn = dd.norm();
      if (dn > P_TOL*R) {
        st.mhat_n = dd*(1.0/dn);
      }
      else {
        // concentric (virgin) configuration: no contact direction
        st.mhat_n.zero();
        check_reversal = false;
      }
    }
  }

  // Need for a new homology?
  if (check_reversal && st.nhat.dot(st.mhat_n) < 0.0)
    this->reversal(pres, st.mhat_n);

  // Solve the consistency condition for p_{n+1}
  Iterate it;
  if (this->solve(pres, st, it) != 0) {
    // Keep the committed response
    pres = past;
    pres.eps = eps;
    C = Ce;
    return -1;
  }

  //
  // Plastic updates at converged p_{n+1} (Box VII)
  //
  const VectorND<9>& nhat = st.nhat;
  const double dlam = it.dlam;
  const double dgam = (ntr - dlam - r_)/(2.0*G);           // (71)

  // eps_p += dgam * n  (double the shear components for engineering strain)
  const VectorND<6> n6 = Voigt::ReduceVector(nhat);
  VectorND<6> deps_p_Iinv = n6;
  for (int i=3;i<6;i++)
    deps_p_Iinv[i] *= 2.0;
  pres.eps_p = past.eps_p;
  pres.eps_p.addVector(1.0, deps_p_Iinv, dgam);

  // Yield surface
  pres.alpha = it.alpha;

  // Stress: s = alpha + r n,  sigma = s + K eps_v I          (105)
  {
    const VectorND<9> s9 = it.alpha + nhat*r_;
    pres.sig = Voigt::ReduceVector(s9);
    Voigt::AddVol(pres.sig, K*eps_vol);
  }
  pres.eps = eps;

  // Hardening surfaces
  if (it.p > 1.0) {
    // The bounding surface is dragged along: beta = alpha + (pe - 1) R m^
    pres.beta = it.alpha + it.mhat*((pe - 1.0)*R);
    pres.nmem = 0;
    pres.p_b  = 1.0;
    pres.alpha_b = pres.beta;
  }
  else {
    // Remove the memory surfaces that were crossed (Box II "remove")
    if constexpr (MaxMemorySurfaces > 0) {
      while (pres.nmem > 0 && pres.mem_p[pres.nmem-1] <= it.p)
        pres.nmem--;
    }
    pres.p_b     = it.p;
    pres.alpha_b = it.alpha_b;
  }

  //
  // Algorithmic tangent (125)
  //
  //   C = K I(x)I + theta Idev + (2 zeta - theta) n(x)n + (4 mu zeta/|n_tr|) n(x)(P_n psi)
  //
  const double theta = 2.0*G*(r_ + dlam)/ntr;
  double zeta2 = (it.zeta2_inv > 0.0 && std::isfinite(it.zeta2_inv)) ? 1.0/it.zeta2_inv : 0.0;

  // psi, (121b) and (132)
  VectorND<9> psi{};
  if (zeta2 > 0.0 && it.mnorm > P_TOL*R) {
    const double mab = it.mhat.dot(it.ab);
    const double im  = 1.0/it.mnorm;
    // varphi = (m^:a_b) m^ + dlam [ (m^:a_b)/|m| P_m n^ + C_mn/|m| P_m a_b + C_mn C_s1 m^ ]
    VectorND<9> varphi = it.mhat*mab;
    varphi.addVector(1.0, nhat,    dlam*mab*im);
    varphi.addVector(1.0, it.mhat, -dlam*mab*im*it.Cmn);
    varphi.addVector(1.0, it.ab,   dlam*it.Cmn*im);
    varphi.addVector(1.0, it.mhat, -dlam*it.Cmn*im*mab);
    varphi.addVector(1.0, it.mhat, dlam*it.Cmn*it.Cs1);

    psi = varphi*(-1.0);
    if (std::fabs(it.asc) > EPS_DBL*R*R)
      psi.addVector(1.0, it.m, -it.phi_b*dlam/it.asc);

    // project: P_n psi = psi - (psi:n^) n^
    psi.addVector(1.0, nhat, -psi.dot(nhat));
  }

  C.zero();
  // 1. bulk term
  Voigt::AddVol(C, K);
  // 2. scaled contravariant deviatoric identity
  Voigt::AddDev(C, theta);
  // 3. n (x) n
  C.addTensorProduct(n6, n6, zeta2 - theta);
  // 4. non-symmetric coupling with the hardening surfaces
  if (zeta2 > 0.0) {
    const VectorND<6> psi6 = Voigt::ReduceVector(psi);
    C.addTensorProduct(n6, psi6, 2.0*G*zeta2/ntr);
  }

  return 0;
}


void
MisesBoundingSurface::scale_tolerance(double ntr, double& gtol, double& ftol) const noexcept
{
  const double yieldScale = std::max(1.0, std::max(ntr, r_));

  double round_tol = 256.0 * EPS_DBL * yieldScale;

  gtol = std::max(newton_tolerance, round_tol);
  ftol = std::max(1e-10*yieldScale, round_tol);
}

//
// NDMaterial API
//

int
MisesBoundingSurface::setTrialStrain(const Vector &v)
{
  for (int i=0;i<6;i++)
    eps[i] = v(i);
  return updateState(eps);
}

int
MisesBoundingSurface::setTrialStrainIncr(const Vector &dv)
{
  for (int i=0;i<6;i++)
    eps[i] += dv(i);
  return updateState(eps);
}


int
MisesBoundingSurface::commitState()
{
  past = pres;
  return 0;
}


int
MisesBoundingSurface::revertToLastCommit()
{
  pres = past;
  C = Ce;
  return 0;
}


int
MisesBoundingSurface::revertToStart()
{
  // Zero present/past
  eps.zero();

  pres.sig.zero();
  pres.eps.zero();
  pres.eps_p.zero();
  pres.alpha.zero();
  pres.beta.zero();
  pres.alpha_b.zero();
  pres.p_b  = pe_;
  pres.nmem = 0;
  if constexpr (MaxMemorySurfaces > 0) {
    for (int i=0; i<MaxMemorySurfaces; i++) {
      pres.mem_p[i] = 1.0;
      pres.mem_a[i].zero();
    }
  }

  past = pres;

  // Elastic stiffness
  Ce.zero();
  Voigt::AddVol(Ce,     K);
  Voigt::AddDev(Ce, 2.0*G);
  C = Ce;

  return 0;
}


const Matrix &
MisesBoundingSurface::getTangent()
{
  return retTangent;
}

const Matrix &
MisesBoundingSurface::getInitialTangent()
{
  return retInitialTangent;
}

const Vector &
MisesBoundingSurface::getStress()
{
  return retStress;
}

const Vector &
MisesBoundingSurface::getStrain()
{
  return retStrain;
}


NDMaterial *
MisesBoundingSurface::getCopy()
{
  const double Hy = (Hy_inv_ > 0.0) ? 1.0/Hy_inv_ : 0.0;
  auto *m = new MisesBoundingSurface(this->getTag(),
                                     E, nu,
                                     R_, r_, Hy,
                                     hard_.curve,
                                     hard_.h, hard_.m, hard_.H0,
                                     density_,
                                     newton_tolerance, MaxIter_);
  m->setDomain(*this);
  return m;
}


NDMaterial *
MisesBoundingSurface::getCopy(const char *type)
{
  if (type && std::strcmp(type, "ThreeDimensional") == 0)
    return this->getCopy();

  return NDMaterial::getCopy(type);
}


void
MisesBoundingSurface::Print(OPS_Stream &s, int flag)
{
  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << OPS_PRINT_JSON_MATE_INDENT << "{";
    s << "\"name\": " << this->getTag() << ", ";
    s << "\"type\": \"" << this->getClassType() << "\", ";
    s << "\"E\": " << E << ", ";
    s << "\"nu\": " << nu << ", ";
    s << "\"R\": " << R_ << ", ";
    s << "\"r\": " << r_ << ", ";
    s << "\"Hy\": " << ((Hy_inv_ > 0.0) ? 1.0/Hy_inv_ : 0.0) << ", ";
    s << "\"h\": " << hard_.h << ", ";
    s << "\"m\": " << hard_.m << ", ";
    s << "\"H0\": " << hard_.H0 << ", ";
    s << "\"memory\": " << MaxMemorySurfaces << ", ";
    s << "\"gtol\": " << newton_tolerance << ", ";
    s << "\"MaxIter\": " << MaxIter_ << ", ";
    s << "\"density\": " << density_;
    s << "}";
  }
  else {
    s << "MisesBoundingSurface tag: " << this->getTag()
      << " E: " << E << " nu: " << nu
      << " R: " << R_ << " r: " << r_
      << " h: " << hard_.h << " m: " << hard_.m << " H0: " << hard_.H0
      << " memory: " << MaxMemorySurfaces
      << " tol: " << newton_tolerance << " iters: " << MaxIter_
      << " rho: " << density_ << "\n";
  }
}
