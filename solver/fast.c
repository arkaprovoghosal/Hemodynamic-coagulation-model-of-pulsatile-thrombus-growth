/*
 * Fast subsystem of the reduced-order haemodynamic–coagulation model.
 *
 *  Haemodynamics : quasi-1D (A, Q), two-step Lax–Wendroff (Richtmyer) with an
 *                  exponential integrator for the lumen–clot resistance,
 *                  prescribed inlet pressure, three-element Windkessel outlet.
 *  Lumen core    : activated-platelet fraction a, factor Xa (e10), thrombin (e2);
 *                  advective form, MUSCL/minmod, axial dispersion, exchange with
 *                  the wall layer through a Leveque mass-transfer coefficient.
 *  Wall layer    : e10w, e2w, aw (fast) with near-wall advection; Va (e5w) and the
 *                  thrombus occupancy phi are slow and frozen here.
 *
 *  The function advances n steps of size dt and accumulates window averages of
 *  the slow sources and diagnostic time series.
 */
#include <math.h>
#include <string.h>

/* parameter indices */
enum {
 P_L, P_RHO, P_MU, P_BETA, P_A0, P_P0, P_KR, P_KAPPA, P_R1, P_R2, P_C, P_PV,
 P_PBAR, P_DP, P_TC, P_D, P_AIN, P_ZETA,
 P_H, P_LM, P_DE, P_DPL, P_KTF, P_M10, P_TF, P_XC, P_WX,
 P_K10IN, P_KTFPI, P_K2IN, P_KPRO, P_MPRO, P_KC, P_KTH, P_PHI0,
 P_M52, P_M510, P_S5, P_KPLA, P_E2S, P_KS, P_GC, P_NH, P_KD, P_KCAP,
 P_KG, P_T50, P_KE, P_TAUE, P_WSHAPE, P_FRICTIONLESS, P_NONREFL, P_PULSE_AMP, P_PULSE_T0, P_PULSE_W,
 P_NPAR
};

static double inlet_pressure(const double *p, double t) {
    if (p[P_WSHAPE] < 0.5) return p[P_PBAR];                       /* steady */
    if (p[P_WSHAPE] > 1.5) {                                         /* Gaussian pulse test */
        double z = (t - p[P_PULSE_T0]) / p[P_PULSE_W];
        return p[P_P0] + p[P_PULSE_AMP] * exp(-z * z);
    }
    /* physiological shape: systolic peak + dicrotic shoulder, unit range, zero mean */
    double tau = fmod(t / p[P_TC], 1.0);
    double s = exp(-pow((tau - 0.17) / 0.075, 2)) + 0.26 * exp(-pow((tau - 0.50) / 0.06, 2));
    /* mean and range of the shape, computed once */
    static int init = 0; static double smean, srange;
    if (!init) {
        double mx = -1e9, mn = 1e9, sm = 0; int K = 20000;
        for (int k = 0; k < K; k++) {
            double tt = (k + 0.5) / K;
            double v = exp(-pow((tt - 0.17) / 0.075, 2)) + 0.26 * exp(-pow((tt - 0.50) / 0.06, 2));
            sm += v / K; if (v > mx) mx = v; if (v < mn) mn = v;
        }
        smean = sm; srange = mx - mn; init = 1;
    }
    return p[P_PBAR] + p[P_DP] * (s - smean) / srange;
}

static inline double minmod(double a, double b) {
    if (a * b <= 0) return 0.0;
    return fabs(a) < fabs(b) ? a : b;
}
static inline double phi1(double z) { return z < 1e-8 ? 1.0 - 0.5 * z : -expm1(-z) / z; }
static inline double press(const double *p, double A) { return p[P_P0] + p[P_BETA] / p[P_A0] * (sqrt(A) - sqrt(p[P_A0])); }
static inline double cwave(const double *p, double A) { return sqrt(p[P_BETA] / (2 * p[P_RHO] * p[P_A0])) * pow(A, 0.25); }
static inline double flux2(const double *p, double A, double Q) { return Q * Q / A + p[P_BETA] / (3 * p[P_RHO] * p[P_A0]) * pow(A, 1.5); }

/* conductance pieces: lumen, clot */
static inline void conduct(const double *p, double A, double ph, double *Gl, double *Gc) {
    double f = 1.0 - ph; if (f < 1e-6) f = 1e-6;
    *Gl = (p[P_FRICTIONLESS] > 0.5) ? 1e30 : f * f * A * A / (p[P_KR] * p[P_MU]);
    *Gc = p[P_KAPPA] * ph * A / p[P_MU];
}
static inline double kres(const double *p, double A, double ph) {
    double Gl, Gc; conduct(p, A, ph, &Gl, &Gc); return A / (p[P_RHO] * (Gl + Gc));
}
static inline double kmass(double gam, double D, double lm) {
    return 0.807 * cbrt(fabs(gam) * D * D / lm) + D / lm;
}
static inline double interp3(const double *y, double x0, double dx, int i0, double x) {
    /* quadratic through nodes i0, i0+1, i0+2 */
    double s = (x - (x0 + i0 * dx)) / dx;
    return y[i0] * (s - 1) * (s - 2) / 2 - y[i0 + 1] * s * (s - 2) + y[i0 + 2] * s * (s - 1) / 2;
}

/*
 * arrays (length N+1): A Q a e10 e2 e10w e2w aw  (state, updated)
 *                      phi e5w chi (frozen inputs)
 *                      acc: S J5 tauw awm e2wm e10wm gam (accumulated sums, per node)
 * scal: [0]=t, [1]=pC
 * series (length n): Qout pin P0 PL Dv Dth E p34 p07
 * flags: [0]=update species (0/1)
 */
int advance(int N, int n, double dt, const double *p,
            double *A, double *Q, double *a, double *e10, double *e2,
            double *e10w, double *e2w, double *aw,
            const double *phi, const double *e5w, const double *chi,
            double *accS, double *accJ5, double *acctau, double *accaw, double *acce2w, double *acce10w, double *accgam,
            double *scal, double *sQout, double *spin, double *sP0, double *sPL, double *sDv, double *sDth, double *sE,
            double *sp34, double *sp07, double *spL, int species)
{
    static double Af[4096], Qf[4096], F2[4096], F2f[4096], An[4096], Qn[4096];
    static double gam[4096], tw[4096], ql[4096], u[4096], tmp[4096], sl[4096];
    double L = p[P_L], dx = L / N, rho = p[P_RHO];
    double t = scal[0], pC = scal[1];
    int i34 = (int)lround(0.75 * N), i07 = (int)lround(0.7 * N);
    for (int it = 0; it < n; it++) {
        /* ---------- haemodynamics: predictor at faces (h = dt/2) */
        for (int i = 0; i <= N; i++) F2[i] = flux2(p, A[i], Q[i]);
        for (int i = 0; i < N; i++) {
            double Ab = 0.5 * (A[i] + A[i + 1]), Qb = 0.5 * (Q[i] + Q[i + 1]), phb = 0.5 * (phi[i] + phi[i + 1]);
            Af[i] = Ab - 0.5 * dt / dx * (Q[i + 1] - Q[i]);
            double k = kres(p, Ab, phb) * 0.5 * dt;
            Qf[i] = exp(-k) * Qb + phi1(k) * (-0.5 * dt / dx * (F2[i + 1] - F2[i]));
            F2f[i] = flux2(p, Af[i], Qf[i]);
        }
        /* ---------- corrector at interior nodes */
        for (int i = 1; i < N; i++) {
            An[i] = A[i] - dt / dx * (Qf[i] - Qf[i - 1]);
            double k = kres(p, A[i], phi[i]) * dt;
            Qn[i] = exp(-k) * Q[i] + phi1(k) * (-dt / dx * (F2f[i] - F2f[i - 1]));
        }
        double tn = t + dt;
        /* ---------- inlet: prescribed pressure, outgoing W- from the foot of its characteristic */
        {
            double pin = inlet_pressure(p, tn);
            double Ain = pow(sqrt(p[P_A0]) + (pin - p[P_P0]) * p[P_A0] / p[P_BETA], 2);
            double u0 = Q[0] / A[0], c0 = cwave(p, A[0]);
            double xf = -(u0 - c0) * dt; if (xf < 0) xf = 0;
            double Wm[3]; for (int j = 0; j < 3; j++) Wm[j] = Q[j] / A[j] - 4 * cwave(p, A[j]);
            double Wf = interp3(Wm, 0.0, dx, 0, xf);
            double Af0 = interp3(A, 0.0, dx, 0, xf), Qf0 = interp3(Q, 0.0, dx, 0, xf), phf = interp3(phi, 0.0, dx, 0, xf);
            double Gl, Gc; conduct(p, Af0, phf, &Gl, &Gc);
            Wf -= dt * Qf0 / (rho * (Gl + Gc));
            An[0] = Ain; Qn[0] = (Wf + 4 * cwave(p, Ain)) * Ain;
        }
        /* ---------- outlet: W+ and Windkessel (implicit Euler), Newton on A */
        {
            double uN = Q[N] / A[N], cN = cwave(p, A[N]);
            double xf = L - (uN + cN) * dt;
            double Wp[3]; for (int j = 0; j < 3; j++) Wp[j] = Q[N - 2 + j] / A[N - 2 + j] + 4 * cwave(p, A[N - 2 + j]);
            double Wf = interp3(Wp, L - 2 * dx, dx, 0, xf);
            double AfN = interp3(A + N - 2, L - 2 * dx, dx, 0, xf), QfN = interp3(Q + N - 2, L - 2 * dx, dx, 0, xf);
            double phf = interp3(phi + N - 2, L - 2 * dx, dx, 0, xf);
            double Gl, Gc; conduct(p, AfN, phf, &Gl, &Gc);
            Wf -= dt * QfN / (rho * (Gl + Gc));
            double R1 = p[P_R1], R2 = p[P_R2], C = p[P_C], pv = p[P_PV];
            double An_ = A[N];
            for (int k = 0; k < 30; k++) {
                double c = cwave(p, An_), uu = Wf - 4 * c, Qo = uu * An_;
                double pc_new, dpcdQ;
                if (p[P_NONREFL] > 0.5) { pc_new = p[P_P0]; dpcdQ = 0; }
                else { double den = 1 + dt / (R2 * C); pc_new = (pC + dt / C * (Qo + pv / R2)) / den; dpcdQ = dt / C / den; }
                double g = press(p, An_) - R1 * Qo - pc_new;
                double dc = c / (4 * An_), dQ = uu - 4 * dc * An_;
                double dg = p[P_BETA] / (2 * sqrt(An_) * p[P_A0]) - (R1 + dpcdQ) * dQ;
                double step = g / dg; An_ -= step;
                if (fabs(step) < 1e-14 * An_) break;
            }
            double c = cwave(p, An_); An[N] = An_; Qn[N] = (Wf - 4 * c) * An_;
            if (p[P_NONREFL] > 0.5) pC = p[P_P0];
            else { double den = 1 + dt / (R2 * C); pC = (pC + dt / C * (Qn[N] + pv / R2)) / den; }
        }
        memcpy(A, An, (N + 1) * sizeof(double)); memcpy(Q, Qn, (N + 1) * sizeof(double));
        t = tn;
        /* ---------- lumen shear, energy diagnostics */
        double E = 0, Dv = 0, Dth = 0;
        for (int i = 0; i <= N; i++) {
            double Gl, Gc; conduct(p, A[i], phi[i], &Gl, &Gc); double G = Gl + Gc;
            ql[i] = Q[i] * Gl / G; double qc = Q[i] * Gc / G;
            double Al = (1 - phi[i]) * A[i]; if (Al < 1e-6 * A[i]) Al = 1e-6 * A[i];
            double rl = sqrt(Al / M_PI);
            gam[i] = (p[P_ZETA] + 2) * fabs(ql[i]) / (Al * rl);
            tw[i] = p[P_MU] * gam[i];
            u[i] = Q[i] / A[i];
            double w = (i == 0 || i == N) ? 0.5 : 1.0;
            double Pi = p[P_BETA] / p[P_A0] * (2.0 / 3.0 * (pow(A[i], 1.5) - pow(p[P_A0], 1.5)) - sqrt(p[P_A0]) * (A[i] - p[P_A0]));
            E += w * dx * (rho * Q[i] * Q[i] / (2 * A[i]) + Pi);
            if (p[P_FRICTIONLESS] < 0.5) Dv += w * dx * ql[i] * ql[i] / Gl;
            if (Gc > 0) Dth += w * dx * qc * qc / Gc;
        }
        double pin_now = press(p, A[0]), pL = press(p, A[N]);
        sQout[it] = Q[N]; spin[it] = pin_now;
        sP0[it] = Q[0] * (pin_now - p[P_P0] + 0.5 * rho * u[0] * u[0]);
        sPL[it] = Q[N] * (pL - p[P_P0] + 0.5 * rho * u[N] * u[N]);
        sDv[it] = Dv; sDth[it] = Dth; sE[it] = E;
        sp34[it] = press(p, A[i34]); sp07[it] = press(p, A[i07]); spL[it] = pL;
        if (!species) continue;
        /* ---------- biochemistry */
        double h = p[P_H], lm = p[P_LM], DE = p[P_DE], DPL = p[P_DPL], Dd = p[P_D];
        double e7c = p[P_TF] * 1e-3 / (h * 100.0);       /* fmol cm^-2 -> nM in the layer */
        double ain = p[P_AIN];
        /* core species: advective form with MUSCL-minmod upwinding */
        double *fields[3] = {a, e10, e2};
        double cin[3] = {ain, 0.0, 0.0};
        double *wfields[3] = {aw, e10w, e2w};
        double Dw[3] = {DPL, DE, DE};
        for (int f = 0; f < 3; f++) {
            double *c = fields[f];
            /* boundary values */
            c[0] = (u[0] > 0) ? cin[f] : c[1];
            c[N] = (u[N] < 0) ? cin[f] : c[N - 1];
            for (int i = 1; i < N; i++) sl[i] = minmod(c[i] - c[i - 1], c[i + 1] - c[i]);
            sl[0] = 0; sl[N] = 0;
            for (int i = 1; i < N; i++) {
                double dcdx;
                if (u[i] >= 0) dcdx = ((c[i] + 0.5 * sl[i]) - (c[i - 1] + 0.5 * sl[i - 1])) / dx;
                else dcdx = ((c[i + 1] - 0.5 * sl[i + 1]) - (c[i] - 0.5 * sl[i])) / dx;
                double Ap = 0.5 * (A[i] + A[i + 1]), Am = 0.5 * (A[i] + A[i - 1]);
                double disp = (Ap * (c[i + 1] - c[i]) - Am * (c[i] - c[i - 1])) / (A[i] * dx * dx) * Dd;
                double Al = (1 - phi[i]) * A[i]; if (Al < 1e-6 * A[i]) Al = 1e-6 * A[i];
                double Pl = 2 * sqrt(M_PI * Al);
                double km = kmass(gam[i], Dw[f], lm);
                double exch = Pl * km * (wfields[f][i] - c[i]) / A[i];
                double react;
                if (f == 0) {
                    double act = p[P_KPLA] * e2[i] / (p[P_E2S] + e2[i]);
                    react = act * (1 - c[i]) - p[P_KD] * c[i];
                } else if (f == 1) react = -(p[P_K10IN] + p[P_KTFPI]) * c[i];
                else react = -p[P_K2IN] * c[i];
                tmp[i] = c[i] + dt * (-u[i] * dcdx + disp + exch + react);
            }
            for (int i = 1; i < N; i++) c[i] = tmp[i];
            c[0] = (u[0] > 0) ? cin[f] : c[1];
            c[N] = (u[N] < 0) ? cin[f] : c[N - 1];
        }
        /* wall layer: e10w, e2w, aw with near-wall advection (first-order upwind) */
        for (int i = 0; i <= N; i++) {
            double ph = phi[i] > 0 ? (phi[i] < 1 ? phi[i] : 1) : 0;
            double s = chi[i] + ph;                                    /* reactive surface */
            double m = p[P_PHI0] * chi[i] + ph;                        /* membrane (fraction of Pmax) */
            double th = m / (m + p[P_KTH]);
            double w10 = kmass(gam[i], DE, lm) / h, w2 = w10, wP = kmass(gam[i], DPL, lm) / h;
            double uw = 0.5 * gam[i] * h * (ql[i] >= 0 ? 1 : -1);
            /* upwind advection terms */
            double adv[3];
            double *wf[3] = {e10w, e2w, aw};
            for (int f = 0; f < 3; f++) {
                double *c = wf[f], g;
                if (uw >= 0) g = (i > 0) ? (c[i] - c[i - 1]) / dx : 0.0;
                else g = (i < N) ? (c[i + 1] - c[i]) / dx : 0.0;
                adv[f] = -uw * g;
            }
            double J10 = p[P_KTF] * p[P_M10] * e7c * chi[i];
            double PRO = th * e5w[i] * e10w[i] / (p[P_KC] + e10w[i]);
            double J2 = p[P_KPRO] * p[P_MPRO] * PRO;
            double x = gam[i] / p[P_GC], xn = pow(x, p[P_NH]);
            double act = p[P_KPLA] * e2w[i] / (p[P_E2S] + e2w[i]) + p[P_KS] * xn / (1 + xn);
            double d10 = J10 - (p[P_K10IN] + p[P_KTFPI]) * e10w[i] - w10 * (e10w[i] - e10[i]) + adv[0];
            double d2 = J2 - p[P_K2IN] * e2w[i] - w2 * (e2w[i] - e2[i]) + adv[1];
            double dA = act * (1 - aw[i]) - (p[P_KD] + p[P_KCAP] * s) * aw[i] - wP * (aw[i] - a[i]) + adv[2];
            tmp[i] = d10; sl[i] = d2; Af[i] = dA;     /* reuse buffers */
            /* slow sources (window accumulation) */
            double cap = 1 - e5w[i] / (p[P_S5] * m + 1e-30); if (cap < 0 || m <= 0) cap = 0;
            double J5 = cap * (p[P_M52] * e2w[i] + th * p[P_M510] * e10w[i]);
            double hT = e2w[i] / (e2w[i] + p[P_T50]);
            double over = tw[i] / p[P_TAUE] - 1; if (over < 0) over = 0;
            double grow = p[P_KG] * aw[i] * hT * s * (1 - ph > 0 ? 1 - ph : 0);
            double eros = p[P_KE] * ph * over;
            accS[i] += grow - eros; accJ5[i] += J5;
            acctau[i] += tw[i]; accaw[i] += aw[i]; acce2w[i] += e2w[i]; acce10w[i] += e10w[i]; accgam[i] += gam[i];
        }
        for (int i = 0; i <= N; i++) {
            e10w[i] += dt * tmp[i]; e2w[i] += dt * sl[i]; aw[i] += dt * Af[i];
        }
    }
    scal[0] = t; scal[1] = pC;
    return 0;
}
