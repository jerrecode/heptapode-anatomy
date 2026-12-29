/* Heptapod voice organ, time-domain physics. SI units everywhere.
 *
 * Gas moves in ten coupled places (tubes on a staggered pressure/flow grid, sacs as compliant volumes).
 * Tissue: two fold pairs (two masses per side), two lip valves with wet adhesion, yielding walls.
 * Liquid: a trap in which gas breaks into bubbles (Rayleigh-Plesset per bubble).
 * No sound is prescribed anywhere: pitch, clicks and noise come out of pressure, mass and tension.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>

enum { P_RES, A_FEED, F1, ASYM1, GAP1, F2, ASYM2, GAP2, A_NECKL, A_NECKR, LIPL, LIPR, F_LIP, VOL_L, VOL_R, A_BUB, SQUEEZE, A_JET, NCTRL };

typedef struct {
    double fs, rho, c, mu, gamma_p;                 /* gas inside and outside: density, sound speed, viscosity */
    double g, rho_l, c_l, sig_l, mu_l, p0;          /* gravity, trap liquid, ambient pressure */
    double v_chest, v_resL, v_resR;                 /* sac volumes */
    double l_t1, l_t2, l_t3, r_trachea;             /* trachea pieces below, between and above the folds */
    double l_out, r_out;                            /* outlets */
    double l_feed, l_neck;
    double L1, d1a, d1b, dep1, L2, d2a, d2b, dep2;  /* folds: length, lower and upper thickness, vibrating depth */
    double z1, z2;                                  /* damping ratios of the folds */
    double lip_w, lip_da, lip_db, lip_dep, lip_z, lip_adh, lip_film;   /* lips: length, two thicknesses, depth, damping, adhesion pressure, film thickness */
    double wall_m, wall_b, wall_k;                  /* tube wall per area */
    double sac_m, sac_b, sac_k;                     /* sac wall per area: mass, loss, stiffness */
    double s_chest, s_res;                          /* sac wall areas that move */
    double noise, re_c;                             /* turbulence gain and critical Reynolds number */
    double nozzle[6]; double trap_h;                /* bubble nozzle radii, liquid depth */
    double jet_h, jet_len, jet_gain;                /* flute slit: jet thickness, distance to the edge, growth of a bend on the way */
    double mic, seed;                               /* microphone distance, random seed */
    double contact;                                 /* collision stiffness factor */
} Par;

#define MAXN 1200
typedef struct { int n; double dx, *p, *U, *A, *y, *v; } Tube;

static unsigned long long rs;
static double rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (double)(rs >> 11) * (1.0 / 9007199254740992.0); }
static double gauss(void) { double s = 0; for (int i = 0; i < 6; i++) s += rnd(); return (s - 3.0) * 1.41421356; }

static void tube_init(Tube *t, double len, double r, double cdt, double *mem) {
    t->n = (int)floor(len / (cdt * 1.12)); if (t->n < 3) t->n = 3; if (t->n > MAXN - 2) t->n = MAXN - 2; t->dx = len / t->n;
    t->p = mem; t->U = mem + MAXN; t->A = mem + 2*MAXN; t->y = mem + 3*MAXN; t->v = mem + 4*MAXN;
    for (int i = 0; i < t->n; i++) t->A[i] = M_PI * r * r;
}

/* flow through a short opening: inertia, Bernoulli loss and viscosity, solved implicitly */
static double orifice(double U, double dp, double A, double len, double K, const Par *q, double dt) {
    if (A < 1e-9) return 0;
    double Li = q->rho * (len + .85 * sqrt(A)) / A, a = .5 * q->rho * K / (A * A), b = Li / dt + 8 * M_PI * q->mu * len / (A * A), c = Li / dt * U + dp;
    double s = c >= 0 ? 1 : -1; c *= s; return s * 2 * c / (b + sqrt(b * b + 4 * a * c));
}

typedef struct { double x[2][2], v[2][2]; double A, U; } Folds;

/* one step of a fold pair (Steinecke-Herzel two-mass form); pu, pd: pressure below and above */
static void folds_step(Folds *f, double pu, double pd, double Fq, double asym, double gap, double L, double da, double db, double dep, double z, double adh, double film, const Par *q, double dt) {
    double m1 = 1040 * L * da * dep, m2 = 1040 * L * db * dep, a[2];
    for (int k = 0; k < 2; k++) a[k] = L * (2*gap + f->x[0][k] + f->x[1][k]);
    double P1, P2;
    if (a[0] <= 0) { P1 = pu; P2 = pd; } else if (a[1] <= 0) { P1 = pu; P2 = pu; } else { double r = fmin(a[0], a[1]) / a[0]; P1 = pd + (pu - pd) * (1 - r*r); P2 = pd; }
    for (int s = 0; s < 2; s++) {
        double w = 2 * M_PI * Fq * (s ? asym : 1), k1 = m1*w*w, k2 = .5*m2*w*w, kc = .31*k1, r1 = 2*z*sqrt(m1*k1), r2 = 3.2*z*sqrt(m2*k2);
        double x1 = f->x[s][0], x2 = f->x[s][1], h = 25 / (L*L);                                        /* bowing outward stretches the fold: extra tension (pi^2/4)(x/L)^2 E/stress */
        double Fa = L*da*P1 - k1*x1*(1 + h*x1*x1) - r1*f->v[s][0] - kc*(x1-x2), Fb = L*db*P2 - k2*x2*(1 + h*x2*x2) - r2*f->v[s][1] - kc*(x2-x1);
        if (adh > 0) { Fa -= adh*L*da*exp(-fmax(a[0], 0)/(2*L*film)); Fb -= adh*L*db*exp(-fmax(a[1], 0)/(2*L*film)); }                                /* wet film */
        if (a[0] < 0) Fa -= q->contact*k1*a[0]/(2*L) + 3*r1*f->v[s][0];
        if (a[1] < 0) Fb -= q->contact*k2*a[1]/(2*L) + 3*r2*f->v[s][1];
        f->v[s][0] += dt*Fa/m1; f->v[s][1] += dt*Fb/m2; f->x[s][0] += dt*f->v[s][0]; f->x[s][1] += dt*f->v[s][1];
    }
    for (int k = 0; k < 2; k++) a[k] = L * (2*gap + f->x[0][k] + f->x[1][k]);
    double m = fmin(a[0], a[1]); f->A = m > 0 ? m : 0;
}

/* turbulence behind a jet: grows with dynamic pressure above the critical Reynolds number, band set by the Strouhal number */
static double turb(double *st, double U, double A, double width, const Par *q, double dt) {
    if (A < 1e-8) { *st *= .98; return *st; }
    double v = fabs(U) / A, h = A / width, re = q->rho * v * 2*h / q->mu, over = re > q->re_c ? 1 - q->re_c*q->re_c/(re*re) : 0;
    double fc = .15 * v / fmax(h, 2e-4), a = 1 - exp(-2*M_PI*fmin(fc, .3/dt)*dt), n = q->noise * .5*q->rho*v*v * over * gauss();
    *st += a * (n - *st); return *st * sqrt(fmin(20., 1/fmax(a, .05)));
}

#define NB 96
typedef struct { double R0, R, V, t, life; int on; } Bub;

/* ctrl: nc rows of NCTRL values, hop samples apart. out: 4 channels per sample (outlet L, outlet R, skin, sum at the microphone).
 * diag: ndiag channels per row every dhop samples. Returns 0, or the sample index at which the state blew up. */
long run(const Par *q, const double *ctrl, long nc, long hop, double *out, double *diag, long dhop, int ndiag) {
    double dt = 1 / q->fs, cdt = q->c * dt, B = q->rho * q->c * q->c; long N = (nc - 1) * hop; rs = 88172645463325252ULL ^ ((unsigned long long)(q->seed * 1e6) * 2654435761ULL);
    double *mem = calloc((size_t)MAXN * 5 * 5, sizeof(double)); Tube T[5]; double len[5] = { q->l_t1, q->l_t2, q->l_t3, q->l_out, q->l_out }, rad[5] = { q->r_trachea, q->r_trachea, q->r_trachea, q->r_out, q->r_out };
    for (int k = 0; k < 5; k++) tube_init(&T[k], len[k], rad[k], cdt, mem + (size_t)k * MAXN * 5);
    Folds f1, f2, lips[2]; memset(lips, 0, sizeof lips); memset(&f1, 0, sizeof f1); memset(&f2, 0, sizeof f2);
    double pc = 0, pL = 0, pR = 0, yc = 0, vc = 0, yL = 0, vL = 0, yR = 0, vR = 0, Ufeed = 0, UnL = 0, UnR = 0, Uc = 0, Ub = 0, IL[2] = {0,0}, prad[2] = {0,0}, tn[4] = {0}, old[3] = {0}, vm = 0;
    Bub b[NB]; memset(b, 0, sizeof b); double acc[6] = {0}, jit[6] = {1,1,1,1,1,1}; long bad = 0; int ntap = T[2].n / 3;
    long njet = 8192; double *jet = calloc((size_t)njet, sizeof(double));
    double Aout0 = M_PI * q->r_out * q->r_out, lim = .9 * M_PI * q->r_trachea * q->r_trachea, S = 2 * M_PI;
    double Rr = 128*q->rho*q->c/(9*M_PI*M_PI*Aout0), Lr = 8*q->rho/(3*M_PI*sqrt(M_PI*Aout0)), visc = 1.45 * 3.545 * sqrt(q->mu*q->rho*M_PI*300.) / q->rho, k4 = q->rho/(4*M_PI*q->mic)/dt;
    for (long i = 0; i < N; i++) {
        long r = i / hop; double w = (double)(i - r*hop) / hop, C[NCTRL]; for (int k = 0; k < NCTRL; k++) C[k] = ctrl[r*NCTRL+k]*(1-w) + ctrl[(r+1)*NCTRL+k]*w;
        /* outlet squeeze: a muscle ring narrows the middle of both outlets and shifts the resonances */
        if (i % 32 == 0) for (int k = 3; k < 5; k++) for (int j = 0; j < T[k].n; j++) { double u = (j + .5) / T[k].n; T[k].A[j] = Aout0 * (1 - C[SQUEEZE] * exp(-pow((u - .45)/.20, 2))); }
        /* folds and the flow between them */
        Tube *a = &T[0], *m = &T[1], *u = &T[2];
        folds_step(&f1, a->p[a->n-1], m->p[0], C[F1], C[ASYM1], C[GAP1], q->L1, q->d1a, q->d1b, q->dep1, q->z1, 0, 1, q, dt);
        folds_step(&f2, m->p[m->n-1], u->p[0], C[F2], C[ASYM2], C[GAP2], q->L2, q->d2a, q->d2b, q->dep2, q->z2, 0, 1, q, dt);
        double n1 = turb(&tn[0], f1.U, f1.A, q->L1, q, dt), n2 = turb(&tn[1], f2.U, f2.A, q->L2, q, dt);
        f1.U = orifice(f1.U, a->p[a->n-1] - m->p[0] + n1, fmin(f1.A, lim), q->d1a + q->d1b, 1.37, q, dt); f2.U = orifice(f2.U, m->p[m->n-1] - u->p[0] + n2, fmin(f2.A, lim), q->d2a + q->d2b, 1.37, q, dt);
        /* reservoir -> feed (one-way flaps) -> chest -> trachea; resonator necks */
        Ufeed = orifice(Ufeed, C[P_RES] - pc, C[A_FEED], q->l_feed, 1.5, q, dt); if (Ufeed < 0) Ufeed = 0;
        Uc = orifice(Uc, pc - a->p[0], a->A[0], .02, .35, q, dt);
        UnL = orifice(UnL, u->p[ntap] - pL, C[A_NECKL], q->l_neck, 1.2, q, dt); UnR = orifice(UnR, u->p[ntap] - pR, C[A_NECKR], q->l_neck, 1.2, q, dt);
        /* flute slit (Verge / de la Cuadra jet-drive): a thin jet from the chest crosses the mouth of the right resonator.
         * Sound in the mouth bends the jet at the slit, the bend grows while it travels at .4 of the jet speed, and the jet tips in and out at the edge. */
        double Uj = 0, qj = 0;
        if (C[A_JET] > 1e-8 && C[A_NECKR] > 1e-6) { double vj = sqrt(fmax(1., 2*(pc - pR)/q->rho)), vac = UnR/C[A_NECKR]; Uj = C[A_JET]*vj; long d = (long)(q->jet_len/(.4*vj)/dt); if (d > njet-1) d = njet-1; if (d < 1) d = 1;
            vm += dt*40*(vac - vm); jet[i % njet] = (vac - vm)/vj + 1e-4*gauss(); qj = .5*Uj*(1 + tanh(2.5*exp(q->jet_gain*q->jet_len/q->jet_h)*jet[(i - d + njet) % njet])); }
        else { jet[i % njet] = 0; vm = 0; }
        /* liquid trap: gas from the chest breaks into bubbles, each one rings, and the liquid surface pushes the gas in the left resonator */
        double Ubv = 0;
        if (C[A_BUB] > 1e-10) { Ub = orifice(Ub, pc - pL - q->rho_l*q->g*q->trap_h, C[A_BUB], .01, 1.6, q, dt); if (Ub < 0) Ub = 0; } else Ub = 0;
        for (int k = 0; k < 6; k++) { double qk = Ub/6*(.55 + .18*k); acc[k] += qk*dt; double Vb = fmax(2*M_PI*q->nozzle[k]*q->sig_l/(q->rho_l*q->g), 1.378*pow(qk, 1.2)/pow(q->g, .6)) * jit[k];
            if (acc[k] >= Vb) { for (int j = 0; j < NB; j++) if (!b[j].on) { b[j].on = 1; b[j].R0 = cbrt(3*Vb/(4*M_PI)); b[j].R = b[j].R0*(1 - .06*(.5 + rnd())); b[j].V = 0; b[j].t = 0; b[j].life = q->trap_h/(.7*sqrt(q->g*b[j].R0)); break; } acc[k] = 0; jit[k] = .55 + .9*rnd(); } }
        for (int j = 0; j < NB; j++) if (b[j].on) { Bub *o = &b[j]; double Pi = q->p0 + 2*q->sig_l/o->R0, w0 = sqrt(3*1.3*q->p0/q->rho_l)/o->R0, beta = .5*w0*(.014 + 1.1e-5*w0/S) + 2*q->mu_l/(q->rho_l*o->R0*o->R0);
            double ac = ((Pi*pow(o->R0/o->R, 3.9) - q->p0 - pL - 2*q->sig_l/o->R)/q->rho_l - 1.5*o->V*o->V)/o->R - 2*beta*o->V; o->V += dt*ac; o->R += dt*o->V; if (!(o->R > .2*o->R0)) { o->R = .2*o->R0; o->V = 0; } Ubv += 4*M_PI*o->R*o->R*o->V; o->t += dt; if (o->t > o->life) o->on = 0; }
        /* sacs: gas stiffness plus a wall with mass; the wall flow also pushes the skin outward */
#define SAC(P, Y, V, VOLU, AREA, INFLOW) { V += dt*(P - q->sac_k*Y - q->sac_b*V)/q->sac_m; Y += dt*V; P += dt*B/(VOLU)*((INFLOW) - (AREA)*V); }
        SAC(pc, yc, vc, q->v_chest, q->s_chest, Ufeed - Uc - Ub - Uj)
        SAC(pL, yL, vL, q->v_resL*C[VOL_L], q->s_res*pow(C[VOL_L], .667), UnL + Ubv + Ub)
        SAC(pR, yR, vR, q->v_resR*C[VOL_R], .72*q->s_res*pow(C[VOL_R], .667), UnR + qj)
        /* lips: a puckered ring at each opening, pressed shut by muscle and wetted by a film that has to be torn open */
        for (int s = 0; s < 2; s++) { Tube *o = &T[3+s]; double pi = o->p[o->n-1], v0 = lips[s].v[0][1] + lips[s].v[1][1];
            folds_step(&lips[s], pi, prad[s], C[F_LIP], 1.05, s ? C[LIPR] : C[LIPL], q->lip_w, q->lip_da, q->lip_db, q->lip_dep, q->lip_z, q->lip_adh, q->lip_film, q, dt); double Al = fmin(lips[s].A, Aout0), nl = turb(&tn[2+s], lips[s].U, Al, q->lip_w, q, dt);
            lips[s].U = orifice(lips[s].U, pi - prad[s] + nl, Al, q->lip_da + q->lip_db, 1.2, q, dt); double all = lips[s].U + q->lip_w*q->lip_db*.5*(v0 + lips[s].v[0][1] + lips[s].v[1][1]);      /* moving lips push gas themselves */
            prad[s] = Rr*(all - IL[s]); IL[s] += dt*prad[s]/Lr; out[4*i+s] = all; }
        /* tubes: flow at the ends, then pressure from flow divergence and wall motion, then flow from the pressure gradient */
        T[0].U[0] = Uc; T[0].U[T[0].n] = f1.U; T[1].U[0] = f1.U; T[1].U[T[1].n] = f2.U; T[2].U[0] = f2.U;
        for (int k = 3; k < 5; k++) { Tube *t = &T[k]; double Am = 2/(2/u->A[u->n-1] + 1/t->A[0]); t->U[0] = (t->U[0] + dt*Am/(q->rho*.5*(u->dx + t->dx))*(u->p[u->n-1] - t->p[0]))/(1 + dt*visc/sqrt(Am)); t->U[t->n] = lips[k-3].U; }
        u->U[u->n] = T[3].U[0] + T[4].U[0];
        for (int k = 0; k < 5; k++) { Tube *t = &T[k]; int n = t->n; double kp = dt*B/t->dx;
            for (int j = 0; j < n; j++) { double per = 3.545*sqrt(t->A[j]); t->v[j] += dt*(t->p[j] - q->wall_k*t->y[j] - q->wall_b*t->v[j])/q->wall_m; t->y[j] += dt*t->v[j]; t->p[j] += kp/t->A[j]*(t->U[j] - t->U[j+1] - per*t->dx*t->v[j]); }
            if (k == 2) t->p[ntap] -= kp/t->A[ntap]*(UnL + UnR - (Uj - qj));
            for (int j = 1; j < n; j++) { double Am = .5*(t->A[j-1] + t->A[j]); t->U[j] = (t->U[j] - dt*Am/(q->rho*t->dx)*(t->p[j] - t->p[j-1]))/(1 + dt*visc/sqrt(Am)); } }
        /* radiation: every moving volume is a small source at the microphone distance */
        double skin = q->s_chest*vc + q->s_res*(vL + .72*vR), now[3] = { out[4*i], out[4*i+1], skin }, sum = 0;
        for (int k = 0; k < 3; k++) { double pr = i ? k4*(now[k] - old[k]) : 0; old[k] = now[k]; out[4*i+k] = pr; sum += pr; } out[4*i+3] = sum;
        if (i % dhop == 0) { double *g = diag + (i/dhop)*ndiag; g[0] = pc; g[1] = f1.A; g[2] = f2.A; g[3] = f1.U; g[4] = f2.U; g[5] = lips[0].A; g[6] = lips[1].A; g[7] = pL; g[8] = pR; g[9] = Ufeed; g[10] = Ub; g[11] = Ubv; g[12] = m->p[m->n/2]; g[13] = u->p[ntap]; g[14] = lips[0].U + lips[1].U; g[15] = f1.x[0][0]; g[16] = f1.x[1][0]; g[17] = f2.x[0][0]; g[18] = f2.x[1][0]; g[19] = T[3].p[T[3].n-1]; }
        if (!isfinite(sum) || fabs(pc) > 5e6) { bad = i + 1; break; }
    }
    free(mem); free(jet); return bad;
}
