/* Water, mud and sand spreading from a levee breach. 2D shallow water on square cells.

   Water:    staggered scheme that conserves momentum (Stelling and Duinmeijer, 2003), wetting and drying.
   Sediment: any number of classes, carried by the water, dropped at their settling speed and picked up above a critical push.
             Class 0 is sand (Engelund and Hansen, 1967, with the drag of a sandy channel, n = 0.02). The others are mud (Partheniades, 1965).
             Below the new mud lies the 1927 marsh soil, which can erode too.
   Plants:   slow the water (n) but shelter the ground (only the bare-soil part, nskin, pushes on the mud).
   Breach:   either a given flow, or a flow worked out from the river level, with the opening widening and deepening.
   Decades:  (mode 2) the river drops as the breach takes its water, and the lower river shoals. The ground sinks, plants come and go,
             peat builds up, new mud presses the peat down, and a slack opening fills in.
   Fine mesh: (mode 3) the river, the levee and the blasting are cells like any other. The levee and the ground beside the river are clay, banks
             cave in when fast water undercuts them, and plants are torn out where the soil is scoured. Edge levels come from a coarser run.
   Bed changes are multiplied by `speedup` and the river record is squeezed by the same factor.

   usage: splay settings.txt ground.bin out [edges.bin]     ->  out.frames out.log out.end                                             */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#define G 9.81
#define RHO 1000.0
#define DRY 0.01
#define NS 6
#define NT 3000
#define EVERY 4          /* water steps for each sediment step */
typedef float real;

static int nx_, ny_, ns_, nt, no, mode;
static double dx, speedup, days, every, cfl, edge;
static double ws[NS], tc[NS], rate[NS], dens[NS], inflow[NS], soil_tc, soil_rate, soil_dens, d50, sand_scale;
static double T[NT], QT[NT], ST[NT], FT[NT];
static double sink, peat, grow, pack, pack_years, close_day, quiet, quiet_flow, stage_k, reach_area, reach_depth, plant_n, slack, bank, bottom, keep;
static double clay_tc, clay_rate, clay_dens, tall, save_every, levee_width, cave;
static double W0, Wblast, blast_start, blast_days, zb0, zbmin, kw, kz, uc, Wmax;

static double pick(const double *y, double t) {
    if (t <= T[0]) return y[0];
    for (int k = 1; k < nt; k++) if (t <= T[k]) return y[k - 1] + (y[k] - y[k - 1]) * (t - T[k - 1]) / (T[k] - T[k - 1]);
    return y[nt - 1];
}
/* new speed at a face from the slope of the water, the momentum brought by the flow (upwind) and the drag */
static inline real face(real old, real L, real R, real sill, real depth, real ql, real qr, real qb, real qt, real um, real up, real ub, real ua, real w, real n, real dt, real dx) {
    real up_ = old > 0 ? L : R, hf = (old == 0 ? fmaxf(L, R) : up_) - sill, other = fmaxf(L, R) - sill; hf = hf < (real)DRY ? other : hf;
    real hb = fmaxf(depth, (real)DRY), hs = fmaxf(hf, (real)DRY);
    real a = fmaxf(ql, 0) * (old - um) + fminf(qr, 0) * (up - old) + fmaxf(qb, 0) * (old - ub) + fminf(qt, 0) * (ua - old);
    real new = (old - dt * ((real)G * (R - L) / dx + a / (hb * dx))) / (1 + dt * (real)G * n * n * sqrtf(old * old + w * w) / (hs * cbrtf(hs)));
    return hf < (real)DRY ? 0 : new;
}
static void *get(size_t n, size_t s) { void *p = calloc(n, s); if (!p) { fprintf(stderr, "out of memory\n"); exit(1); } return p; }
static void need(int ok, const char *what) { if (!ok) { fprintf(stderr, "bad settings: %s\n", what); exit(1); } }

int main(int argc, char **argv) {
    need(argc == 4 || argc == 5, "usage: splay settings.txt ground.bin out [edges.bin]");
    FILE *f = fopen(argv[1], "r"); need(f != NULL, "settings file");
    need(fscanf(f, "%d %d %lf %lf %lf %lf %lf %lf", &nx_, &ny_, &dx, &speedup, &days, &every, &cfl, &edge) == 8, "first line");
    need(fscanf(f, "%d %lf %lf", &ns_, &d50, &sand_scale) == 3 && ns_ <= NS, "classes"); const int nx = nx_, ny = ny_, ns = ns_;
    for (int s = 0; s < ns; s++) need(fscanf(f, "%lf %lf %lf %lf %lf", ws + s, tc + s, rate + s, dens + s, inflow + s) == 5, "a class");
    need(fscanf(f, "%lf %lf %lf", &soil_tc, &soil_rate, &soil_dens) == 3, "soil");
    need(fscanf(f, "%d %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf", &mode, &W0, &Wblast, &blast_start, &blast_days, &zb0, &zbmin, &kw, &kz, &uc, &Wmax) == 11, "breach");
    need(fscanf(f, "%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf", &sink, &peat, &grow, &pack, &pack_years, &close_day, &quiet, &quiet_flow, &stage_k, &reach_area, &reach_depth, &plant_n, &slack, &bank, &bottom, &keep) == 16, "slow processes");
    need(fscanf(f, "%d", &nt) == 1 && nt <= NT && nt > 1, "record");
    for (int k = 0; k < nt; k++) need(fscanf(f, "%lf %lf %lf %lf", T + k, QT + k, ST + k, FT + k) == 4, "record row");
    need(fscanf(f, "%d", &no) == 1, "opening");
    int *open_c = get(no + 1, sizeof(int)); double *open_s = get(no + 1, sizeof(double)), *part = get(no + 1, sizeof(double)), *last = get(no + 1, sizeof(double));                                  /* cell, distance from the middle of the opening */
    for (int k = 0; k < no; k++) need(fscanf(f, "%d %lf", open_c + k, open_s + k) == 2, "opening cell");
    if (mode == 3) need(fscanf(f, "%lf %lf %lf %lf %lf %lf %lf", &clay_tc, &clay_rate, &clay_dens, &tall, &save_every, &levee_width, &cave) == 7, "fine mesh");
    fclose(f);

    size_t N = (size_t)nx * ny, NU = (size_t)(nx + 1) * ny, NV = (size_t)nx * (ny + 1);
    real *z = get(N, 4), *man = get(N, 4), *skin = get(N, 4), *h = get(N, 4), *u = get(NU, 4), *v = get(NV, 4), *un = get(NU, 4), *vn = get(NV, 4), *qx = get(NU, 4), *qy = get(NV, 4);
    real *z0 = get(N, 4), *hold = get(N, 4), *ax = get(NU, 4), *ay = get(NV, 4), *mu = get(NU, 4), *mv = get(NV, 4), *owed = get(N * ns, 4), *plant = get(N, 4), *full = get(N, 4), *sunk = get(N, 4), *lev = get(N, 4), *C = (real *)get(N * ns + 2 * nx, 4) + nx, *Cn = (real *)get(N * ns + 2 * nx, 4) + nx, *bed = get(N * ns, 4), *soil = get(N, 4), *lim = get(N, 4), *src = get(N, 4), *top = get(N, 4), *fast = get(N, 4);
    unsigned char *live = get(N, 1), *bu = get(NU, 1), *bv = get(NV, 1);                                                    /* live: 0 off, 1 land or water, 2 held at the sea level */
    f = fopen(argv[2], "rb"); need(f != NULL, "ground file");
    need(fread(z, 4, N, f) == N && fread(man, 4, N, f) == N && fread(skin, 4, N, f) == N && fread(lev, 4, N, f) == N && fread(live, 1, N, f) == N && fread(bu, 1, NU, f) == NU && fread(bv, 1, NV, f) == NV, "ground is too short");
    unsigned char *clay = get(N, 1); if (mode == 3) need(fread(clay, 1, N, f) == N, "ground has no clay map"); fclose(f);
    int nb = 0, nl = 0, at_edge = 0, *edge_c = NULL; double *edge_t = NULL; real *edge_l = NULL;                               /* levels along the edge of a fine mesh */
    if (argc == 5) { f = fopen(argv[4], "rb"); need(f && fread(&nb, 4, 1, f) == 1 && fread(&nl, 4, 1, f) == 1, "edge file"); edge_t = get(nb, 8); edge_c = get(nl, 4); edge_l = get((size_t)nb * nl, 4); need(fread(edge_t, 8, nb, f) == (size_t)nb && fread(edge_c, 4, nl, f) == (size_t)nl && fread(edge_l, 4, (size_t)nb * nl, f) == (size_t)nb * nl, "edge file is too short"); fclose(f); }
    for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) if ((i == 0 || j == 0 || i == nx - 1 || j == ny - 1) && live[j * nx + i] == 1) live[j * nx + i] = 0;      /* the outer ring is wall or sea */
    for (size_t c = 0; c < N; c++) { h[c] = live[c] ? fmax(0, lev[c] - z[c]) : 0; lev[c] = z[c] + h[c]; z0[c] = z[c]; hold[c] = h[c]; }
    for (int j = 1; j < ny - 1; j++) for (int i = 1; i < nx; i++) { size_t r = (size_t)j * nx + i; mu[(size_t)j * (nx + 1) + i] = !bu[(size_t)j * (nx + 1) + i] && live[r] && live[r - 1] && !(live[r] + live[r - 1] > 4); }
    for (int j = 1; j < ny; j++) for (int i = 1; i < nx - 1; i++) { size_t e = (size_t)j * nx + i; mv[e] = !bv[e] && live[e] && live[e - nx] && !(live[e] + live[e - nx] > 4); }
    unsigned char *gate = get(N, 1); for (int k = 0; k < no; k++) gate[open_c[k]] = 1;                                       /* water crosses these cells at the speed of the breach */
    unsigned char *dug = get(N, 1); double dredged = 0;                                                                     /* kept open: the channel within `keep` metres of the breach is dredged */
    if (keep > 0) { int mid = open_c[0]; for (int k = 0; k < no; k++) if (fabs(open_s[k]) < 1) mid = open_c[k]; for (size_t c = 0; c < N; c++) dug[c] = live[c] == 1 && z[c] < zb0 + .1 && hypot((double)(c % nx) - mid % nx, (double)(c / nx) - mid / nx) * dx < keep; }
    for (size_t c = 0; c < N; c++) { plant[c] = man[c] > .03; full[c] = plant[c] ? man[c] : plant_n; }
    char name[4096], state_name[4000]; snprintf(name, sizeof name, "%s.frames", argv[3]); snprintf(state_name, sizeof state_name, "%s.state", argv[3]); FILE *sf = mode == 3 ? fopen(state_name, "rb") : NULL;
    FILE *fr = fopen(name, sf ? "r+b" : "wb"); snprintf(name, sizeof name, "%s.log", argv[3]); FILE *lg = fopen(name, sf ? "r+" : "w"); need(fr && lg, "output");
    if (!sf) fprintf(lg, "# day flow width floor river tail water_in water_store sed_in_kg sed_bed_kg sed_water_kg sed_out_kg soil_lost_kg fastest shoal river_flow dredged_kg\n");

    double day = 0, end = days, next = 0, nextlog = 0, every_log = fmax(.25, days / 3000), rush = speedup, sinceS = 0, shoal = 0, main_flow = 0, W = W0, zb = zb0, Q = 0, tail = 0, river = 0, vin = 0, sin_ = 0, sout = 0; long step = 0;
    double umax = 1, since = 0; for (size_t c = 0; c < N; c++) umax = fmax(umax, 1 + sqrt(G * h[c]));
    void *keepers[] = {z, man, h, u, v, qx, qy, hold, plant, soil, top, fast, C, bed}; const size_t sizes[] = {N, N, N, NU, NV, NU, NV, N, N, N, N, N, N * ns, N * ns}; double numbers[10]; long spots[2]; double next_save = save_every;
    if (sf) { int ok = fread(numbers, 8, 10, sf) == 10 && fread(spots, sizeof(long), 2, sf) == 2; for (int k = 0; k < 14; k++) ok = ok && fread(keepers[k], 4, sizes[k], sf) == sizes[k]; need(ok, "the save point is too short"); fclose(sf);
        day = numbers[0]; next = numbers[1]; nextlog = numbers[2]; Q = numbers[3]; vin = numbers[4]; sin_ = numbers[5]; sout = numbers[6]; umax = numbers[7]; W = numbers[8]; zb = numbers[9]; next_save = day + save_every;
        need(!ftruncate(fileno(fr), spots[0]) && !ftruncate(fileno(lg), spots[1]), "trimming the output"); fseek(fr, 0, SEEK_END); fseek(lg, 0, SEEK_END); printf("carrying on from day %.2f\n", day); }
    while (1) {
        const double much = pick(FT, day), whole = pick(QT, day);
        const double now = mode == 2 && Q < quiet_flow * (rush == quiet ? 1.2 : .8) && day > 120 ? quiet : speedup;
        if (now != rush && since == 0) { const real k = rush / now; for (size_t c = 0; c < N * ns; c++) C[c] *= k; rush = now; }           /* the mud in the water stands for the same amount */
        /* ---- the breach ---- */
        river = mode == 2 ? stage_k * (whole - Q) + .5 * shoal : pick(ST, day); double have = 0, sum = 0; int m = 0;
        if (mode == 3) {
            const double blown = W0 + (Wblast - W0) * fmin(1, fmax(0, (day - blast_start) / (blast_days - blast_start))); int wet = 0; zb = 99;
            for (int k = 0; k < no; k++) { const int c = open_c[k]; if (fabs(open_s[k]) <= blown / 2 && z[c] > zb0) z[c] = zb0; if (h[c] > .3) { wet++; sum += z[c] + h[c]; } zb = fmin(zb, z[c]); }
            W = wet * dx * dx / levee_width; m = wet ? wet : 1; if (!wet) sum = river;
            if (since == 0) {
                for (size_t c = 0; c < N; c++) if (live[c] == 3) { h[c] = fmax(0, river - z[c]); hold[c] = h[c]; for (int s = 0; s < ns; s++) C[s * N + c] = inflow[s] * much; }
                if (nb) { while (at_edge < nb - 2 && edge_t[at_edge + 1] <= day) at_edge++; const real w = fmin(1, fmax(0, (day - edge_t[at_edge]) / (edge_t[at_edge + 1] - edge_t[at_edge]))); const real *p = edge_l + (size_t)at_edge * nl, *q = p + nl;
                    for (int k = 0; k < nl; k++) if (live[edge_c[k]] == 2) { h[edge_c[k]] = fmaxf(0, p[k] + (q[k] - p[k]) * w - z[edge_c[k]]); hold[edge_c[k]] = h[edge_c[k]]; } }
            }
        } else
        for (int k = 0; k < no; k++) if (fabs(open_s[k]) <= fmax(W / 2, dx * .6)) { sum += z[open_c[k]] + h[open_c[k]]; m++; }
        need(m > 0, "no cells in the opening"); tail = sum / m; int framed = 0;
        if (mode == 0) Q = pick(QT, day);
        else if (mode < 3) {
            double H = river - zb, Ht = tail - zb;
            have = H > 0 ? 1.7 * W * pow(H, 1.5) : 0; if (Ht > 0 && H > 0) have *= pow(fmax(0, 1 - pow(fmin(1, Ht / H), 1.5)), .385);
            if (mode == 2) {                                                                                                 /* each stretch of the opening carries what its own depth allows */
                have = 0;
                for (int k = 0; k < no; k++) { part[k] = 0; if (fabs(open_s[k]) > fmax(W / 2, dx * .6)) continue; double low = fmax(zb, z[open_c[k]]), up = river - low, down = z[open_c[k]] + h[open_c[k]] - low; if (up <= 0) continue; part[k] = 1.7 * W / m * pow(up, 1.5) * (down > 0 ? pow(fmax(0, 1 - pow(fmin(1, down / up), 1.5)), .385) : 1); have += part[k]; }
                for (int k = 0; k < no; k++) part[k] = have > 0 ? (last[k] = part[k] / have) : last[k];          /* flow dying away leaves by the same stretches */
                have = day > close_day ? 0 : fmin(have, .9 * whole);
            }
            Q += (have - Q) * fmin(1, .05);                                                                                  /* smooths the link between breach and marsh */
        }
        if (day >= next || day >= end - 1e-9) {
            fwrite(&day, 8, 1, fr); double b[3] = {Q, W, zb}; fwrite(b, 8, 3, fr); fwrite(h, 4, N, fr);
            for (int k = 0; k < 2; k++) {                                                                                   /* speed east, then north */
                for (long c = 0; c < (long)N; c++) { int i = c % nx, j = c / nx; lim[c] = h[c] <= .05 ? 0 : k ? .5 * (v[c] + v[c + nx]) : .5 * (u[j * (nx + 1) + i] + u[j * (nx + 1) + i + 1]); }
                fwrite(lim, 4, N, fr);
            }
            for (size_t c = 0; c < N; c++) { double a = 0; for (int s = 0; s < ns; s++) a += C[s * N + c]; lim[c] = a; } fwrite(lim, 4, N, fr);
            for (size_t c = 0; c < N; c++) { double a = 0; for (int s = 0; s < ns; s++) a += bed[s * N + c]; lim[c] = a; } fwrite(lim, 4, N, fr); fwrite(soil, 4, N, fr); fwrite(z, 4, N, fr); fwrite(plant, 4, N, fr); fflush(fr); next += every; framed = 1;
        }
        if (day >= nextlog || day >= end - 1e-9) {
            double store = 0, b = 0, wtr = 0, lost = 0;
            for (size_t c = 0; c < N; c++) if (live[c] == 1) { store += h[c]; lost += soil[c]; for (int s = 0; s < ns; s++) { b += bed[s * N + c]; wtr += C[s * N + c] * h[c]; } }
            fprintf(lg, "%.4f %.1f %.1f %.3f %.3f %.3f %.5e %.5e %.5e %.5e %.5e %.5e %.5e %.3f %.4f %.1f %.5e\n", day, Q, W, zb, river, tail, vin, store * dx * dx, sin_, b * dx * dx, wtr * dx * dx * rush, sout, lost * dx * dx, umax, shoal, whole, dredged * dx * dx); fflush(lg); nextlog += every_log;
        }
        if (day >= end - 1e-9) break;
        if (mode == 3 && framed && day >= next_save) {                                                                       /* a save point, so that a long run can carry on after a stop */
            snprintf(name, sizeof name, "%s.part", state_name); FILE *o = fopen(name, "wb"); need(o != NULL, "save point"); numbers[0] = day; numbers[1] = next; numbers[2] = nextlog; numbers[3] = Q; numbers[4] = vin; numbers[5] = sin_; numbers[6] = sout; numbers[7] = umax; numbers[8] = W; numbers[9] = zb; spots[0] = ftell(fr); spots[1] = ftell(lg);
            void *now_[] = {z, man, h, u, v, qx, qy, hold, plant, soil, top, fast, C, bed}; int ok = fwrite(numbers, 8, 10, o) == 10 && fwrite(spots, sizeof(long), 2, o) == 2; for (int k = 0; k < 14; k++) ok = ok && fwrite(now_[k], 4, sizes[k], o) == sizes[k];
            need(!fclose(o) && ok && !rename(name, state_name), "writing the save point"); next_save = day + save_every;
        }
        if (mode >= 1 && mode < 3) {                                                                                                     /* widen by blasting, then by the water itself */
            double H = fmax(river - zb, .1), sp = Q / (W * fmax(.67 * H, fmin(H, tail - zb))), over = fmax(0, sp / uc - 1);
            double step_days = cfl * dx / umax * rush / 86400;
            W = fmin(Wmax, W + step_days * ((day >= blast_start && day < blast_days ? (Wblast - W0) / (blast_days - blast_start) : 0) + kw * over)); zb = fmax(zbmin, zb - step_days * kz * over);
            if (mode == 2) {
                main_flow = fmax(Q, main_flow * exp(-step_days / 730));                                                       /* the high flow of the last couple of years */
                if (keep > 0) { W = fmax(W, W0); zb = zb0; }
                else if (sp < slack && (zb < bank || W > 5.4 * sqrt(main_flow))) { double drop = 0; for (int s = 0; s < ns; s++) drop += fmin((s ? 1 : 2) * ws[s], Q / (W * 300)) * inflow[s] * much / dens[s]; drop *= step_days * 86400 * (1 - sp / slack);          /* no faster than mud arrives, over 300 m of levee */
                    if (W > fmax(dx, 5.4 * sqrt(main_flow))) W -= W * drop / fmax(1, river - zb); else zb = fmin(bank, zb + drop); }          /* a wide opening narrows first (width rule from Crevasse-Model), then fills */
                if (keep <= 0) zb -= sink / 365.25 * step_days;
                double f = fmin(.95, Q / fmax(whole, 1)), carried = pow((1 - f) / fmax(.2, 1 - shoal / reach_depth), 5);          /* sand left behind where the lower river has lost water */
                shoal = fmax(0, shoal + step_days * 86400 * inflow[0] * much * whole / 1590 / reach_area * ((1 - f) - carried));
            }
        }
        double dt = fmin(cfl * dx / umax, (end - day) * 86400 / rush + 1e-9);

        /* ---- speeds ---- */
        const real dtf = dt, dxf = dx, kf = dt / dx;
        #pragma omp parallel for schedule(static)
        for (long c = 0; c < (long)N; c++) lev[c] = z[c] + h[c];
        #pragma omp parallel for schedule(static)
        for (int j = 1; j < ny - 1; j++) {
            const size_t e = (size_t)j * (nx + 1), r = (size_t)j * nx; const int m1 = nx + 1;
            #pragma omp simd
            for (int i = 1; i < nx; i++)
                un[e + i] = mu[e + i] * face(u[e + i], lev[r + i - 1], lev[r + i], fmaxf(z[r + i - 1], z[r + i]), .5f * (h[r + i - 1] + h[r + i]), .5f * (qx[e + i - 1] + qx[e + i]), .5f * (qx[e + i] + qx[e + i + 1]), .5f * (qy[r + i - 1] + qy[r + i]), .5f * (qy[r + i - 1 + nx] + qy[r + i + nx]),
                                           u[e + i - 1], u[e + i + 1], u[e + i - m1], u[e + i + m1], .25f * (v[r + i - 1] + v[r + i] + v[r + i - 1 + nx] + v[r + i + nx]), .5f * (man[r + i - 1] + man[r + i]), dtf, dxf);
        }
        #pragma omp parallel for schedule(static)
        for (int j = 1; j < ny; j++) {
            const size_t e = (size_t)j * nx, l = e - nx, ul = (size_t)(j - 1) * (nx + 1), ur = ul + nx + 1, up = e + nx;
            #pragma omp simd
            for (int i = 1; i < nx - 1; i++)
                vn[e + i] = mv[e + i] * face(v[e + i], lev[l + i], lev[e + i], fmaxf(z[l + i], z[e + i]), .5f * (h[l + i] + h[e + i]), .5f * (qy[l + i] + qy[e + i]), .5f * (qy[e + i] + qy[up + i]), .5f * (qx[ul + i] + qx[ur + i]), .5f * (qx[ul + i + 1] + qx[ur + i + 1]),
                                           v[l + i], v[up + i], v[e + i - 1], v[e + i + 1], .25f * (u[ul + i] + u[ur + i] + u[ul + i + 1] + u[ur + i + 1]), .5f * (man[l + i] + man[e + i]), dtf, dxf);
        }
        real *sw = u; u = un; un = sw; sw = v; v = vn; vn = sw;

        /* ---- flow through each face; a cell never gives more than it holds ---- */
        #pragma omp parallel for schedule(static)
        for (int j = 1; j < ny - 1; j++) { const size_t e = (size_t)j * (nx + 1), r = (size_t)j * nx;
            #pragma omp simd
            for (int i = 1; i < nx; i++) qx[e + i] = u[e + i] * fmaxf(0, (u[e + i] > 0 ? lev[r + i - 1] : lev[r + i]) - fmaxf(z[r + i - 1], z[r + i])); }
        #pragma omp parallel for schedule(static)
        for (int j = 1; j < ny; j++) { const size_t e = (size_t)j * nx, l = e - nx;
            #pragma omp simd
            for (int i = 1; i < nx - 1; i++) qy[e + i] = v[e + i] * fmaxf(0, (v[e + i] > 0 ? lev[l + i] : lev[e + i]) - fmaxf(z[l + i], z[e + i])); }
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < ny; j++) { const size_t c = (size_t)j * nx, e = (size_t)j * (nx + 1);
            #pragma omp simd
            for (int i = 0; i < nx; i++) { real o = kf * (fmaxf(0, -qx[e + i]) + fmaxf(0, qx[e + i + 1]) + fmaxf(0, -qy[c + i]) + fmaxf(0, qy[c + i + nx])), has = .999f * h[c + i]; lim[c + i] = live[c + i] >= 2 || o <= has ? 1 : has / fmaxf(o, 1e-20f); } }
        #pragma omp parallel for schedule(static)
        for (int j = 1; j < ny - 1; j++) { const size_t e = (size_t)j * (nx + 1), r = (size_t)j * nx;
            #pragma omp simd
            for (int i = 1; i < nx; i++) { qx[e + i] *= qx[e + i] > 0 ? lim[r + i - 1] : lim[r + i]; ax[e + i] += qx[e + i] * kf; } }
        #pragma omp parallel for schedule(static)
        for (int j = 1; j < ny; j++) { const size_t e = (size_t)j * nx;
            #pragma omp simd
            for (int i = 1; i < nx - 1; i++) { qy[e + i] *= qy[e + i] > 0 ? lim[e + i - nx] : lim[e + i]; ay[e + i] += qy[e + i] * kf; } }

        /* ---- the water level ---- */
        if (mode < 3) for (int k = 0; k < no; k++) src[open_c[k]] += mode == 2 ? Q * part[k] / (dx * dx) * dt : fabs(open_s[k]) <= fmax(W / 2, dx * .6) ? Q / m / (dx * dx) * dt : 0;
        real big = 0;
        #pragma omp parallel for schedule(static) reduction(max : big)
        for (int j = 1; j < ny - 1; j++) { const size_t c = (size_t)j * nx, e = (size_t)j * (nx + 1);
            #pragma omp simd reduction(max : big)
            for (int i = 1; i < nx - 1; i++) {
                real H = fmaxf(0, h[c + i] + kf * (qx[e + i] - qx[e + i + 1] + qy[c + i] - qy[c + i + nx])); h[c + i] = live[c + i] == 1 ? H : h[c + i];
                real sp = H > (real)DRY ? sqrtf((real)G * H) + .5f * fmaxf(fabsf(u[e + i] + u[e + i + 1]), fabsf(v[c + i] + v[c + i + nx])) : 0; big = fmaxf(big, sp); } }
        if (mode < 3) for (int k = 0; k < no; k++) { if (mode == 2) h[open_c[k]] += Q * part[k] / (dx * dx) * dt; else if (fabs(open_s[k]) <= fmax(W / 2, dx * .6)) h[open_c[k]] += Q / m / (dx * dx) * dt; }
        if (mode < 3) { for (int s = 0; s < ns; s++) sin_ += Q * inflow[s] * much * dt * rush; vin += Q * dt * rush; }
        umax = fmax(big, .5) * 1.05; day += dt * rush / 86400; since += dt; sinceS += dt * rush; step++; need(isfinite(umax), "the run blew up");

        /* ---- every few steps: sediment moves with the water passed since last time, then the ground answers ---- */
        if (step % EVERY && day < end - 1e-9 && day < next && day < nextlog) continue;
        double out = 0, given = 0, brought = 0; const real D = since, S = sinceS / since, years = sinceS / 86400 / 365.25;
        #pragma omp parallel for schedule(static) reduction(+ : out, dredged, given, brought)
        for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
            size_t c = (size_t)j * nx + i, e = (size_t)j * (nx + 1) + i; if (!live[c]) continue;
            real fw = ax[e], fe = ax[e + 1], fs = ay[c], fn = ay[c + nx], H = h[c], old = hold[c];
            if (mode == 2 && live[c] == 1) {                                                                                 /* the slow part */
                real above = z[c] - (real)edge, thick = 0, a = .5f * (u[e] + u[e + 1]), b = .5f * (v[c] + v[c + nx]), sp = H > .05f ? sqrtf(a * a + b * b) : 0; for (int s = 0; s < ns; s++) thick += bed[s * N + c] / (real)dens[s];
                real want = sp > 1.2f || above < -.35f ? 0 : above > -.15f ? 1 : plant[c], pressed = fmaxf(0, (real)pack * thick - sunk[c]) * fminf(1, years / (real)pack_years);
                plant[c] += (want - plant[c]) * fminf(1, years / (real)grow); man[c] = .02f + plant[c] * (full[c] - .02f); sunk[c] += pressed;
                z[c] += years * ((real)peat * plant[c] * fminf(1, fmaxf(0, (.4f - above) / .4f)) - (real)sink) - pressed;
            }
            if (old == 0 && H == 0 && fw == 0 && fe == 0 && fs == 0 && fn == 0) continue;
            if (live[c] == 3) {                                                                                              /* the river: level and mud are known; count what leaves it */
                const real give = (live[c + 1] == 1 ? fmaxf(fe, 0) : 0) + (live[c - 1] == 1 ? fmaxf(-fw, 0) : 0) + (live[c + nx] == 1 ? fmaxf(fn, 0) : 0) + (live[c - nx] == 1 ? fmaxf(-fs, 0) : 0);
                const real te = live[c + 1] == 1 ? fmaxf(-fe, 0) : 0, tw = live[c - 1] == 1 ? fmaxf(fw, 0) : 0, tn = live[c + nx] == 1 ? fmaxf(-fn, 0) : 0, ts = live[c - nx] == 1 ? fmaxf(fs, 0) : 0; given += give - te - tw - tn - ts;
                for (int s = 0; s < ns; s++) { real *K = C + s * N; brought += give * inflow[s] * much; out += te * K[c + 1] + tw * K[c - 1] + tn * K[c + nx] + ts * K[c - nx]; Cn[s * N + c] = inflow[s] * much; }
                continue;
            }
            if (live[c] == 2) {                                                                                              /* open water edge: level held, sediment leaves */
                for (int s = 0; s < ns; s++) { real *K = C + s * N; out += fmaxf(fw, 0) * K[c - 1] - fminf(fe, 0) * (i < nx - 1 ? K[c + 1] : 0) + fmaxf(fs, 0) * K[c - nx] - fminf(fn, 0) * (j < ny - 1 ? K[c + nx] : 0); Cn[s * N + c] = 0; }
                continue;
            }
            real a = .5f * (u[e] + u[e + 1]), b = .5f * (v[c] + v[c + nx]), jet = gate[c] && src[c] > 0 ? src[c] / D * (real)dx / fmaxf(H, .3f) : 0, U2 = fmaxf(a * a + b * b, jet * jet), sp = sqrtf(U2), hh = fmaxf(H, .05f), root = cbrtf(hh), push = H > .05f ? (real)(RHO * G) * skin[c] * skin[c] * U2 / root : 0;
            real all = 0; for (int s = 0; s < ns; s++) all += bed[s * N + c];
            real cover = fminf(1, all / 5.f), dz = 0;                                                                       /* 5 kg/m2 (about 6 mm) of new mud hides the soil */
            top[c] = fmaxf(top[c], push); fast[c] = fmaxf(fast[c], sp);
            for (int s = 0; s < ns; s++) {
                real *K = C + s * N, mass = K[c] * old + src[c] * (real)(inflow[s] * much) + (fw > 0 ? fw * K[c - 1] : fw * K[c]) - (fe > 0 ? fe * K[c] : fe * K[c + 1]) + (fs > 0 ? fs * K[c - nx] : fs * K[c]) - (fn > 0 ? fn * K[c] : fn * K[c + nx]);
                real pickup, fall = ws[s], here = bed[s * N + c], share = all > 0 ? here / all : 0; owed[s * N + c] += fminf(mass, 0); mass = fmaxf(mass, 0);
                if (s == 0) { real ch = root / (real)(.02 * .02), qs = H > .05f ? .05f * U2 * U2 * sp / (sqrtf(G) * ch * sqrtf(ch) * (real)(1.65 * 1.65 * d50)) * (real)sand_scale : 0, ceq = sp > 0 ? 2650 * qs / (sp * hh) : 0; fall *= 2; pickup = fall * ceq * share; }
                else pickup = push > (real)tc[s] ? (real)rate[s] * (push / (real)tc[s] - 1) * share : 0;
                pickup = fminf(pickup, here / (D * S));
                real c1 = H > (real)DRY ? (mass + D * pickup) / (H + D * fall) : 0, down = H > (real)DRY ? fall * c1 * D : mass + D * pickup, change = (down - D * pickup) * S;
                bed[s * N + c] = fmaxf(0, here + change); dz += change / (real)dens[s]; Cn[s * N + c] = c1;
            }
            const real s_tc = clay[c] ? clay_tc : soil_tc, s_rate = clay[c] ? clay_rate : soil_rate, s_dens = clay[c] ? clay_dens : soil_dens;
            real cut = push > s_tc ? s_rate * (push / s_tc - 1) * (1 - cover) * D * S : 0; if (mode >= 2) cut = fmaxf(0, fminf(cut, (z[c] - (real)bottom) * s_dens)); soil[c] += cut; dz -= cut / s_dens;      /* old soil is mostly peat: tracked, not added to the mud */
            z[c] += dz; if (mode == 3 && plant[c] > 0 && soil[c] > .15f * s_dens) { plant[c] = 0; man[c] = .022f; }
            if (dug[c] && z[c] > zb0) { const real back = z[c] - (real)zb0; real all2 = 0; for (int s = 0; s < ns; s++) all2 += bed[s * N + c] / (real)dens[s]; const real k = all2 > 0 ? fmaxf(0, 1 - back / all2) : 1; for (int s = 0; s < ns; s++) { dredged += bed[s * N + c] * (1 - k); bed[s * N + c] *= k; } z[c] = zb0; }
        }
        if (mode == 3) {
            vin += given * dx * dx * S; sin_ += brought * dx * dx * S; Q = given * dx * dx / since;
            /* banks: where water faster than `uc` runs along the foot of a bank higher than `tall`, the bank moves back, by `cave` m a day at twice that speed */
            for (int way = 0; way < 2; way++) { const size_t to = way ? nx : 1;
                for (int j = 1; j < ny - 1; j++) for (int i = 1; i < nx - 1; i++) {
                    const size_t p = (size_t)j * nx + i, q = p + to; if (live[p] != 1 || live[q] != 1 || fabsf(z[p] - z[q]) <= (real)tall) continue;
                    const size_t hi = z[p] > z[q] ? p : q, lo = hi == p ? q : p; const size_t el = (size_t)(lo / nx) * (nx + 1) + lo % nx; const real a = .5f * (u[el] + u[el + 1]), b = .5f * (v[lo] + v[lo + nx]), pace = sqrtf(a * a + b * b) / (real)uc - 1; if (h[lo] < .3f || pace <= 0) continue;
                    const real slide = fminf(.25f * (z[hi] - z[lo]), (real)(cave * S * D / 86400 / dx) * fminf(pace, 2) * (z[hi] - z[lo])); real thick = 0; for (int s = 0; s < ns; s++) thick += bed[s * N + hi] / (real)dens[s];
                    const real k = thick > 0 ? fminf(1, slide / thick) : 0; for (int s = 0; s < ns; s++) { const real mv_ = bed[s * N + hi] * k; bed[s * N + hi] -= mv_; bed[s * N + lo] += mv_; }
                    const real rest = slide - k * thick, sd = clay[hi] ? clay_dens : soil_dens; soil[hi] += rest * sd; soil[lo] -= rest * sd; z[hi] -= slide; z[lo] += slide;
                } }
        }
        sout += out * dx * dx * S; since = sinceS = 0; memcpy(hold, h, N * 4); memset(ax, 0, NU * 4); memset(ay, 0, NV * 4); memset(src, 0, N * 4);
        real *cs = C; C = Cn; Cn = cs;
    }
    snprintf(name, sizeof name, "%s.end", argv[3]); FILE *fe = fopen(name, "wb"); need(fe != NULL, "output"); fwrite(z, 4, N, fe); fwrite(z0, 4, N, fe); fwrite(h, 4, N, fe); fwrite(soil, 4, N, fe); fwrite(top, 4, N, fe); fwrite(fast, 4, N, fe); fwrite(bed, 4, N * ns, fe); fclose(fe);
    fclose(fr); fclose(lg); printf("%ld steps\n", step); return 0;
}
