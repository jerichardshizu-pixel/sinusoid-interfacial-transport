/* ==================================================================
 * wall_dipole.c -- interfacial transport model of the fenestrated liver sinusoid (Ansys Fluent UDF).
 * Wall-dipole method, interfacial transport law, oxygen transport and hepatocyte lipid metabolism.
 * ASCII only.
 * ================================================================== */

#include "udf.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "wall_dipole.h"

/* ==================================================================
 * Runtime state
 * ================================================================== */
static real jv_relax = 1.0, fen_d = 99e-9;
static int  tissue_src_on = 0, flow_ready = 0;
static real p_tis = 0.0;
static int  p_tis_set = 0;
static int  phi_loaded = 0;

static int has_udm(Thread *t)
{
    return n_udm >= NUM_UDM_USED && NNULLP(THREAD_STORAGE(t, SV_UDM_I));
}

static int is_wall_cell(cell_t c, Thread *t)
{
    return has_udm(t) && C_UDMI(c, t, UDM_KMASS) < KMASS_THRESHOLD;
}

static int wall_kind(cell_t c, Thread *t)
{
    return is_wall_cell(c, t) ? (int)(C_UDMI(c, t, UDM_KIND) + 0.5) : 0;
}

/* L_p, Eq. (6) */
static real lp_of_phi(real phi)
{
    if (phi <= 0.0 || fen_d <= 0.0) return 0.0;
    return phi * fen_d / ((6.0 * PI_CONST + 32.0 * FEN_LF / fen_d) * MU_PLASMA);
}

/* Lumen-side and tissue-side cells and faces of a wall facet */
typedef struct { cell_t cv, ct; Thread *tv, *tt; face_t fv, ft; Thread *tfv, *tft; int own_is_vessel, kind; } wall_pair_t;

static int find_wall_pair(cell_t c, Thread *t, wall_pair_t *p, int want)
{
    int n;
    c_face_loop(c, t, n)
    {
        face_t f = C_FACE(c, t, n), fs;
        Thread *tf = C_FACE_THREAD(c, t, n), *ts;
        int id = THREAD_ID(tf), kind;
        if (!IS_WALL_FACE(id)) continue;
        kind = (id == FEN_WALL_LUMEN_ID || id == FEN_WALL_TISSUE_ID) ? 1 : 2;
        if (want && kind != want) continue;
        ts = THREAD_SHADOW(tf);
        if (NULLP(ts)) return 0;
        fs = F_SHADOW(f, tf);
        p->kind = kind;
        if (IS_VESSEL(THREAD_ID(t)))
        {
            p->cv = c; p->tv = t; p->fv = f; p->tfv = tf;
            p->ct = F_C0(fs, ts); p->tt = THREAD_T0(ts); p->ft = fs; p->tft = ts;
            p->own_is_vessel = 1;
        }
        else
        {
            p->ct = c; p->tt = t; p->ft = f; p->tft = tf;
            p->cv = F_C0(fs, ts); p->tv = THREAD_T0(ts); p->fv = fs; p->tfv = ts;
            p->own_is_vessel = 0;
        }
        return p->kind;
    }
    return 0;
}

static int lumen_pressure(cell_t c, Thread *t, real *p_ves)
{
    wall_pair_t p;
    if (IS_VESSEL(THREAD_ID(t))) { *p_ves = C_P(c, t); return 1; }
    if (!find_wall_pair(c, t, &p, 1)) return 0;
    *p_ves = C_P(p.cv, p.tv);
    return 1;
}

#if !RP_HOST
/* p_tis, Eq. (7) */
static real compute_p_tis(Domain *d, real *sum_LA_out)
{
    Thread *tw = Lookup_Thread(d, FEN_WALL_LUMEN_ID);
    face_t f;
    real s_wp = 0.0, s_w = 0.0, s_ap = 0.0, s_a = 0.0;
    if (NNULLP(tw))
    {
        Thread *tv = THREAD_T0(tw);
        begin_f_loop(f, tw)
        {
            real A[ND_ND], a, lp = 0.0, pc;
            cell_t c0 = F_C0(f, tw);
            if (!PRINCIPAL_FACE_P(f, tw)) continue;
            F_AREA(A, f, tw);
            a = NV_MAG(A);
            pc = C_P(c0, tv);
            if (has_udm(tv)) lp = C_UDMI(c0, tv, UDM_LP);
            s_wp += lp * a * pc; s_w += lp * a;
            s_ap += a * pc;      s_a += a;
        }
        end_f_loop(f, tw)
    }
    s_wp = PRF_GRSUM1(s_wp); s_w = PRF_GRSUM1(s_w); s_ap = PRF_GRSUM1(s_ap); s_a = PRF_GRSUM1(s_a);
    if (sum_LA_out) *sum_LA_out = s_w;
    if (s_w > 0.0) return s_wp / s_w;
    return (s_a > 0.0) ? s_ap / s_a : 0.0;
}
#endif


/* ==================================================================
 * Blood viscosity, Eq. (12)
 * ================================================================== */
DEFINE_PROPERTY(blood_viscosity, c, t)
{
    int z = THREAD_ID(t);
    if (IS_TISSUE(z)) return MU_PLASMA;
    if (IS_VESSEL(z))
    {
        if (NNULLP(THREAD_STORAGE(t, SV_UDM_I)) && n_udm >= NUM_UDM_USED && C_UDMI(c, t, UDM_KMASS) < KMASS_THRESHOLD)
            return MU_PLASMA;
        return MAX(quemada_viscosity(HCT_0, C_STRAIN_RATE_MAG(c, t)), MU_PLASMA);
    }
    return MU_PLASMA;
}


/* ==================================================================
 * Fluid dipole, Eqs. (2)-(3)
 * ================================================================== */
static int fluid_dipole(cell_t c, Thread *t, real *sm, real *jv, real n_lt[ND_ND])
{
    int zid = THREAD_ID(t), k;
    real K;
    *sm = 0.0; *jv = 0.0;
    if (!(wall_kind(c, t) & 1)) return 0;
    K   = C_UDMI(c, t, UDM_KMASS);
    *jv = C_UDMI(c, t, UDM_JV);
    if (IS_VESSEL(zid))
    {
        *sm = K * (*jv);
        for (k = 0; k < ND_ND; k++) n_lt[k] = C_UDMI(c, t, UDM_NX + k);
        return 1;
    }
    if (IS_TISSUE(zid) && tissue_src_on)
    {
        *sm = -K * (*jv);
        for (k = 0; k < ND_ND; k++) n_lt[k] = -C_UDMI(c, t, UDM_NX + k);
        return 1;
    }
    return 0;
}

DEFINE_SOURCE(dipole_mass_source, c, t, dS, eqn)
{
    real sm, jv, n_lt[ND_ND];
    dS[eqn] = 0.0;
    if (!flow_ready) return 0.0;
    if (!fluid_dipole(c, t, &sm, &jv, n_lt)) return 0.0;
    return sm;
}

static real mom_source(cell_t c, Thread *t, real dS[], int eqn, int i)
{
    real sm, jv, n_lt[ND_ND], ui;
    dS[eqn] = 0.0;
    if (!flow_ready) return 0.0;
    if (!fluid_dipole(c, t, &sm, &jv, n_lt)) return 0.0;
    if (sm < 0.0)
    {
        ui = (i == 0) ? C_U(c, t) : ((i == 1) ? C_V(c, t) : C_W(c, t));
        dS[eqn] = sm;
        return sm * ui;
    }
    return sm * jv * n_lt[i];
}

DEFINE_SOURCE(dipole_x_mom_source, c, t, dS, eqn) { return mom_source(c, t, dS, eqn, 0); }
DEFINE_SOURCE(dipole_y_mom_source, c, t, dS, eqn) { return mom_source(c, t, dS, eqn, 1); }
DEFINE_SOURCE(dipole_z_mom_source, c, t, dS, eqn) { return mom_source(c, t, dS, eqn, 2); }


/* ==================================================================
 * Side-outlet pressure, p = p_CV + R_eq Q
 * ================================================================== */
DEFINE_PROFILE(side_outlet_pressure, t, position)
{
    static real p_old = 0.0;
    static int have_old = 0;
    face_t f;
    real q = 0.0, p_target, p_back, r4 = SIDE_OUTLET_R * SIDE_OUTLET_R * SIDE_OUTLET_R * SIDE_OUTLET_R;
    if (NNULLP(THREAD_STORAGE(t, SV_FLUX)))
    {
        begin_f_loop(f, t)
        {
            if (PRINCIPAL_FACE_P(f, t)) q += F_FLUX(f, t);
        }
        end_f_loop(f, t)
    }
    q = PRF_GRSUM1(q) / SIDE_OUTLET_RHO;
    p_target = P_CV + 8.0 * SIDE_OUTLET_MU * SIDE_OUTLET_L * HALF_DOMAIN_FACTOR * q / (PI_CONST * r4);
    p_back = have_old ? p_old + SIDE_OUTLET_RELAX * (p_target - p_old) : p_target;
    p_old = p_back;
    have_old = 1;
    begin_f_loop(f, t) { F_PROFILE(f, t, position) = p_back; }
    end_f_loop(f, t)
}


/* ==================================================================
 * Flow on-demand functions
 * ================================================================== */
DEFINE_ON_DEMAND(init_flow)
{
    real v[NUM_FLOW_PAR] = {0.0};
#if !RP_NODE
    const char *names[NUM_FLOW_PAR] = {"wd/jv-relax", "wd/tissue-src", "wd/fen-d"};
    int k;
    for (k = 0; k < NUM_FLOW_PAR; k++) v[k] = RP_Get_Real(names[k]);
#endif
    host_to_node_real(v, NUM_FLOW_PAR);
    jv_relax      = v[0];
    tissue_src_on = v[1] > 0.5;
    fen_d         = v[2];
    flow_ready = (jv_relax > 0.0 && jv_relax <= 1.0 && fen_d > 0.0 && n_udm >= NUM_UDM_USED);
    Message0("init_flow ready=%d\n", flow_ready);
}

#if !RP_HOST
static int store_wall_geometry(Thread *tc, int face_id, int kind, int *nboth)
{
    cell_t c;
    int multi = 0, both = 0;
    if (!has_udm(tc)) return 0;
    begin_c_loop_int(c, tc)
    {
        int n, nw = 0;
        c_face_loop(c, tc, n)
        {
            face_t f  = C_FACE(c, tc, n);
            Thread *tf = C_FACE_THREAD(c, tc, n);
            real A[ND_ND], a;
            int k;
            if (THREAD_ID(tf) != face_id) continue;
            nw++;
            if (nw > 1) continue;
            if (kind == 2 && C_UDMI(c, tc, UDM_KMASS) < KMASS_THRESHOLD)
            {
                C_UDMI(c, tc, UDM_KIND) = 3.0;
                both++;
                continue;
            }
            F_AREA(A, f, tf);
            a = NV_MAG(A);
            for (k = 0; k < ND_ND; k++) C_UDMI(c, tc, UDM_NX + k) = A[k] / a;
            C_UDMI(c, tc, UDM_KMASS)   = -RHO_PLASMA * a / C_VOLUME(c, tc);
            C_UDMI(c, tc, UDM_KIND)     = (real)kind;
        }
        if (nw > 1) multi++;
    }
    end_c_loop_int(c, tc)
    *nboth += both;
    return multi;
}
#endif

/* Zero all UDMs and store the wall-cell geometry */
DEFINE_ON_DEMAND(init_geometry)
{
#if !RP_HOST
    {
        Domain *d = Get_Domain(1);
        Thread *t;
        cell_t c;
        int k, multi = 0, nboth = 0, ids[4] = {FEN_WALL_LUMEN_ID, FEN_WALL_TISSUE_ID, SIDE_WALL_LUMEN_ID,
                                    SIDE_WALL_TISSUE_ID};
        if (n_udm < NUM_UDM_USED)
        {
            Message0("init_geometry ERROR n_udm=%d < %d\n", n_udm, NUM_UDM_USED);
            return;
        }
        thread_loop_c(t, d)
        {
            if (!has_udm(t)) continue;
            begin_c_loop_int(c, t) { for (k = 0; k < NUM_UDM_USED; k++) C_UDMI(c, t, k) = 0.0; }
            end_c_loop_int(c, t)
        }
        for (k = 0; k < 4; k++)
        {
            Thread *tw = Lookup_Thread(d, ids[k]);
            if (NULLP(tw)) { Message0("init_geometry ERROR face zone %d not found\n", ids[k]); return; }
            multi += store_wall_geometry(THREAD_T0(tw), ids[k], k < 2 ? 1 : 2, &nboth);
        }
        multi = PRF_GISUM1(multi);
        nboth = PRF_GISUM1(nboth);
        p_tis = 0.0;
        p_tis_set = 0;
        phi_loaded = 0;
        Message0("init_geometry done multi_wall_face_cells=%d\n", multi);
    }
#endif
}

/* phi_face table, one row per facet: xc, yc, zc, phi */
typedef struct { double x, y, z, phi; } phi_row;

static int cmp_phi_row(const void *a, const void *b)
{
    double xa = ((const phi_row *)a)->x, xb = ((const phi_row *)b)->x;
    return (xa < xb) ? -1 : (xa > xb) ? 1 : 0;
}

static const phi_row *lookup_phi(const phi_row *r, int n, const double x[3])
{
    int lo = 0, hi = n, i;
    while (lo < hi) { int mid = (lo + hi) / 2; if (r[mid].x < x[0] - PHI_MATCH_TOL) lo = mid + 1; else hi = mid; }
    for (i = lo; i < n && r[i].x <= x[0] + PHI_MATCH_TOL; i++)
        if (fabs(r[i].y - x[1]) <= PHI_MATCH_TOL && fabs(r[i].z - x[2]) <= PHI_MATCH_TOL) return &r[i];
    return NULL;
}

static void rp_string(const char *var, const char *fallback, char *buf, int len)
{
#if !RP_NODE
    {
        const char *v = RP_Get_String(var);
        strncpy(buf, (v != NULL && v[0] != '\0') ? v : fallback, len - 1);
        buf[len - 1] = '\0';
    }
#endif
    host_to_node_string(buf, len);
}

/* Read phi_face and set L_p of the fenestrated-wall cells on both sides */
DEFINE_ON_DEMAND(load_phi)
{
    char path[256] = "";
    rp_string("wd/phi-table", PHI_TABLE_DEFAULT, path, 256);
#if !RP_HOST
    {
    Domain *d = Get_Domain(1);
    FILE *fp = fopen(path, "r");
    char line[512];
    phi_row *rows = NULL;
    int nrow = 0, cap = 0, side, nmatch = 0, nmiss = 0, bad = 0;
    if (fp == NULL) bad = 1;
    else
    {
        while (fgets(line, sizeof(line), fp))
        {
            phi_row r;
            if (line[0] == '#' || line[0] == 'x' || line[0] == '\n') continue;
            if (sscanf(line, "%lf,%lf,%lf,%lf", &r.x, &r.y, &r.z, &r.phi) != 4) { bad = 2; break; }
            if (nrow == cap) { cap = cap ? 2 * cap : 40000; rows = (phi_row *)realloc(rows, cap * sizeof(phi_row)); }
            rows[nrow++] = r;
        }
        fclose(fp);
    }
    if (PRF_GISUM1(bad ? 1 : 0) > 0)
    {
        Message0("load_phi ERROR %s: code %d\n", path, bad);
        phi_loaded = 0;
        if (rows) free(rows);
        return;
    }
    qsort(rows, nrow, sizeof(phi_row), cmp_phi_row);
    for (side = 0; side < 2; side++)
    {
        int fid = side == 0 ? FEN_WALL_LUMEN_ID : FEN_WALL_TISSUE_ID;
        Thread *tw = Lookup_Thread(d, fid), *tc;
        cell_t c;
        if (NULLP(tw)) continue;
        tc = THREAD_T0(tw);
        if (!has_udm(tc)) continue;
        begin_c_loop_int(c, tc)
        {
            int n;
            if (!(wall_kind(c, tc) & 1)) continue;
            c_face_loop(c, tc, n)
            {
                face_t f = C_FACE(c, tc, n);
                Thread *tf = C_FACE_THREAD(c, tc, n);
                real xf[ND_ND];
                double x[3];
                const phi_row *r;
                if (THREAD_ID(tf) != fid) continue;
                F_CENTROID(xf, f, tf);
                x[0] = xf[0]; x[1] = xf[1]; x[2] = xf[2];
                r = lookup_phi(rows, nrow, x);
                if (r == NULL) { nmiss++; C_UDMI(c, tc, UDM_PHI) = 0.0; C_UDMI(c, tc, UDM_LP) = 0.0; break; }
                nmatch++;
                C_UDMI(c, tc, UDM_PHI)    = r->phi;
                C_UDMI(c, tc, UDM_LP)     = lp_of_phi(r->phi);
                break;
            }
        }
        end_c_loop_int(c, tc)
    }
    free(rows);
    nmatch = PRF_GISUM1(nmatch);
    nmiss = PRF_GISUM1(nmiss);
    phi_loaded = (nmiss == 0 && nmatch > 0);
    Message0("load_phi matched=%d missing=%d loaded=%d\n", nmatch, nmiss, phi_loaded);
    }
#endif
}

DEFINE_ON_DEMAND(update_p_tis)
{
#if !RP_HOST
    real sLA;
    p_tis = compute_p_tis(Get_Domain(1), &sLA);
    p_tis_set = 1;
    Message0("update_p_tis ptis=%.9e Pa\n", p_tis);
#endif
}

/* J_v, Eq. (5), under-relaxed */
DEFINE_ON_DEMAND(update_jv)
{
#if !RP_HOST
    Domain *d = Get_Domain(1);
    Thread *zt[2];
    int s;
    if (!flow_ready || !p_tis_set || !phi_loaded)
    {
        Message0("update_jv ERROR ready=%d ptis_set=%d phi_loaded=%d\n", flow_ready, p_tis_set, phi_loaded);
        return;
    }
    zt[0] = Lookup_Thread(d, VESSEL_ZONE_ID);
    zt[1] = Lookup_Thread(d, TISSUE_ZONE_ID);
    for (s = 0; s < 2; s++)
    {
        cell_t c;
        if (NULLP(zt[s])) continue;
        begin_c_loop_int(c, zt[s])
        {
            real p_ves, target, old, now;
            int kind = wall_kind(c, zt[s]);
            if (kind == 2) { C_UDMI(c, zt[s], UDM_JV) = 0.0; continue; }
            if (!(kind & 1)) continue;
            if (!lumen_pressure(c, zt[s], &p_ves)) continue;
            target = C_UDMI(c, zt[s], UDM_LP) * (p_ves - p_tis);
            old = C_UDMI(c, zt[s], UDM_JV);
            now = old + jv_relax * (target - old);
            C_UDMI(c, zt[s], UDM_JV) = now;
        }
        end_c_loop_int(c, zt[s])
    }
#endif
}

/* Outer-loop criterion: max |J_v,target - J_v| / max |J_v| */
DEFINE_ON_DEMAND(check_jv)
{
#if !RP_HOST
    Domain *d = Get_Domain(1);
    Thread *tv = Lookup_Thread(d, VESSEL_ZONE_ID);
    cell_t c;
    real ptis_now = compute_p_tis(d, NULL), dmax = 0.0, jmax = 0.0;
    if (NNULLP(tv))
    {
        begin_c_loop_int(c, tv)
        {
            real stored, target;
            if (!(wall_kind(c, tv) & 1)) continue;
            stored = C_UDMI(c, tv, UDM_JV);
            target = C_UDMI(c, tv, UDM_LP) * (C_P(c, tv) - ptis_now);
            dmax = MAX(dmax, fabs(target - stored));
            jmax = MAX(jmax, fabs(stored));
        }
        end_c_loop_int(c, tv)
    }
    dmax = PRF_GRHIGH1(dmax); jmax = PRF_GRHIGH1(jmax);
    Message0("check_jv crit=%.6e\n", jmax > 0.0 ? dmax / jmax : 0.0);
#endif
}


/* ==================================================================
 * Solutes
 * ================================================================== */
#define NUM_SOLUTE_PAR       2
#define MMHG_TO_PA           133.32237
#define O2_ALPHA_PLASMA_MMHG 2.855e-5           /* [mL O2 mL^-1 mmHg^-1] */
#define O2_ALPHA_RBC_MMHG    4.658e-5
#define O2_D_PLASMA          2.2e-9
#define O2_D_RBC             7.0e-11
#define O2_D_TISSUE          1.1e-9
#define HB_D                 1.44e-11
#define HB_C0                (330.0 * 1.34e-3)
#define HB_P50               (26.0 * MMHG_TO_PA)
#define HB_N_HILL            2.5
#define HB_K_DISS            4.4
#define O2_M0                1.34e-3            /* [mL O2 cm^-3 s^-1] */
#define O2_KM                (5.6 * MMHG_TO_PA)
#define VLDL_D               0.8e-11
#define FA_D                 6.0e-11
#define HCT_MIN              1.0e-3
#define RBC_D                1.0e-10
#define O2_RS                0.17e-9
#define VLDL_RS              25e-9
#define FA_C_WALL            0.4
#define LIP_VMAX_UP          5.83e-4            /* [mol m^-3 s^-1] */
#define LIP_KM_UP            0.30               /* [mol m^-3] */
#define LIP_K_FOR            0.01               /* [1/s] */
#define LIP_K_BACK           1.667e-4
#define LIP_K_OXID           0.1667
#define LIP_K_EX             3.333e-3
#define LIP_K_OXID_HALF      (5.6 * MMHG_TO_PA)

static real pm_o2 = 0.0, k_i = 1.0e-3;
static real w_diff[2], w_conv[2], pp_per_phi[2];   /* [0] O2, [1] VLDL; pp_per_phi = P_p / phi_face */
static int  solute_ready = 0;

static real alpha_plasma(void) { return O2_ALPHA_PLASMA_MMHG / MMHG_TO_PA; }
static real alpha_rbc(void) { return O2_ALPHA_RBC_MMHG / MMHG_TO_PA; }
/* (D alpha)_eff, Bruggeman */
static real dalpha_eff(void)
{
    real kp = O2_D_PLASMA * alpha_plasma(), kr = O2_D_RBC * alpha_rbc(), H = HCT_0;
    real b = (3.0 * H - 1.0) * kr + (2.0 - 3.0 * H) * kp;
    return 0.25 * (b + sqrt(b * b + 8.0 * kr * kp));
}
static real kappa(void) { return ((1.0 - HCT_0) * alpha_plasma() + HCT_0 * alpha_rbc()) / alpha_plasma(); }

static real diffusivity(cell_t c, Thread *t, int i)
{
    int ves = IS_VESSEL(THREAD_ID(t));
    (void)c;
    switch (i)
    {
    case UDS_PO2:  return ves ? dalpha_eff() / alpha_plasma() : O2_D_TISSUE;
    case UDS_B:    return HB_D + RBC_D;
    case UDS_HCT:  return RBC_D;
    case UDS_FA:   return FA_D;
    case UDS_VLDL: return VLDL_D;
    default:       return 0.0;
    }
}

/* W_diff, Eq. (S6) */
static real w_diff_of(real l)
{
    if (l >= 1.0) return 0.0;
    if (l <= 0.0) return 1.0;
    return 1.0 + 1.125 * l * log(l) - 1.56034 * l + 0.528155 * l * l + 1.91521 * pow(l, 3) - 2.81903 * pow(l, 4)
           + 0.270788 * pow(l, 5) + 1.10115 * pow(l, 6) - 0.435933 * pow(l, 7);
}
/* W_conv, Eq. (9) */
static real w_conv_of(real l)
{
    if (l >= 1.0) return 0.0;
    return (1.0 - l) * (1.0 - l) * (1.0 + 3.867 * l - 1.907 * l * l - 0.834 * l * l * l) / (1.0 + 1.867 * l - 0.741 * l * l);
}
/* Bernoulli function B(x) = x / (e^x - 1) */
static real bernoulli(real x)
{
    if (fabs(x) < 1.0e-5) return 1.0 - 0.5 * x + x * x / 12.0;
    if (x > 700.0) return 0.0;
    return x / expm1(x);
}

static int has_uds(Thread *t, int i)
{
    return n_uds > i && NNULLP(THREAD_STORAGE(t, SV_UDS_I(i)));
}

typedef struct { wall_pair_t q; real A, hv, ht, phi; } flux_geom_t;

static real normal_distance(cell_t c, Thread *t, face_t f, Thread *tf)
{
    real xc[ND_ND], xf[ND_ND], A[ND_ND], dx[ND_ND];
    C_CENTROID(xc, c, t);
    F_CENTROID(xf, f, tf);
    F_AREA(A, f, tf);
    NV_VV(dx, =, xf, -, xc);
    return fabs(NV_DOT(dx, A)) / NV_MAG(A);
}

static int flux_geometry(cell_t c, Thread *t, flux_geom_t *p, int want)
{
    real A[ND_ND];
    if (!find_wall_pair(c, t, &p->q, want)) return 0;
    F_AREA(A, p->q.fv, p->q.tfv);
    p->A = NV_MAG(A);
    p->hv = normal_distance(p->q.cv, p->q.tv, p->q.fv, p->q.tfv);
    p->ht = normal_distance(p->q.ct, p->q.tt, p->q.ft, p->q.tft);
    p->phi = (p->q.kind == 1) ? C_UDMI(c, t, UDM_PHI) : 0.0;
    return 1;
}

/* Interfacial transport law, Eq. (10), in cell-center form, Eq. (S14); s: 0 O2, 1 VLDL; + lumen -> tissue */
typedef struct { real J, djv, djt, cvw, ctw, jdiff, jconv; } solute_flux_t;

static void interface_flux(const flux_geom_t *p, int s, int i, real jv, solute_flux_t *o)
{
    real cv = C_UDSI(p->q.cv, p->q.tv, i), ct = C_UDSI(p->q.ct, p->q.tt, i);
    real Dv = diffusivity(p->q.cv, p->q.tv, i), Dt = diffusivity(p->q.ct, p->q.tt, i);
    real pp = p->phi * pp_per_phi[s];
    real pm = (s == 0) ? (1.0 - p->phi) * pm_o2 : 0.0;
    real jp = w_conv[s] * jv, ap, bp, a, b, qv, qt, l1, l2, r1, r2, den, pe;
    if (pp > 0.0) { ap = pp * bernoulli(-jp / pp); bp = pp * bernoulli(jp / pp); }
    else          { ap = MAX(jp, 0.0); bp = MAX(-jp, 0.0); }
    a = pm + ap;
    b = pm + bp;
    qv = jv * p->hv / Dv;
    qt = jv * p->ht / Dt;
    l1 = Dv / p->hv * bernoulli(-qv);
    l2 = Dv / p->hv * bernoulli(qv);
    r1 = Dt / p->ht * bernoulli(-qt);
    r2 = Dt / p->ht * bernoulli(qt);
    den = 1.0 + a / l2 + b / r1;
    o->J   = (a * l1 / l2 * cv - b * r2 / r1 * ct) / den;
    o->djv = a * l1 / l2 / den;
    o->djt = -b * r2 / r1 / den;
    /* surface concentrations, Eq. (S13); decomposition, Eq. (11) */
    o->cvw = (l1 * cv - o->J) / l2;
    o->ctw = (o->J + r2 * ct) / r1;
    pe = (pp > 0.0) ? jp / pp : 0.0;
    o->jdiff = (pm + pp * bernoulli(fabs(pe))) * (o->cvw - o->ctw);
    o->jconv = jp * (jv >= 0.0 ? o->cvw : o->ctw);
}

/* Solute dipole, Eq. (4) */
static real solute_dipole(cell_t c, Thread *t, int i, real *dS)
{
    flux_geom_t p;
    solute_flux_t o;
    int s = (i == UDS_PO2) ? 0 : 1, kind, want;
    real vol, src = 0.0;
    *dS = 0.0;
    if (!solute_ready || !is_wall_cell(c, t)) return 0.0;
    kind = wall_kind(c, t);
    vol = C_VOLUME(c, t);
    for (want = 1; want <= 2; want++)
    {
        if (!(kind & want) || !flux_geometry(c, t, &p, want)) continue;
        if (!has_uds(p.q.tv, i) || !has_uds(p.q.tt, i)) continue;
        interface_flux(&p, s, i, want == 1 ? C_UDMI(c, t, UDM_JV) : 0.0, &o);
        if (p.q.own_is_vessel) { *dS -= RHO_PLASMA * p.A * o.djv / vol; src -= RHO_PLASMA * p.A * o.J / vol; }
        else                   { *dS += RHO_PLASMA * p.A * o.djt / vol; src += RHO_PLASMA * p.A * o.J / vol; }
    }
    return src;
}

/* Hemoglobin binding-release, Eq. (S15) */
static real hb_release(real pO2, real b, real H, real *x_out, real *free_out)
{
    real x = pow(MAX(pO2, 0.0) / HB_P50, HB_N_HILL), bb = MAX(b, 0.0), freeHb = MAX(MAX(H, HCT_MIN) - HCT_0 * bb, 0.0);
    *x_out = x;
    *free_out = freeHb;
    return HB_C0 * HB_K_DISS * (HCT_0 * bb - freeHb * x);
}

/* Intracellular lipid pools, Eqs. (15)-(16), (S16)-(S17); returns the VLDL export rate */
static real lipid_pools(real pO2, real fa, real vldl, real *U, real *tg, real *fac, real *dexp_dc, real *dU_dfa)
{
    real p = MAX(pO2, 0.0), C = MAX(fa, 0.0), V = MAX(vldl, 0.0);
    real u = LIP_VMAX_UP * C / (LIP_KM_UP + C);
    real beta = LIP_K_OXID * p / (LIP_K_OXID_HALF + p);
    real kex = LIP_K_EX * k_i / (k_i + V);
    real den = 3.0 * LIP_K_FOR * kex + beta * (LIP_K_BACK + kex);
    real t = (den > 0.0) ? LIP_K_FOR * u / den : 0.0;
    *U = u;
    *tg = t;
    *fac = (den > 0.0) ? u * (LIP_K_BACK + kex) / den : 0.0;
    *dU_dfa = LIP_VMAX_UP * LIP_KM_UP / ((LIP_KM_UP + C) * (LIP_KM_UP + C));
    *dexp_dc = (den > 0.0) ? LIP_K_FOR * u * beta * LIP_K_BACK / (den * den) * (-LIP_K_EX * k_i / ((k_i + V) * (k_i + V))) : 0.0;
    return kex * t;
}

/* Hepatocyte cells: tissue cells other than wall-adjacent cells */
static int is_hepatocyte_cell(cell_t c, Thread *t)
{
    return IS_TISSUE(THREAD_ID(t)) && !is_wall_cell(c, t);
}

/* Linearization only: fluid-dipole sink added to dS; no effect on the converged solution */
static real sink_derivative(cell_t c, Thread *t)
{
    real sm;
    if (!(wall_kind(c, t) & 1)) return 0.0;
    sm = C_UDMI(c, t, UDM_KMASS) * C_UDMI(c, t, UDM_JV);
    if (IS_TISSUE(THREAD_ID(t))) sm = -sm;
    return MIN(sm, 0.0);
}


/* ==================================================================
 * Solute hooks
 * ================================================================== */
DEFINE_UDS_FLUX(uds_flux, f, t, i)
{
    int id = THREAD_ID(t);
    if (IS_WALL_FACE(id)) return 0.0;
    if (NULLP(THREAD_STORAGE(t, SV_FLUX))) return 0.0;
    if (i == UDS_PO2 && NNULLP(THREAD_T0(t)) && IS_VESSEL(THREAD_ID(THREAD_T0(t))))
        return kappa() * F_FLUX(f, t);
    return F_FLUX(f, t);
}

DEFINE_DIFFUSIVITY(uds_diffusivity, c, t, i)
{
    return RHO_PLASMA * diffusivity(c, t, i);
}

/* Lumen pO2, Eq. (13) */
DEFINE_SOURCE(lumen_po2_source, c, t, dS, eqn)
{
    real s = 0.0, ds_dip, x, freeHb, p, rel;
    dS[eqn] = 0.0;
    if (!IS_VESSEL(THREAD_ID(t)) || !has_uds(t, UDS_HCT) || !has_uds(t, UDS_B)) return 0.0;
    p = C_UDSI(c, t, UDS_PO2);
    rel = hb_release(p, C_UDSI(c, t, UDS_B), C_UDSI(c, t, UDS_HCT), &x, &freeHb);
    s = RHO_PLASMA * rel / alpha_plasma();
    if (p > 0.0) dS[eqn] = -RHO_PLASMA * HB_C0 * HB_K_DISS * freeHb * HB_N_HILL * x / p / alpha_plasma();
    if (solute_ready) { s += solute_dipole(c, t, UDS_PO2, &ds_dip); dS[eqn] += ds_dip; }
    dS[eqn] += kappa() * sink_derivative(c, t);
    return s;
}

/* Bound O2, Eq. (14) */
DEFINE_SOURCE(lumen_b_source, c, t, dS, eqn)
{
    real x, freeHb, rel;
    dS[eqn] = 0.0;
    if (!IS_VESSEL(THREAD_ID(t)) || !has_uds(t, UDS_HCT) || !has_uds(t, UDS_PO2)) return 0.0;
    rel = hb_release(C_UDSI(c, t, UDS_PO2), C_UDSI(c, t, UDS_B), C_UDSI(c, t, UDS_HCT), &x, &freeHb);
    dS[eqn] = -RHO_PLASMA * HB_K_DISS * (1.0 + (freeHb > 0.0 ? x : 0.0)) + sink_derivative(c, t);
    return -RHO_PLASMA * rel / (HB_C0 * HCT_0);
}

/* Hematocrit */
DEFINE_SOURCE(hct_source, c, t, dS, eqn)
{
    dS[eqn] = IS_VESSEL(THREAD_ID(t)) ? sink_derivative(c, t) : 0.0;
    return 0.0;
}

/* Tissue pO2, Eq. (13): M(pO2) and solute dipole */
DEFINE_SOURCE(tissue_po2_source, c, t, dS, eqn)
{
    real s = 0.0, ds_dip;
    dS[eqn] = 0.0;
    if (!IS_TISSUE(THREAD_ID(t))) return 0.0;
    if (is_hepatocyte_cell(c, t))
    {
        real p = MAX(C_UDSI(c, t, UDS_PO2), 0.0), den = O2_KM + p;
        s = -RHO_PLASMA * O2_M0 * p / (den * alpha_plasma());
        dS[eqn] = -RHO_PLASMA * O2_M0 * O2_KM / (den * den * alpha_plasma());
    }
    if (solute_ready) { s += solute_dipole(c, t, UDS_PO2, &ds_dip); dS[eqn] += ds_dip; }
    dS[eqn] += sink_derivative(c, t);
    return s;
}

/* Extracellular FA: uptake; wall value carried by the filtered plasma */
DEFINE_SOURCE(tissue_fa_source, c, t, dS, eqn)
{
    dS[eqn] = 0.0;
    if (!IS_TISSUE(THREAD_ID(t)) || !solute_ready) return 0.0;
    if (is_hepatocyte_cell(c, t))
    {
        real U, tg, fac, de, du;
        if (!has_uds(t, UDS_PO2) || !has_uds(t, UDS_VLDL)) return 0.0;
        lipid_pools(C_UDSI(c, t, UDS_PO2), C_UDSI(c, t, UDS_FA), C_UDSI(c, t, UDS_VLDL), &U, &tg, &fac, &de, &du);
        dS[eqn] = -RHO_PLASMA * du;
        return -RHO_PLASMA * U;
    }
    {
        real sm, jv, n_lt[ND_ND];
        if (!flow_ready || !fluid_dipole(c, t, &sm, &jv, n_lt)) return 0.0;
        if (sm > 0.0) return sm * FA_C_WALL;
        dS[eqn] = sm;
        return sm * C_UDSI(c, t, UDS_FA);
    }
}

/* VLDL: hepatocyte export and solute dipole */
DEFINE_SOURCE(vldl_source, c, t, dS, eqn)
{
    real s = 0.0, ds_dip;
    dS[eqn] = 0.0;
    if (!solute_ready) return 0.0;
    if (is_hepatocyte_cell(c, t) && has_uds(t, UDS_PO2) && has_uds(t, UDS_FA))
    {
        real U, tg, fac, de, du;
        s = RHO_PLASMA * lipid_pools(C_UDSI(c, t, UDS_PO2), C_UDSI(c, t, UDS_FA), C_UDSI(c, t, UDS_VLDL),
                                     &U, &tg, &fac, &de, &du);
        dS[eqn] = RHO_PLASMA * de;
    }
    s += solute_dipole(c, t, UDS_VLDL, &ds_dip);
    dS[eqn] += ds_dip + sink_derivative(c, t);
    return s;
}


/* ==================================================================
 * Solute on-demand functions
 * ================================================================== */
DEFINE_ON_DEMAND(init_solutes)
{
    real v[NUM_SOLUTE_PAR] = {0.0};
    real D[2];
    int s;
#if !RP_NODE
    const char *names[NUM_SOLUTE_PAR] = {"wd/pm-o2", "wd/k-i"};
    int k;
    for (k = 0; k < NUM_SOLUTE_PAR; k++) v[k] = RP_Get_Real(names[k]);
#endif
    host_to_node_real(v, NUM_SOLUTE_PAR);
    pm_o2 = v[0]; k_i = v[1];
    D[0] = O2_D_PLASMA;
    D[1] = VLDL_D;
    for (s = 0; s < 2; s++)
    {
        real l = 2.0 * (s == 0 ? O2_RS : VLDL_RS) / fen_d;
        w_diff[s] = w_diff_of(l);
        w_conv[s] = w_conv_of(l);
        /* P_p / phi_face, Eq. (8) */
        pp_per_phi[s] = (w_diff[s] > 0.0) ? 4.0 * D[s] / (PI_CONST * fen_d * (1.0 + 4.0 * FEN_LF / (PI_CONST * fen_d * w_diff[s]))) : 0.0;
    }
    solute_ready = (pm_o2 >= 0.0 && k_i > 0.0
                && fen_d > 0.0 && n_uds >= NUM_UDS_USED && n_udm >= NUM_UDM_USED && phi_loaded);
    Message0("init_solutes ready=%d\n", solute_ready);
}

/* Intracellular TG in hepatocyte cells */
DEFINE_ON_DEMAND(compute_tg)
{
#if !RP_HOST
    Thread *tt = Lookup_Thread(Get_Domain(1), TISSUE_ZONE_ID);
    cell_t c;
    real tgv = 0.0, vol = 0.0;
    if (!solute_ready || NULLP(tt) || !has_uds(tt, UDS_VLDL) || !has_uds(tt, UDS_FA) || !has_uds(tt, UDS_PO2))
    {
        Message0("compute_tg ERROR not ready\n");
        return;
    }
    begin_c_loop_int(c, tt)
    {
        real U, tg = 0.0, fac, de, du;
        if (is_hepatocyte_cell(c, tt))
        {
            lipid_pools(C_UDSI(c, tt, UDS_PO2), C_UDSI(c, tt, UDS_FA), C_UDSI(c, tt, UDS_VLDL), &U, &tg, &fac, &de, &du);
            tgv += tg * C_VOLUME(c, tt); vol += C_VOLUME(c, tt);
        }
        C_UDMI(c, tt, UDM_TG) = tg;
    }
    end_c_loop_int(c, tt)
    tgv = PRF_GRSUM1(tgv); vol = PRF_GRSUM1(vol);
    Message0("compute_tg TG_mean=%.9e mol/m3\n", vol > 0.0 ? tgv / vol : 0.0);
#endif
}
