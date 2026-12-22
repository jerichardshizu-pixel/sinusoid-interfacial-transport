#pragma once
#include "udf.h"   /* IWYU pragma: keep */
#include <math.h>

/* ============================================================
 * wall_dipole.h -- interfacial transport model of the fenestrated liver sinusoid (Ansys Fluent UDF)
 * ============================================================ */

/* ---------------- Values for Sinusoid 1 ---------------- */
#define VESSEL_ZONE_ID       5
#define TISSUE_ZONE_ID       6
#define FEN_WALL_LUMEN_ID    4                  /* fenestrated wall, lumen side  */
#define FEN_WALL_TISSUE_ID   8                  /* fenestrated wall, tissue side */
#define SIDE_WALL_LUMEN_ID   3
#define SIDE_WALL_TISSUE_ID  20
#define SIDE_OUTLET_R        3.5e-6             /* lumped branch radius [m] */
#define SIDE_OUTLET_L        2.089953e-4        /* lumped branch length [m] */
#define HALF_DOMAIN_FACTOR   2.0                /* symmetric half domain */

#define IS_TISSUE(ZoneID)  ((ZoneID) == TISSUE_ZONE_ID)
#define IS_VESSEL(ZoneID)  ((ZoneID) == VESSEL_ZONE_ID)
#define IS_WALL_FACE(id)   ((id) == FEN_WALL_LUMEN_ID || (id) == FEN_WALL_TISSUE_ID \
                            || (id) == SIDE_WALL_LUMEN_ID || (id) == SIDE_WALL_TISSUE_ID)

/* ---------------- UDM layout ---------------- */
enum udm_index
{
    UDM_NX    = 0,  /* unit normal out of the cell through its wall face */
    UDM_NY    = 1,
    UDM_NZ    = 2,
    UDM_KMASS = 3,  /* -rho A_f / V_cell [kg m^-4]; marks a wall-adjacent cell */
    UDM_JV    = 4,  /* trans-wall volume flux J_v [m/s], + lumen -> tissue */
    UDM_LP    = 5,  /* L_p of the facet [m Pa^-1 s^-1] */
    UDM_PHI   = 6,  /* phi_face */
    UDM_KIND  = 7,
    UDM_TG    = 8   /* intracellular TG [mol m^-3] */
};
#define NUM_UDM_USED         9

/* ---------------- UDS layout ---------------- */
#define UDS_PO2              0                  /* pO2 [Pa] */
#define UDS_B                1                  /* bound O2, C_b / (C0 H0) [-] */
#define UDS_HCT              2                  /* hematocrit [-] */
#define UDS_FA               3                  /* extracellular FA [mol m^-3] */
#define UDS_VLDL             4                  /* VLDL, TG equivalent [mol m^-3] */
#define NUM_UDS_USED         5

/* ---------------- Physical constants (SI) ---------------- */
#define RHO_PLASMA           1025.0
#define MU_PLASMA            1.2e-3
#define FEN_LF               165e-9
#define HCT_0                0.2                /* inlet hematocrit */
#define SIDE_OUTLET_MU       1.97e-3
#define SIDE_OUTLET_RHO      1040.0
#define P_CV                 (3.0 * 133.32237)  /* [Pa] */
#define SIDE_OUTLET_RELAX    0.2

/* ---------------- Numerical constants ---------------- */
#define KMASS_THRESHOLD      (-1.0e-10)
#define NUM_FLOW_PAR         3
#define PHI_TABLE_DEFAULT    "phi_table.csv"
#define PHI_MATCH_TOL        1.0e-11
#define PI_CONST             3.14159265358979323846

/* ---------------- Blood viscosity, Eq. (12) ---------------- */
static inline real quemada_viscosity(real Hc, real gamma_dot)
{
    if (Hc <= 0.0) return MU_PLASMA;
    real gd = (gamma_dot > 0.0 && gamma_dot == gamma_dot) ? gamma_dot : 0.0;
    real Hc_p = (Hc >= 0.25) ? Hc : 0.25;
    real k0   = 25.608*Hc_p*Hc_p - 35.091*Hc_p + 14.981;
    real kinf = 1.3125*Hc_p*Hc_p - 2.3001*Hc_p + 2.6884;
    real gc   = 30.443*Hc_p*Hc_p - 13.528*Hc_p + 1.49;
    real s   = sqrt(gd / gc);
    real k   = (k0 + kinf*s) / (1.0 + s);
    real den = 1.0 - 0.5 * k * Hc;
    if (den <= 1.0e-6) return MU_PLASMA;
    return MU_PLASMA / (den * den);
}
