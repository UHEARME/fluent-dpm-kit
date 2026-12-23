/*
 * dpm_volume_displacement_skeleton.c
 *
 * Reference skeleton for UDM-based droplet effective-volume displacement sources
 * in gas-droplet two-phase Fluent simulations, adhering to:
 *   - Rule UDF001: Multi-line DEFINE_SOURCE formatting safe for Linux udf_names.c
 *   - Single-commit-per-timestep occupancy history guard (prevents Step-2 double source)
 *   - MPI-safe cell loops (begin_c_loop_int) and node-to-host reductions
 *
 * UDM layout (allocate >= 4 slots before initialization):
 *   UDM 0: chi_curr  (current cell droplet volume fraction)
 *   UDM 1: chi_prev  (previous accepted physical step droplet volume fraction)
 *   UDM 2: src_mass  (gas-phase effective displacement mass source, kg/(m^3*s))
 *   UDM 3: src_ener  (gas-phase effective displacement energy source, W/m^3)
 */

#include "udf.h"
#include "dpm.h"
#include <math.h>

#define UDM_CHI_CURR 0
#define UDM_CHI_PREV 1
#define UDM_SRC_MASS 2
#define UDM_SRC_ENER 3
#define DROPLET_RHO  997.0
#define MAX_CHI_CAP  0.35

static real g_occ_last_commit_t = -1.0;

DEFINE_INIT(dpm_occ_init, domain)
{
#if !RP_HOST
    Thread *t;
    cell_t c;
    thread_loop_c(t, domain)
    {
        if (!FLUID_THREAD_P(t))
            continue;
        begin_c_loop_int(c, t)
        {
            C_UDMI(c, t, UDM_CHI_CURR) = 0.0;
            C_UDMI(c, t, UDM_CHI_PREV) = 0.0;
            C_UDMI(c, t, UDM_SRC_MASS) = 0.0;
            C_UDMI(c, t, UDM_SRC_ENER) = 0.0;
        }
        end_c_loop_int(c, t)
    }
#endif
    g_occ_last_commit_t = -1.0;
}

DEFINE_ADJUST(dpm_occ_adjust, domain)
{
#if !RP_HOST
    Thread *t;
    cell_t c;
    real dt = CURRENT_TIMESTEP;
    if (dt <= 1.e-12)
        return;

    thread_loop_c(t, domain)
    {
        if (!FLUID_THREAD_P(t))
            continue;
        begin_c_loop_int(c, t)
        {
            real chi = 0.0;
            real chi_prev = C_UDMI(c, t, UDM_CHI_PREV);
            if (NNULLP(THREAD_STORAGE(t, SV_DPMS_CONCENTRATION)))
            {
                chi = MIN(MAX_CHI_CAP, MAX(0.0, C_STORAGE_R(c, t, SV_DPMS_CONCENTRATION) / DROPLET_RHO));
            }
            C_UDMI(c, t, UDM_CHI_CURR) = chi;
            /* Effective displacement source proportional to d(chi)/dt */
            C_UDMI(c, t, UDM_SRC_MASS) = C_R(c, t) * (chi - chi_prev) / dt;
            C_UDMI(c, t, UDM_SRC_ENER) = C_UDMI(c, t, UDM_SRC_MASS) * C_H(c, t);
        }
        end_c_loop_int(c, t)
    }
#endif
}

DEFINE_EXECUTE_AT_END(dpm_occ_commit)
{
    real t_now = CURRENT_TIME;
    if (t_now <= g_occ_last_commit_t + 1.e-12)
    {
        return;
    }

#if !RP_HOST
    Domain *domain = Get_Domain(1);
    Thread *t;
    cell_t c;
    thread_loop_c(t, domain)
    {
        if (!FLUID_THREAD_P(t))
            continue;
        begin_c_loop_int(c, t)
        {
            C_UDMI(c, t, UDM_CHI_PREV) = C_UDMI(c, t, UDM_CHI_CURR);
        }
        end_c_loop_int(c, t)
    }
#endif
    g_occ_last_commit_t = t_now;
}

/* Multi-line DEFINE_SOURCE declarations (Rule UDF001) safe for Linux udf_names.c */
DEFINE_SOURCE(dpm_occ_mass_source, c, t, dS, eqn)
{
    dS[eqn] = 0.0;
    return C_UDMI(c, t, UDM_SRC_MASS);
}

DEFINE_SOURCE(dpm_occ_energy_source, c, t, dS, eqn)
{
    dS[eqn] = 0.0;
    return C_UDMI(c, t, UDM_SRC_ENER);
}
