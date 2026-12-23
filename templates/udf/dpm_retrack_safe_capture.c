/*
 * dpm_retrack_safe_capture.c
 *
 * Reference MPI-parallel Ansys Fluent UDF for unsteady two-way DPM droplet wall
 * capture accounting that stays exact across inner-iteration re-tracking.
 *
 * WHY THIS MATTERS (Rule DPM002 & MPI001):
 *   During unsteady two-way DPM, Fluent re-tracks the same physical step across
 *   multiple inner iterations. Naive `captured_mass += TP_MASS(p) * TP_N(p)`
 *   inside DEFINE_DPM_BC double-counts particles and keeps aborted trajectories.
 *
 * DESIGN:
 *   1. Buffer hits for the current (N_TIME, N_ITER) trial only; reset the trial
 *      buffer automatically whenever Fluent starts a new inner tracking pass.
 *   2. Deduplicate hits within a trial by (injection, TP_ID, TP_TIME_OF_BIRTH).
 *   3. Commit cumulative captured mass & enthalpy ONCE inside DEFINE_EXECUTE_AT_END
 *      only when physical CURRENT_TIME advances, using MPI PRF_GRSUM1 reduction.
 */

#include "udf.h"
#include "dpm.h"
#include <stdlib.h>
#include <math.h>

#define DROPLET_CP_REF 4182.0
#define DROPLET_T_REF  298.15

typedef struct {
    Injection *injection;
    long long id;
    real birth;
    real mass;
    real enthalpy;
} TrialCapture;

static TrialCapture *g_trial = NULL;
static size_t g_trial_len = 0;
static size_t g_trial_cap = 0;
static int g_trial_step = -1;
static int g_trial_iter = -1;

static real g_committed_mass = 0.0;
static real g_committed_enthalpy = 0.0;
static real g_last_commit_time = -1.0;

static void reset_trial_if_new_pass(void)
{
    if (g_trial_step != N_TIME || g_trial_iter != N_ITER)
    {
        g_trial_step = N_TIME;
        g_trial_iter = N_ITER;
        g_trial_len = 0;
    }
}

DEFINE_DPM_BC(dpm_retrack_safe_wall_capture, tp, t, f, normal, dim)
{
#if !RP_HOST
    size_t i;
    Injection *inj = TP_INJECTION(tp);
    long long pid = (long long)TP_ID(tp);
    real birth = TP_TIME_OF_BIRTH(tp);
    real mass = TP_MASS(tp) * TP_N(tp);
    real enthalpy = mass * DROPLET_CP_REF * (TP_T(tp) - DROPLET_T_REF);

    reset_trial_if_new_pass();

    for (i = 0; i < g_trial_len; ++i)
    {
        if (g_trial[i].injection == inj && g_trial[i].id == pid && fabs(g_trial[i].birth - birth) < 1.e-12)
        {
            g_trial[i].mass = mass;
            g_trial[i].enthalpy = enthalpy;
            MARK_TP(tp, P_FL_TRAPPED);
            MARK_TP(tp, P_FL_REMOVED);
            return PATH_END;
        }
    }

    if (g_trial_len == g_trial_cap)
    {
        size_t next_cap = g_trial_cap ? g_trial_cap * 2 : 64;
        TrialCapture *grown = (TrialCapture *)realloc(g_trial, next_cap * sizeof(*grown));
        if (!grown)
        {
            Error("dpm_retrack_safe_wall_capture: memory allocation failed\n");
            return PATH_ABORT;
        }
        g_trial = grown;
        g_trial_cap = next_cap;
    }

    g_trial[g_trial_len].injection = inj;
    g_trial[g_trial_len].id = pid;
    g_trial[g_trial_len].birth = birth;
    g_trial[g_trial_len].mass = mass;
    g_trial[g_trial_len].enthalpy = enthalpy;
    g_trial_len++;

    MARK_TP(tp, P_FL_TRAPPED);
    MARK_TP(tp, P_FL_REMOVED);
#endif
    return PATH_END;
}

DEFINE_EXECUTE_AT_END(dpm_commit_step_capture)
{
    real step_mass = 0.0;
    real step_enthalpy = 0.0;
    real t_now = CURRENT_TIME;

    /* Guard against duplicate commit at the same physical time */
    if (t_now <= g_last_commit_time + 1.e-12)
    {
        return;
    }

#if !RP_HOST
    if (g_trial_step == N_TIME)
    {
        size_t i;
        for (i = 0; i < g_trial_len; ++i)
        {
            step_mass += g_trial[i].mass;
            step_enthalpy += g_trial[i].enthalpy;
        }
    }
#if RP_NODE
    step_mass = PRF_GRSUM1(step_mass);
    step_enthalpy = PRF_GRSUM1(step_enthalpy);
#endif
#endif
    node_to_host_real_2(step_mass, step_enthalpy);

    g_committed_mass += step_mass;
    g_committed_enthalpy += step_enthalpy;
    g_last_commit_time = t_now;

    Message0("DPM_CAPTURE_COMMIT t=%.6f step_mass=%.6e cum_mass=%.6e cum_H=%.6e\n",
             t_now, step_mass, g_committed_mass, g_committed_enthalpy);
}
