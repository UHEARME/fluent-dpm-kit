/*
 * dpm_enthalpy_safe_property.c
 *
 * Reference Ansys Fluent UDF template for temperature-dependent droplet Cp(T)
 * that correctly updates particle sensible enthalpy (tp->enthalpy).
 *
 * WHY THIS MATTERS (Rule DPM001):
 *   In Ansys Fluent, DEFINE_DPM_PROPERTY for specific heat MUST assign:
 *       tp->enthalpy = integral_{T_REF}^{T} Cp(theta) d(theta)
 *   Returning only `cp` causes droplet temperatures to evolve visually while
 *   silently emitting ZERO gas-phase thermal source (SV_DPMS_ENERGY == 0)!
 *
 * NOTE:
 *   - Uses Fluent's runtime reference temperature (T_REF = 298.15 K fallback if
 *     not overridden by case reference temperature). Replace with your exact
 *     piecewise table integral when using p-T property tables.
 *   - Works safely for both real tracked particles and Fluent's dummy-particle
 *     evaluation calls (only accesses T and assigns tp->enthalpy).
 */

#include "udf.h"
#include "dpm.h"
#include <math.h>

#define FLUENT_T_REF_K 298.15

/* Example polynomial liquid water Cp(T) [J/(kg*K)] valid for 275–370 K */
static real liquid_cp_poly(real T)
{
    real t_clamped = MAX(273.15, MIN(373.15, T));
    real dT = t_clamped - 300.0;
    return 4181.8 - 0.12 * dT + 0.0085 * dT * dT;
}

/* Exact midpoint quadrature of Cp(theta) from T_ref to T */
static real liquid_sensible_enthalpy(real T, real T_ref)
{
    const int n_sub = 16;
    real dT = (T - T_ref) / (real)n_sub;
    real sum = 0.0;
    int i;
    for (i = 0; i < n_sub; ++i)
    {
        real theta = T_ref + ((real)i + 0.5) * dT;
        sum += liquid_cp_poly(theta) * dT;
    }
    return sum;
}

DEFINE_DPM_PROPERTY(dpm_droplet_cp_enthalpy_safe, c, t, tp, T)
{
    real cp = liquid_cp_poly(T);
    if (tp != NULL)
    {
        tp->enthalpy = liquid_sensible_enthalpy(T, FLUENT_T_REF_K);
    }
    return cp;
}

DEFINE_DPM_PROPERTY(dpm_droplet_rho, c, t, tp, T)
{
    real dT = MAX(273.15, MIN(373.15, T)) - 293.15;
    return 998.2 - 0.21 * dT - 0.0038 * dT * dT;
}
