/*
 * Invariant reporting: what Cost.sanity_check() would have said, asked everywhere.
 *
 * The reference checks beta <= d and eta <= d in Cost.sanity_check (estimator/cost.py), but only
 * the primal attacks and DualHybrid.__call__ call it; plain dual(), coded-BKW, Arora-GB and the
 * dense sublattice attack never do, so a reported cost from those can rest on a block size
 * larger than the lattice it runs in. Two more conditions have no check anywhere: coded-BKW
 * clamps a negative ntop to zero, which hides a split covering more coordinates than the secret
 * has, and the dense sublattice attack averages block sizes over the cases where it succeeds
 * without reporting how much probability it never accounted for.
 *
 * None of this alters an estimate. lest reproduces the reference including where the reference
 * does not look; this says where that is, for a caller who wants to know.
 */
#include "internal.h"

int64_t le_bkw_coords_over_n(const le_params *p, const le_cost *c)
{
    if (!p || !c || c->t1 < 0 || c->b < 0 || c->n_cod < 0 || c->n_test < 0) return 0;
    /* t1 * b is bounded by n in the reference (CodedBKW.t1 clamps it), so this cannot overflow
     * for any n that le_params_validate accepts */
    int64_t used = c->t1 * c->b + c->n_cod + c->n_test;
    return used > p->n ? used - p->n : 0;
}

uint32_t le_invariants(const le_params *p, const le_cost *c)
{
    uint32_t w = 0;
    if (!c) return 0;        /* p may be NULL: SIS has no LWE instance, so the two checks that
                              * need one are skipped and the rest still apply */

    /* an attack that does not apply has no configuration to be wrong */
    if (c->rop == INFINITY) return 0;

    /* Cost.sanity_check, for the paths that never call it. beta_real is the dense sublattice
     * attack's average block size, which is not an integer and leaves beta unset. */
    double beta = c->beta >= 0 ? (double)c->beta : c->beta_real;
    if (!isnan(beta) && c->d >= 0 && beta > (double)c->d) w |= LE_INV_BETA_GT_D;
    if (c->eta >= 0 && c->d >= 0 && c->eta > c->d) w |= LE_INV_ETA_GT_D;

    /*
     * coded-BKW splits the n secret coordinates into t1 plain steps of b, ncod coded, ntest
     * hypothesis-tested and ntop guessed. The reference takes
     * ntop = max(n - ncod - ntest - t1 b, 0), so a split that runs past n is reported as
     * ntop = 0 and the cost is charged for fewer coordinates than it uses.
     */
    if (p && le_bkw_coords_over_n(p, c) > 0) w |= LE_INV_BKW_COORDS;

    /*
     * The dense sublattice attack walks block sizes upwards accumulating
     * average_beta += beta * remaining * P, and stops once `remaining`, the probability that no
     * block size so far has found the sublattice, falls below 0.001. Where it instead runs out
     * of block sizes, the weights sum to 1 - remaining rather than 1: the average is conditioned
     * on success, and the attack's failure probability is left out of the cost.
     */
    if (!isnan(c->dsd_remaining) && c->dsd_remaining >= 0.001) w |= LE_INV_DSD_RESIDUAL;

    return w;
}

const char *le_invariant_text(uint32_t bit)
{
    switch (bit) {
    case LE_INV_BETA_GT_D:
        return "block size exceeds the lattice dimension (beta > d)";
    case LE_INV_ETA_GT_D:
        return "SVP dimension exceeds the lattice dimension (eta > d)";
    case LE_INV_BKW_COORDS:
        return "coded-BKW splits more coordinates than the secret has (t1*b + #cod + #test > n)";

    case LE_INV_DSD_RESIDUAL:
        return "dense sublattice: the average block size leaves out the failure probability";
    default:
        return NULL;
    }
}
