/* LWE.estimate() and LWE.estimate.rough(): estimator/lwe.py */
#include "internal.h"
#include "compat.h"

#include <stdio.h>
#include <string.h>

typedef le_result (*attack_fn)(const le_params *);

/* attacks of LWE.estimate() under the MATZOV (default) and ADPS16 cost models */
static le_result usvp(const le_params *p) { return le_primal_usvp(p, LE_RC_MATZOV); }
static le_result bdd(const le_params *p) { return le_primal_bdd(p, LE_RC_MATZOV); }
static le_result bdd_hybrid(const le_params *p) { return le_primal_hybrid(p, LE_RC_MATZOV, false, false); }
static le_result bdd_mitm_hybrid(const le_params *p) { return le_primal_hybrid(p, LE_RC_MATZOV, true, true); }
static le_result dual(const le_params *p) { return le_dual(p, LE_RC_MATZOV); }
static le_result dual_hybrid(const le_params *p) { return le_dual_hybrid(p, LE_RC_MATZOV); }
static le_result usvp_a(const le_params *p) { return le_primal_usvp(p, LE_RC_ADPS16); }
static le_result bdd_a(const le_params *p) { return le_primal_bdd(p, LE_RC_ADPS16); }
static le_result bdd_hybrid_a(const le_params *p) { return le_primal_hybrid(p, LE_RC_ADPS16, false, false); }
static le_result bdd_mitm_hybrid_a(const le_params *p) { return le_primal_hybrid(p, LE_RC_ADPS16, true, true); }
static le_result dual_a(const le_params *p) { return le_dual(p, LE_RC_ADPS16); }
static le_result dual_hybrid_a(const le_params *p) { return le_dual_hybrid(p, LE_RC_ADPS16); }
static le_result rough_usvp(const le_params *p) { return le_primal_usvp(p, LE_RC_ADPS16); }
static le_result rough_dual_hybrid(const le_params *p) { return le_dual_hybrid(p, LE_RC_ADPS16); }

typedef struct {
    const le_params *p;
    le_estimate_result *out;
    attack_fn fn[LE_MAX_ATTACKS];
    int next;
    le_mutex lock;
} job;

static void *worker(void *arg)
{
    job *j = arg;
    for (;;) {
        le_mutex_lock(&j->lock);
        int i = j->next++;
        le_mutex_unlock(&j->lock);
        if (i >= j->out->n) return NULL;
        double t0 = le_now();
        j->out->e[i].result = j->fn[i](j->p);
        j->out->e[i].seconds = le_now() - t0;
    }
}

static bool denied(const char *deny, const char *name)
{
    if (!deny) return false;
    size_t len = strlen(name);
    for (const char *s = deny; *s;) {
        const char *end = strchr(s, ',');
        size_t n = end ? (size_t)(end - s) : strlen(s);
        if (n == len && !strncmp(s, name, n)) return true;
        if (!end) break;
        s = end + 1;
    }
    return false;
}

static void add(job *j, const char *deny, const char *name, attack_fn fn)
{
    if (denied(deny, name)) return;
    int i = j->out->n++;
    j->out->e[i].name = name;
    j->fn[i] = fn;
}

static const le_result *find(const le_estimate_result *r, const char *name)
{
    for (int i = 0; i < r->n; i++)
        if (!strcmp(r->e[i].name, name) && r->e[i].result.status != LE_ERROR) return &r->e[i].result;
    return NULL;
}

int le_estimate(const le_params *params, const le_estimate_opts *opts, le_estimate_result *out)
{
    le_params p = *params;
    memset(out, 0, sizeof *out);
    const char *bad = le_params_prepare(&p);
    if (bad) {
        snprintf(out->error, sizeof out->error, "%s", bad);
        return -1;
    }

    job j;
    memset(&j, 0, sizeof j);
    j.p = &p;
    j.out = out;
    const char *deny = opts ? opts->deny : NULL;
    if (opts && opts->rough) {
        add(&j, deny, "usvp", rough_usvp);
        add(&j, deny, "dual_hybrid", rough_dual_hybrid);
        /* Arora-GB only for bounded noise with at least n^2 samples */
        if (p.m > (double)p.n * (double)p.n && p.Xe.hi - p.Xe.lo < INFINITY)
            add(&j, deny, "arora-gb", le_arora_gb_bounded);
    } else {
        /* the order of LWE.estimate(), which is also the order it prints in */
        bool a = opts && opts->model == LE_RC_ADPS16;
        add(&j, deny, "arora-gb", le_arora_gb);     /* these two do not use the cost model */
        add(&j, deny, "bkw", le_coded_bkw);
        add(&j, deny, "usvp", a ? usvp_a : usvp);
        add(&j, deny, "bdd", a ? bdd_a : bdd);
        add(&j, deny, "bdd_hybrid", a ? bdd_hybrid_a : bdd_hybrid);
        add(&j, deny, "bdd_mitm_hybrid", a ? bdd_mitm_hybrid_a : bdd_mitm_hybrid);
        add(&j, deny, "dual", a ? dual_a : dual);
        add(&j, deny, "dual_hybrid", a ? dual_hybrid_a : dual_hybrid);
    }

    int jobs = opts && opts->jobs > 1 ? opts->jobs : 1;
    if (jobs > out->n) jobs = out->n;
    le_mutex_init(&j.lock);
    if (jobs <= 1) {
        worker(&j);
    } else {
        le_thread th[LE_MAX_ATTACKS];
        int started = 0;
        /* index by `started`, so a failed create leaves no gap in the handles to join */
        for (int t = 0; t < jobs; t++)
            if (le_thread_create(&th[started], worker, &j) == 0) started++;
        if (started == 0) worker(&j);
        for (int t = 0; t < started; t++) le_thread_join(th[t]);
    }
    le_mutex_destroy(&j.lock);

    /* what LWE.estimate() prints: finite costs, and a hybrid only if it beats its plain version */
    out->best = -1;
    for (int i = 0; i < out->n; i++) {
        le_estimate_entry *e = &out->e[i];
        e->shown = e->result.status == LE_OK;
        if (e->shown && !(opts && opts->rough)) {
            const le_result *base = !strcmp(e->name, "bdd_hybrid") ? find(out, "bdd")
                                  : !strcmp(e->name, "bdd_mitm_hybrid") ? find(out, "bdd_hybrid") : NULL;
            if (base && base->cost.rop <= e->result.cost.rop) e->shown = false;
        }
        if (e->result.status == LE_OK && (out->best < 0 || e->result.cost.rop < out->e[out->best].result.cost.rop))
            out->best = i;
    }
    return 0;
}
