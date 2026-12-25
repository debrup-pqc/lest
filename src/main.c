/*
 * lest: LWE, NTRU and SIS security estimates, a port of malb/lattice-estimator.
 *
 *   lest estimate [--rough] [--corrected] [--json] [--check-invariants] [--deny a,b] [--jobs N] [parameters]
 *       All attacks of LWE.estimate() (or LWE.estimate.rough()) per parameter set, printed like
 *       the reference, with the cheapest attack marked. Parameters come from stdin as JSON
 *       lines, or from options:
 *           --n 1024 --q 12289 [--m oo] --Xs Ternary --Xe DiscreteGaussian:3.19
 *       Distributions: Binary, Ternary, DiscreteGaussian:s, CenteredBinomial:eta,
 *       Uniform:a:b, UniformMod:q, SparseTernary:p:m, TUniform:b.
 *       --corrected replaces the reference's numerical defects by accurate computation
 *       (see le_set_corrected in include/lest.h); the default reproduces the reference.
 *       --check-invariants reports conditions the reference does not check (src/invariants.c);
 *       it never changes an estimate.
 *
 *   lest ntru [--json] [--cost-model M] [--corrected] [--check-invariants] [--deny a,b] [--jobs N] [--attacks a,b]
 *            [--n N --q Q --Xs DIST --Xe DIST [--type matrix|circulant|fixed]]
 *       NTRU.estimate(): usvp, dsd, bdd, bdd_hybrid, bdd_mitm_hybrid. JSON lines as below, plus
 *       "ntru_type"; m is set to n.
 *
 *   lest sis [--json] [--cost-model M] [--corrected] [--check-invariants] [--attack lattice|large_norm]
 *            [--n N --q Q --m M --bound B [--norm 2|oo]]
 *       SIS.estimate(): the lattice attack, and large_norm for Euclidean bounds above q.
 *
 *   lest --version
 *
 *   lest [--attacks usvp,bdd,dual,dual_hybrid,...] < params.jsonl > results.jsonl
 *       Selected attacks, one JSON line per (set, attack); used by tools/check.py.
 *
 * Input, one object per line (same format as validation/lwe/params.jsonl):
 *   {"id": "...", "n": 1024, "q": 12289, "m": "oo",
 *    "Xs": {"kind": "Ternary"}, "Xe": {"kind": "DiscreteGaussian", "stddev": 3.19}}
 * Output, one object per (set, attack), with the reference's cost keys (large values as log2_*).
 */
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "compat.h"
#include "lest.h"

/* ---- minimal JSON access: enough for flat objects with one level of nesting ------------- */

static const char *skip_ws(const char *s)
{
    while (*s == ' ' || *s == '\t' || *s == '\n' || *s == '\r') s++;
    return s;
}

/* s points at the start of a value; returns the first character after it */
static const char *skip_value(const char *s)
{
    if (*s == '"') {
        for (s++; *s && *s != '"'; s++)
            if (*s == '\\' && s[1]) s++;
        return *s ? s + 1 : s;
    }
    if (*s == '{' || *s == '[') {
        int depth = 0;
        for (; *s; s++) {
            if (*s == '"') { s = skip_value(s) - 1; continue; }
            if (*s == '{' || *s == '[') depth++;
            if (*s == '}' || *s == ']') { if (--depth == 0) return s + 1; }
        }
        return s;
    }
    while (*s && *s != ',' && *s != '}' && *s != ']') s++;
    return s;
}

/* value of `key` among the direct members of the object starting at `obj`, or NULL */
static const char *json_get(const char *obj, const char *key)
{
    size_t klen = strlen(key);
    const char *s = skip_ws(obj);
    if (*s != '{') return NULL;
    s = skip_ws(s + 1);
    while (*s == '"') {
        const char *k = s + 1;
        const char *kend = skip_value(s);
        s = skip_ws(kend);
        if (*s != ':') return NULL;
        s = skip_ws(s + 1);
        if ((size_t)(kend - 1 - k) == klen && strncmp(k, key, klen) == 0) return s;
        s = skip_ws(skip_value(s));
        if (*s != ',') return NULL;
        s = skip_ws(s + 1);
    }
    return NULL;
}

/* one \uXXXX escape as a code point, or -1 */
static int json_hex4(const char *s)
{
    int v = 0;
    for (int i = 0; i < 4; i++) {
        int c = (unsigned char)s[i], d;
        if (c >= '0' && c <= '9') d = c - '0';
        else if (c >= 'a' && c <= 'f') d = c - 'a' + 10;
        else if (c >= 'A' && c <= 'F') d = c - 'A' + 10;
        else return -1;
        v = v * 16 + d;
    }
    return v;
}

/* appends a code point to buf as UTF-8; false if it does not fit */
static bool json_put_utf8(char *buf, size_t n, size_t *len, unsigned cp)
{
    char tmp[4];
    size_t k;
    if (cp < 0x80) { tmp[0] = (char)cp; k = 1; }
    else if (cp < 0x800) {
        tmp[0] = (char)(0xC0 | (cp >> 6)); tmp[1] = (char)(0x80 | (cp & 0x3F)); k = 2;
    } else if (cp < 0x10000) {
        tmp[0] = (char)(0xE0 | (cp >> 12)); tmp[1] = (char)(0x80 | ((cp >> 6) & 0x3F));
        tmp[2] = (char)(0x80 | (cp & 0x3F)); k = 3;
    } else {
        tmp[0] = (char)(0xF0 | (cp >> 18)); tmp[1] = (char)(0x80 | ((cp >> 12) & 0x3F));
        tmp[2] = (char)(0x80 | ((cp >> 6) & 0x3F)); tmp[3] = (char)(0x80 | (cp & 0x3F)); k = 4;
    }
    if (*len + k + 1 > n) return false;
    memcpy(buf + *len, tmp, k);
    *len += k;
    return true;
}

/*
 * Copies a value into buf: a bare token verbatim, a string with its escapes decoded, so that what
 * is stored is the string itself and not its spelling. (Writing it back out escapes it again;
 * leaving escapes in would double them.) False if the value does not fit or is not a well-formed
 * string, rather than storing something that is not what was written.
 */
static bool json_token(const char *v, char *buf, size_t n)
{
    if (!v) return false;
    const char *end = skip_value(v);
    if (*v != '"') {           /* a bare token: a number, true/false/null */
        while (end > v && (end[-1] == ' ' || end[-1] == '\n' || end[-1] == '\r')) end--;
        size_t len = (size_t)(end - v);
        if (len + 1 > n) return false;
        memcpy(buf, v, len);
        buf[len] = 0;
        return true;
    }
    if (end <= v + 1 || end[-1] != '"') return false;       /* unterminated */
    size_t len = 0;
    for (const char *s = v + 1; s < end - 1; s++) {
        if (*s != '\\') {
            if ((unsigned char)*s < 0x20) return false;     /* a raw control character */
            if (len + 2 > n) return false;
            buf[len++] = *s;
            continue;
        }
        if (s + 1 >= end - 1) return false;
        char e = *++s;
        if (e == 'u') {
            if (s + 4 >= end - 1) return false;
            int hi = json_hex4(s + 1);
            if (hi < 0) return false;
            s += 4;
            unsigned cp = (unsigned)hi;
            if (cp >= 0xD800 && cp < 0xDC00) {              /* a surrogate pair */
                if (s + 6 >= end - 1 || s[1] != '\\' || s[2] != 'u') return false;
                int lo = json_hex4(s + 3);
                if (lo < 0xDC00 || lo > 0xDFFF) return false;
                s += 6;
                cp = 0x10000 + ((cp - 0xD800) << 10) + ((unsigned)lo - 0xDC00);
            } else if (cp >= 0xDC00 && cp <= 0xDFFF) {
                return false;                               /* a low surrogate on its own */
            }
            if (!json_put_utf8(buf, n, &len, cp)) return false;
            continue;
        }
        char c;
        switch (e) {
        case '"': c = '"'; break;
        case '\\': c = '\\'; break;
        case '/': c = '/'; break;
        case 'b': c = '\b'; break;
        case 'f': c = '\f'; break;
        case 'n': c = '\n'; break;
        case 'r': c = '\r'; break;
        case 't': c = '\t'; break;
        default: return false;                              /* not a JSON escape */
        }
        if (len + 2 > n) return false;
        buf[len++] = c;
    }
    buf[len] = 0;
    return true;
}

/* a finite number, with the whole token consumed: "12abc", "nan" and "1e999" are rejected */
static bool json_number(const char *obj, const char *key, double *out)
{
    char buf[64];
    if (!json_token(json_get(obj, key), buf, sizeof buf)) return false;
    char *end;
    errno = 0;
    double v = strtod(buf, &end);
    if (end == buf || *end || errno == ERANGE || !isfinite(v)) return false;
    *out = v;
    return true;
}

/* the same for a value that must be a whole number small enough to convert (see le_to_index) */
static bool json_index(const char *obj, const char *key, int64_t *out)
{
    double v;
    if (!json_number(obj, key, &v)) return false;
    return le_to_index(v, out);
}

/* ---- parameter sets --------------------------------------------------------------------- */

static bool parse_nd(const char *obj, le_nd *D)
{
    char kind[32];
    double a = 0, b = 0;
    if (!obj || !json_token(json_get(obj, "kind"), kind, sizeof kind)) return false;
    int64_t i = 0, k = 0;
    if (!strcmp(kind, "DiscreteGaussian")) {
        if (!json_number(obj, "stddev", &a) || !(a > 0)) return false;
        *D = le_nd_gaussian(a);
    } else if (!strcmp(kind, "CenteredBinomial")) {
        if (!json_index(obj, "eta", &i) || i < 1) return false;
        *D = le_nd_centered_binomial(i);
    } else if (!strcmp(kind, "Uniform")) {
        if (!json_number(obj, "a", &a) || !json_number(obj, "b", &b)) return false;
        if (a != floor(a) || b != floor(b) || a > b) return false;
        if (fabs(a) > (double)LE_MAX_N || fabs(b) > (double)LE_MAX_N) return false;
        *D = le_nd_uniform(a, b);
    } else if (!strcmp(kind, "UniformMod")) {
        if (!json_index(obj, "q", &i) || i < 1) return false;
        *D = le_nd_uniform_mod((double)i);
    } else if (!strcmp(kind, "SparseTernary")) {
        if (!json_index(obj, "p", &i) || !json_index(obj, "m", &k)) return false;
        *D = le_nd_sparse_ternary(i, k, -1);
    } else if (!strcmp(kind, "TUniform")) {
        /* the support is [-2^b, 2^b], so b must be non-negative and well inside the exponent range */
        if (!json_index(obj, "b", &i) || i < 0 || i > 1000) return false;
        *D = le_nd_tuniform(i);
    } else if (!strcmp(kind, "Binary")) {
        *D = le_nd_uniform(0, 1);
    } else if (!strcmp(kind, "Ternary")) {
        *D = le_nd_uniform(-1, 1);
    } else {
        return false;
    }
    return true;
}

static bool parse_params(const char *line, le_params *p, char *id, size_t idlen)
{
    static char q[8192];
    char mbuf[64];
    int64_t n;
    double m;
    le_nd Xs, Xe;
    if (!json_token(json_get(line, "id"), id, idlen)) return false;
    if (!json_index(line, "n", &n)) return false;
    if (!json_token(json_get(line, "q"), q, sizeof q) || !le_modulus_digits_valid(q)) return false;
    if (!json_token(json_get(line, "m"), mbuf, sizeof mbuf)) return false;
    if (!strcmp(mbuf, "oo")) {
        m = INFINITY;
    } else {
        int64_t mi;
        if (!json_index(line, "m", &mi)) return false;
        m = (double)mi;
    }
    if (!parse_nd(json_get(line, "Xs"), &Xs) || !parse_nd(json_get(line, "Xe"), &Xe)) return false;
    *p = le_params_make(n, le_ln_decimal(q), Xs, Xe, m);
    le_params_set_modulus(p, q);
    return true;
}

/* ---- output ----------------------------------------------------------------------------- */

/*
 * A string as a JSON value. Identifiers come from the input and error messages carry parameter
 * values, so neither can be pasted in raw: one quote or backslash would make the line unparsable
 * for every reader downstream.
 */
static void put_json_string(const char *s)
{
    putchar('"');
    for (const unsigned char *c = (const unsigned char *)s; *c; c++) {
        switch (*c) {
        case '"':  fputs("\\\"", stdout); break;
        case '\\': fputs("\\\\", stdout); break;
        case '\n': fputs("\\n", stdout); break;
        case '\r': fputs("\\r", stdout); break;
        case '\t': fputs("\\t", stdout); break;
        default:
            if (*c < 0x20) printf("\\u%04x", *c);
            else putchar((int)*c);
        }
    }
    putchar('"');
}

/*
 * A log2 quantity. An absent field (NAN) is left out; the two infinities are distinct values and
 * are spelled differently: "oo" is a cost beyond any bound, "-oo" a quantity whose true value is
 * zero (a log2 probability, say), which is not the same claim at all.
 */
static void put_log2(const char *key, double v, bool *first)
{
    if (isnan(v)) return;
    printf("%s\"%s\": ", *first ? "" : ", ", key);
    if (isinf(v)) printf(v > 0 ? "\"oo\"" : "\"-oo\"");
    else printf("%.17g", v);
    *first = false;
}

static void put_long(const char *key, int64_t v, bool *first)
{
    if (v < 0) return;
    printf("%s\"%s\": %" PRId64, *first ? "" : ", ", key, v);
    *first = false;
}

/* --check-invariants: report conditions the reference does not check (src/invariants.c) */
static bool check_invariants = false;

static void print_cost_json(const le_cost *c)
{
    bool first = true;
    printf("{");
    put_log2("log2_rop", c->rop, &first);
    put_log2("log2_red", c->red, &first);
    put_log2("log2_svp", c->svp, &first);
    put_log2("log2_mem", c->mem, &first);
    put_log2("log2_m", c->m, &first);
    put_log2("log2_repetitions", c->repetitions, &first);
    put_log2("log2_guess", c->guess, &first);
    put_log2("log2_N", c->N, &first);
    put_log2("log2_|S|", c->S, &first);
    put_log2("log2_prob", c->prob, &first);
    put_log2("log2_sieve", c->sieve, &first);
    if (!isnan(c->delta)) { printf("%s\"delta\": %.17g", first ? "" : ", ", c->delta); first = false; }
    put_long("beta", c->beta, &first);
    if (!isnan(c->beta_real)) { printf("%s\"beta\": %.17g", first ? "" : ", ", c->beta_real); first = false; }
    put_long("eta", c->eta, &first);
    put_long("ell", c->ell_q, &first);
    put_long("d", c->d, &first);
    put_long("p", c->p, &first);
    put_long("zeta", c->zeta, &first);
    put_long("t", c->t, &first);
    put_long("beta_", c->beta_, &first);
    put_long("dreg", c->dreg, &first);
    put_long("b", c->b, &first);
    put_long("t1", c->t1, &first);
    put_long("t2", c->t2, &first);
    put_long("ell", c->ell, &first);
    put_long("#cod", c->n_cod, &first);
    put_long("#top", c->n_top, &first);
    put_long("#test", c->n_test, &first);
    printf("}");
}

static const char *status_name[] = {"ok", "inf", "error"};

/* ", \"warnings\": [...]" when any holds and the mode is on, nothing otherwise */
static void put_warnings_json(const le_params *p, const le_cost *c)
{
    if (!check_invariants) return;
    uint32_t w = le_invariants(p, c);
    if (!w) return;
    /* the measured size of each condition, beside the names: these and "warnings" are the
     * whole of what --check-invariants adds, and "cost" stays the reference's own fields */
    if (w & LE_INV_BKW_COORDS)
        printf(", \"coords_over_n\": %" PRId64, le_bkw_coords_over_n(p, c));
    if (w & LE_INV_DSD_RESIDUAL)
        printf(", \"dsd_unaccounted\": %.17g", c->dsd_remaining);
    printf(", \"warnings\": [");
    bool first = true;
    for (int i = 0; i < LE_INV_COUNT; i++)
        if (w & (1u << i)) {
            printf("%s", first ? "" : ", ");
            put_json_string(le_invariant_text(1u << i));
            first = false;
        }
    printf("]");
}

/* one indented line per condition, for the human output */
static void put_warnings_human(const le_params *p, const le_cost *c, const char *attack)
{
    if (!check_invariants) return;
    uint32_t w = le_invariants(p, c);
    for (int i = 0; i < LE_INV_COUNT; i++)
        if (w & (1u << i)) {
            printf("  ! %s: %s", attack, le_invariant_text(1u << i));
            if ((1u << i) == LE_INV_BKW_COORDS)
                printf(" by %" PRId64, le_bkw_coords_over_n(p, c));
            if ((1u << i) == LE_INV_DSD_RESIDUAL)
                printf(" (%.4g of it)", c->dsd_remaining);
            printf("\n");
        }
}

static void print_result(const char *id, const char *attack, const le_result *r, double seconds,
                         const le_params *p)
{
    printf("{\"id\": ");
    put_json_string(id);
    printf(", \"attack\": \"%s\", \"status\": \"%s\", \"seconds\": %.6g",
           attack, status_name[r->status], seconds);
    if (r->status == LE_ERROR) {
        printf(", \"error\": ");
        put_json_string(r->error);
        printf("}\n");
        return;
    }
    printf(", \"cost\": ");
    print_cost_json(&r->cost);
    put_warnings_json(p, &r->cost);
    printf("}\n");
}

/* ---- the reference's Cost.__repr__, roughly ------------------------------------------------ */

/* a quantity given as log2: small values in full, large ones as a power of two */
static void put_human_log2(const char *key, double l2, bool *first)
{
    if (isnan(l2)) return;
    printf("%s%s: ", *first ? "" : ", ", key);
    *first = false;
    if (isinf(l2)) { printf(l2 > 0 ? "\u22482^inf" : "0"); return; }
    double v = exp2(l2);
    if (l2 > -11 && l2 < 11) {
        if (fabs(v - round(v)) < 1e-7) printf("%.0f", round(v));
        else printf("%.3f", v);
    } else {
        printf("\u22482^%.1f", l2);
    }
}

static void put_human_long(const char *key, int64_t v, bool *first)
{
    if (v < 0) return;
    printf("%s%s: %" PRId64, *first ? "" : ", ", key, v);
    *first = false;
}

static void print_cost_human(const char *attack, const le_cost *c)
{
    bool f = true;
    put_human_log2("rop", c->rop, &f);
    if (!strcmp(attack, "bkw")) {
        put_human_log2("m", c->m, &f);
        put_human_log2("mem", c->mem, &f);
        put_human_long("b", c->b, &f);
        put_human_long("t1", c->t1, &f);
        put_human_long("t2", c->t2, &f);
        put_human_long("\u2113", c->ell, &f);
        put_human_long("#cod", c->n_cod, &f);
        put_human_long("#top", c->n_top, &f);
        put_human_long("#test", c->n_test, &f);
    } else if (!strcmp(attack, "arora-gb")) {
        put_human_log2("m", c->m, &f);
        put_human_long("dreg", c->dreg, &f);
        put_human_long("t", c->t, &f);
        put_human_log2("mem", c->mem, &f);
        put_human_log2("\u21bb", c->repetitions, &f);
        put_human_long("\u03b6", c->zeta, &f);
        put_human_log2("|S|", c->S, &f);
    } else {
        put_human_log2("red", c->red, &f);
        put_human_log2("svp", c->svp, &f);
        put_human_log2("guess", c->guess, &f);
        put_human_log2("mem", c->mem, &f);
        if (!strcmp(attack, "dual")) put_human_log2("m", c->m, &f);
        if (!isnan(c->delta)) { printf("%s\u03b4: %.6f", f ? "" : ", ", c->delta); f = false; }
        put_human_long("\u03b2", c->beta, &f);
        if (!isnan(c->beta_real)) { printf("%s\u03b2: %.1f", f ? "" : ", ", c->beta_real); f = false; }
        put_human_long("\u03b7", c->eta, &f);
        put_human_long("\u2113", c->ell_q, &f);
        put_human_long("p", c->p, &f);
        put_human_long("\u03b6", c->zeta, &f);
        put_human_long("t", c->t, &f);
        put_human_long("\u03b2'", c->beta_, &f);
        put_human_log2("|S|", c->S, &f);
        put_human_long("d", c->d, &f);
        if (strcmp(attack, "dual")) put_human_log2("m", c->m, &f);
        put_human_log2("\u21bb", c->repetitions, &f);
    }
    printf("\n");
}

static double now(void) { return le_now(); }

/* ---- lest estimate ------------------------------------------------------------------------ */

/* "DiscreteGaussian:3.19" etc. as the JSON object parse_nd() reads */
static bool dist_json(const char *spec, char *out, size_t n)
{
    char kind[64];
    double a = 0, b = 0;
    int k = sscanf(spec, "%63[^:]:%lf:%lf", kind, &a, &b);
    if (k < 1) return false;
    if (!strcmp(kind, "DG") || !strcmp(kind, "Gaussian")) snprintf(kind, sizeof kind, "DiscreteGaussian");
    if (!strcmp(kind, "CBD")) snprintf(kind, sizeof kind, "CenteredBinomial");
    if (!strcmp(kind, "Binary") || !strcmp(kind, "Ternary")) snprintf(out, n, "{\"kind\": \"%s\"}", kind);
    else if (!strcmp(kind, "DiscreteGaussian") && k == 2) snprintf(out, n, "{\"kind\": \"%s\", \"stddev\": %.17g}", kind, a);
    else if (!strcmp(kind, "CenteredBinomial") && k == 2) snprintf(out, n, "{\"kind\": \"%s\", \"eta\": %.0f}", kind, a);
    else if (!strcmp(kind, "Uniform") && k == 3) snprintf(out, n, "{\"kind\": \"%s\", \"a\": %.0f, \"b\": %.0f}", kind, a, b);
    else if (!strcmp(kind, "UniformMod") && k == 2) snprintf(out, n, "{\"kind\": \"%s\", \"q\": %.0f}", kind, a);
    else if (!strcmp(kind, "SparseTernary") && k >= 2) snprintf(out, n, "{\"kind\": \"%s\", \"p\": %.0f, \"m\": %.0f}", kind, a, k == 3 ? b : a);
    else if (!strcmp(kind, "TUniform") && k == 2) snprintf(out, n, "{\"kind\": \"%s\", \"b\": %.0f}", kind, a);
    else return false;
    return true;
}

/* where each attack comes from, as the reference's docstrings cite it */
static const char *attack_source(const char *name)
{
    static const struct { const char *name, *src; } t[] = {
        {"arora-gb", "[ICALP:AroGe11], [EPRINT:ACFP14]"},
        {"bkw", "[C:GuoJohSta15]"},
        {"usvp", "[USENIX:ADPS16], [ACISP:BaiGal14]"},
        {"bdd", "[RSA:LiuNgu13]"},
        {"bdd_hybrid", "[SAC:AlbCurWun19]"},
        {"bdd_mitm_hybrid", "[C:HowgraveGraham07]"},
        {"dual", "[PQCBook:MicReg09]"},
        {"dual_hybrid", "[MATZOV22], [AC:GuoJoh21]"},
        {"dsd", "[EC:KirFou17], [AC:DucWoe21]"},
        {"large_norm", "[C:DucEspPos23]"},
    };
    for (size_t i = 0; i < sizeof t / sizeof *t; i++)
        if (!strcmp(t[i].name, name)) return t[i].src;
    return "";
}

/* what produced an estimate: enough to reproduce it */
static void print_provenance(le_rc model, bool rough)
{
    printf("\"provenance\": {\"lest\": \"%s\", \"reference\": \"malb/lattice-estimator@%s\", "
           "\"cost_model\": \"%s\", \"shape_model\": \"GSA\", \"mode\": \"%s\", "
           "\"numerics\": \"costs as log2 in IEEE-754 double\"}",
           LEST_VERSION, LEST_REFERENCE_COMMIT, rough || model == LE_RC_ADPS16 ? "ADPS16" : "MATZOV",
           le_get_corrected() ? "corrected" : "faithful");
}

static void print_estimate(const char *id, const le_estimate_result *r, bool json, bool rough,
                           le_rc model, const le_params *p)
{
    if (json) {
        printf("{\"id\": ");
        put_json_string(id);
        printf(", \"mode\": \"%s\", \"corrected\": %s, ", rough ? "rough" : "estimate",
               le_get_corrected() ? "true" : "false");
        print_provenance(model, rough);
        printf(", \"attacks\": {");
        for (int i = 0; i < r->n; i++) {
            const le_estimate_entry *e = &r->e[i];
            printf("%s\"%s\": {\"status\": \"%s\", \"shown\": %s, \"source\": \"%s\", \"seconds\": %.6g",
                   i ? ", " : "", e->name, status_name[e->result.status], e->shown ? "true" : "false",
                   attack_source(e->name), e->seconds);
            if (e->result.status == LE_ERROR) {
                printf(", \"error\": ");
                put_json_string(e->result.error);
                printf("}");
            }
            else {
                printf(", \"cost\": ");
                print_cost_json(&e->result.cost);
                put_warnings_json(p, &e->result.cost);
                printf("}");
            }
        }
        printf("}");
        if (r->best >= 0)
            printf(", \"min\": {\"attack\": \"%s\", \"log2_rop\": %.17g}", r->e[r->best].name, r->e[r->best].result.cost.rop);
        printf("}\n");
        return;
    }
    printf("%s%s\n", id, le_get_corrected() ? "  (corrected mode)" : "");
    for (int i = 0; i < r->n; i++) {
        const le_estimate_entry *e = &r->e[i];
        if (e->result.status == LE_ERROR) {
            printf("  %-20s :: failed: %s\n", e->name, e->result.error);
            continue;
        }
        if (!e->shown) continue;
        printf("%s %-20s :: ", i == r->best ? "*" : " ", e->name);
        print_cost_human(e->name, &e->result.cost);
        put_warnings_human(p, &e->result.cost, e->name);
    }
    if (r->best >= 0)
        printf("  security: 2^%.1f (%s)\n", r->e[r->best].result.cost.rop, r->e[r->best].name);
    else
        printf("  security: no attack applies\n");
}

/* decimal digits of a modulus given as digits, or as B^k, B^k+c or B^k-c (small B, c) */
static bool modulus_digits(const char *spec, char *out, size_t n)
{
    uint64_t B, k;
    int64_t c = 0;
    char sign = 0;
    if (strspn(spec, "0123456789") == strlen(spec) && *spec) {
        if (strlen(spec) + 1 > n) return false;
        strcpy(out, spec);
        return true;
    }
    int got = sscanf(spec, "%" SCNu64 "^%" SCNu64 "%c%" SCNd64, &B, &k, &sign, &c);
    if (got < 2 || B < 2 || B > 1000000 || (got >= 3 && sign != '+' && sign != '-') || got == 3) return false;
    /* little-endian decimal digits */
    size_t len = 1;
    memset(out, 0, n);
    out[0] = 1;
    for (uint64_t i = 0; i < k; i++) {
        uint64_t carry = 0;
        for (size_t j = 0; j < len; j++) {
            uint64_t v = (uint64_t)out[j] * B + carry;
            out[j] = (char)(v % 10);
            carry = v / 10;
        }
        while (carry) {
            if (len + 1 >= n) return false;
            out[len++] = (char)(carry % 10);
            carry /= 10;
        }
    }
    if (got == 4 && c) {
        int64_t d = sign == '+' ? c : -c;
        for (size_t j = 0; d != 0 && j < n - 1; j++) {
            int64_t v = (j < len ? out[j] : 0) + d % 10;
            d /= 10;
            if (v < 0) { v += 10; d -= 1; }
            if (v > 9) { v -= 10; d += 1; }
            out[j] = (char)v;
            if (j >= len) len = j + 1;
        }
        while (len > 1 && out[len - 1] == 0) len--;
    }
    for (size_t j = 0; j < len / 2; j++) { char t = out[j]; out[j] = out[len - 1 - j]; out[len - 1 - j] = t; }
    for (size_t j = 0; j < len; j++) out[j] = (char)('0' + out[j]);
    out[len] = 0;
    return true;
}

static int estimate_main(int argc, char **argv)
{
    le_estimate_opts opts = {false, LE_RC_MATZOV, NULL, 1};
    bool json = false;
    const char *n = NULL, *q = NULL, *m = "oo", *Xs = NULL, *Xe = NULL, *id = "params";
    for (int i = 2; i < argc; i++) {
        const char *a = argv[i];
        bool has = i + 1 < argc;
        if (!strcmp(a, "--rough")) opts.rough = true;
        else if (!strcmp(a, "--corrected")) le_set_corrected(true);
        else if (!strcmp(a, "--cost-model") && has) {
            const char *mname = argv[++i];
            if (!strcmp(mname, "ADPS16")) opts.model = LE_RC_ADPS16;
            else if (!strcmp(mname, "MATZOV")) opts.model = LE_RC_MATZOV;
            else { fprintf(stderr, "--cost-model: MATZOV or ADPS16\n"); return 2; }
        }
        else if (!strcmp(a, "--json")) json = true;
        else if (!strcmp(a, "--check-invariants")) check_invariants = true;
        else if (!strcmp(a, "--deny") && has) opts.deny = argv[++i];
        else if (!strcmp(a, "--jobs") && has) opts.jobs = atoi(argv[++i]);
        else if (!strcmp(a, "--n") && has) n = argv[++i];
        else if (!strcmp(a, "--q") && has) q = argv[++i];
        else if (!strcmp(a, "--m") && has) m = argv[++i];
        else if (!strcmp(a, "--Xs") && has) Xs = argv[++i];
        else if (!strcmp(a, "--Xe") && has) Xe = argv[++i];
        else if (!strcmp(a, "--id") && has) id = argv[++i];
        else {
            fprintf(stderr, "usage: %s estimate [--rough] [--corrected] [--cost-model MATZOV|ADPS16] [--json] [--check-invariants] [--deny a,b] [--jobs N]\n"
                            "         [--n N --q Q [--m M|oo] --Xs DIST --Xe DIST [--id NAME]] [< params.jsonl]\n", argv[0]);
            return 2;
        }
    }

    char *line = NULL;
    size_t cap = 0;
    static char given[12288], qdigits[8192];
    bool from_args = n || q || Xs || Xe;
    if (from_args) {
        char xs[256], xe[256];
        if (!n || !q || !Xs || !Xe || !dist_json(Xs, xs, sizeof xs) || !dist_json(Xe, xe, sizeof xe)) {
            fprintf(stderr, "need --n, --q, --Xs and --Xe (e.g. --Xs Ternary --Xe DiscreteGaussian:3.19)\n");
            return 2;
        }
        if (!modulus_digits(q, qdigits, sizeof qdigits)) {
            fprintf(stderr, "--q: give the modulus as digits or as B^k, B^k+c, B^k-c\n");
            return 2;
        }
        q = qdigits;
        snprintf(given, sizeof given, "{\"id\": \"%s\", \"n\": %s, \"q\": \"%s\", \"m\": \"%s\", \"Xs\": %s, \"Xe\": %s}",
                 id, n, q, m, xs, xe);
    }
    int bad = 0;
    for (int64_t lineno = 1;; lineno++) {
        const char *text;
        if (from_args) {
            if (lineno > 1) break;
            text = given;
        } else {
            if (le_getline(&line, &cap, stdin) <= 0) break;
            text = line;
            if (*skip_ws(text) == 0) continue;
        }
        le_params p;
        char pid[128];
        if (!parse_params(text, &p, pid, sizeof pid)) {
            fprintf(stderr, "line %" PRId64 ": cannot parse parameter set\n", lineno);
            bad = 1;
            continue;
        }
        le_estimate_result r;
        if (le_estimate(&p, &opts, &r) != 0) {
            fprintf(stderr, "%s: %s\n", pid, r.error);
            bad = 1;
            continue;
        }
        print_estimate(pid, &r, json, opts.rough, opts.model, &p);
        fflush(stdout);
    }
    free(line);
    return bad;
}

static le_result run_attack(const char *attack, const le_params *p)
{
    if (!strcmp(attack, "usvp")) return le_primal_usvp(p, LE_RC_MATZOV);
    if (!strcmp(attack, "rough_usvp")) return le_primal_usvp(p, LE_RC_ADPS16);
    if (!strcmp(attack, "bdd")) return le_primal_bdd(p, LE_RC_MATZOV);
    if (!strcmp(attack, "bdd_hybrid")) return le_primal_hybrid(p, LE_RC_MATZOV, false, false);
    if (!strcmp(attack, "bdd_mitm_hybrid")) return le_primal_hybrid(p, LE_RC_MATZOV, true, true);
    if (!strcmp(attack, "bkw")) return le_coded_bkw(p);
    if (!strcmp(attack, "arora-gb")) return le_arora_gb(p);
    if (!strcmp(attack, "dual")) return le_dual(p, LE_RC_MATZOV);
    if (!strcmp(attack, "dual_hybrid")) return le_dual_hybrid(p, LE_RC_MATZOV);
    if (!strcmp(attack, "rough_dual_hybrid")) return le_dual_hybrid(p, LE_RC_ADPS16);
    le_result r = {0};
    r.status = LE_ERROR;
    snprintf(r.error, sizeof r.error, "unknown attack %s", attack);
    return r;
}

/* ---- lest ntru ---------------------------------------------------------------------------- */

static bool parse_ntru(const char *line, le_ntru_params *np, char *id, size_t idlen)
{
    le_params p;
    char type[32];
    if (!parse_params(line, &p, id, idlen)) return false;
    le_ntru_type t = LE_NTRU_MATRIX;
    if (json_token(json_get(line, "ntru_type"), type, sizeof type)) {
        if (!strcmp(type, "circulant")) t = LE_NTRU_CIRCULANT;
        else if (!strcmp(type, "fixed")) t = LE_NTRU_FIXED;
        else if (strcmp(type, "matrix")) return false;
    }
    *np = le_ntru_make(p.n, p.lnq, p.Xs, p.Xe, p.m, t);
    np->p.q = p.q;
    np->p.pow2_gap = p.pow2_gap;
    np->p.ceil_log2q = p.ceil_log2q;
    return true;
}

static int ntru_main(int argc, char **argv)
{
    le_estimate_opts opts = {false, LE_RC_MATZOV, NULL, 1};
    bool json = false;
    const char *attacks = NULL;
    const char *n = NULL, *q = NULL, *Xs = NULL, *Xe = NULL, *type = "matrix", *id = "ntru";
    for (int i = 2; i < argc; i++) {
        const char *a = argv[i];
        bool has = i + 1 < argc;
        if (!strcmp(a, "--corrected")) le_set_corrected(true);
        else if (!strcmp(a, "--cost-model") && has) {
            const char *mname = argv[++i];
            if (!strcmp(mname, "ADPS16")) opts.model = LE_RC_ADPS16;
            else if (!strcmp(mname, "MATZOV")) opts.model = LE_RC_MATZOV;
            else { fprintf(stderr, "--cost-model: MATZOV or ADPS16\n"); return 2; }
        }
        else if (!strcmp(a, "--json")) json = true;
        else if (!strcmp(a, "--check-invariants")) check_invariants = true;
        else if (!strcmp(a, "--attacks") && has) attacks = argv[++i];
        else if (!strcmp(a, "--deny") && has) opts.deny = argv[++i];
        else if (!strcmp(a, "--jobs") && has) opts.jobs = atoi(argv[++i]);
        else if (!strcmp(a, "--n") && has) n = argv[++i];
        else if (!strcmp(a, "--q") && has) q = argv[++i];
        else if (!strcmp(a, "--Xs") && has) Xs = argv[++i];
        else if (!strcmp(a, "--Xe") && has) Xe = argv[++i];
        else if (!strcmp(a, "--type") && has) type = argv[++i];
        else if (!strcmp(a, "--id") && has) id = argv[++i];
        else {
            fprintf(stderr, "usage: %s ntru [--corrected] [--cost-model MATZOV|ADPS16] [--json] [--check-invariants] [--deny a,b] [--jobs N]\n"
                            "         [--attacks usvp,dsd,bdd,bdd_hybrid,bdd_mitm_hybrid]\n"
                            "         [--n N --q Q --Xs DIST --Xe DIST [--type matrix|circulant|fixed] [--id NAME]] [< ntru.jsonl]\n",
                    argv[0]);
            return 2;
        }
    }
    static char given[12288], qdigits[8192];
    bool from_args = n || q || Xs || Xe;
    if (from_args) {
        char xs[256], xe[256];
        if (!n || !q || !Xs || !Xe || !dist_json(Xs, xs, sizeof xs) || !dist_json(Xe, xe, sizeof xe)
            || !modulus_digits(q, qdigits, sizeof qdigits)) {
            fprintf(stderr, "need --n, --q, --Xs and --Xe (e.g. --Xs UniformMod:3 --Xe UniformMod:3)\n");
            return 2;
        }
        snprintf(given, sizeof given, "{\"id\": \"%s\", \"n\": %s, \"q\": \"%s\", \"m\": %s, \"Xs\": %s, \"Xe\": %s, "
                 "\"ntru_type\": \"%s\"}", id, n, qdigits, n, xs, xe, type);
    }
    char *line = NULL;
    size_t cap = 0;
    int bad = 0;
    for (int64_t lineno = 1;; lineno++) {
        const char *text;
        if (from_args) { if (lineno > 1) break; text = given; }
        else { if (le_getline(&line, &cap, stdin) <= 0) break; text = line; if (*skip_ws(text) == 0) continue; }
        le_ntru_params p;
        char pid[128];
        if (!parse_ntru(text, &p, pid, sizeof pid)) {
            fprintf(stderr, "line %" PRId64 ": cannot parse NTRU parameters\n", lineno);
            bad = 1;
            continue;
        }
        if (attacks) {
            /* one JSON line per (set, attack), each on the normalised instance; for tools/check_ntru.py */
            char list[256];
            snprintf(list, sizeof list, "%s", attacks);
            for (char *a = strtok(list, ","); a; a = strtok(NULL, ",")) {
                double t0 = now();
                le_result r = le_ntru_attack(&p, a, opts.model);
                print_result(pid, a, &r, now() - t0, &p.p);
            }
        } else {
            le_estimate_result r;
            if (le_ntru_estimate(&p, &opts, &r) != 0) {
                fprintf(stderr, "%s: %s\n", pid, r.error);
                bad = 1;
                continue;
            }
            print_estimate(pid, &r, json, false, opts.model, &p.p);
        }
        fflush(stdout);
    }
    free(line);
    return bad;
}

/* ---- lest sis ----------------------------------------------------------------------------- */

static bool parse_sis(const char *line, le_sis_params *p, char *id, size_t idlen)
{
    static char q[8192];
    char buf[64];
    int64_t n, m;
    double B;
    if (!json_token(json_get(line, "id"), id, idlen)) snprintf(id, idlen, "sis");
    if (!json_index(line, "n", &n) || !json_index(line, "m", &m)) return false;
    if (!json_number(line, "length_bound", &B) || !(B > 0)) return false;
    if (!json_token(json_get(line, "q"), q, sizeof q) || !le_modulus_digits_valid(q)) return false;
    if (!json_token(json_get(line, "norm"), buf, sizeof buf)) snprintf(buf, sizeof buf, "2");
    if (strcmp(buf, "2") && strcmp(buf, "oo") && strcmp(buf, "inf")) return false;
    memset(p, 0, sizeof *p);
    p->n = n;
    p->m = (double)m;
    p->length_bound = B;
    p->lnq = le_ln_decimal(q);
    p->q = strtod(q, NULL);
    p->infinity_norm = !strcmp(buf, "oo") || !strcmp(buf, "inf");
    return true;
}

static int sis_main(int argc, char **argv)
{
    le_rc model = LE_RC_MATZOV;
    bool json = false;
    const char *n = NULL, *q = NULL, *m = NULL, *B = NULL, *norm = "2", *id = "sis", *attack = NULL;
    for (int i = 2; i < argc; i++) {
        const char *a = argv[i];
        bool has = i + 1 < argc;
        if (!strcmp(a, "--json")) json = true;
        else if (!strcmp(a, "--check-invariants")) check_invariants = true;
        else if (!strcmp(a, "--corrected")) le_set_corrected(true);
        else if (!strcmp(a, "--cost-model") && has) {
            const char *mname = argv[++i];
            if (!strcmp(mname, "ADPS16")) model = LE_RC_ADPS16;
            else if (!strcmp(mname, "MATZOV")) model = LE_RC_MATZOV;
            else { fprintf(stderr, "--cost-model: MATZOV or ADPS16\n"); return 2; }
        }
        else if (!strcmp(a, "--n") && has) n = argv[++i];
        else if (!strcmp(a, "--q") && has) q = argv[++i];
        else if (!strcmp(a, "--m") && has) m = argv[++i];
        else if (!strcmp(a, "--bound") && has) B = argv[++i];
        else if (!strcmp(a, "--norm") && has) {
            norm = argv[++i];
            if (strcmp(norm, "2") && strcmp(norm, "oo") && strcmp(norm, "inf")) {
                fprintf(stderr, "--norm: 2 or oo\n");
                return 2;
            }
        }
        else if (!strcmp(a, "--id") && has) id = argv[++i];
        else if (!strcmp(a, "--attack") && has) {
            attack = argv[++i];
            if (strcmp(attack, "lattice") && strcmp(attack, "large_norm")) { fprintf(stderr, "--attack: lattice or large_norm\n"); return 2; }
        }
        else {
            fprintf(stderr, "usage: %s sis [--json] [--cost-model MATZOV|ADPS16] [--corrected] [--check-invariants] [--attack lattice|large_norm]\n"
                            "         [--n N --q Q --m M --bound B [--norm 2|oo] [--id NAME]] [< sis.jsonl]\n", argv[0]);
            return 2;
        }
    }
    static char given[12288], qdigits[8192];
    bool from_args = n || q || m || B;
    if (from_args) {
        if (!n || !q || !m || !B || !modulus_digits(q, qdigits, sizeof qdigits)) {
            fprintf(stderr, "need --n, --q, --m and --bound\n");
            return 2;
        }
        snprintf(given, sizeof given, "{\"id\": \"%s\", \"n\": %s, \"q\": \"%s\", \"m\": %s, \"length_bound\": %s, \"norm\": \"%s\"}",
                 id, n, qdigits, m, B, norm);
    }
    char *line = NULL;
    size_t cap = 0;
    int bad = 0;
    for (int64_t lineno = 1;; lineno++) {
        const char *text;
        if (from_args) { if (lineno > 1) break; text = given; }
        else { if (le_getline(&line, &cap, stdin) <= 0) break; text = line; if (*skip_ws(text) == 0) continue; }
        le_sis_params p;
        char pid[128];
        if (!parse_sis(text, &p, pid, sizeof pid)) { fprintf(stderr, "line %" PRId64 ": cannot parse SIS parameters\n", lineno); bad = 1; continue; }
        /* SIS.estimate(): lattice, plus large_norm for Euclidean instances with a bound above q */
        const char *names[2];
        int k = 0;
        if (attack) names[k++] = attack;
        else {
            names[k++] = "lattice";
            if (!p.infinity_norm && p.length_bound > p.q) names[k++] = "large_norm";
        }
        if (!json) printf("%s\n", pid);
        for (int a = 0; a < k; a++) {
            double t0 = now();
            le_result r = !strcmp(names[a], "large_norm") ? le_sis_large_norm(&p, model) : le_sis_lattice(&p, model);
            double dt = now() - t0;
            if (json) {
                print_result(pid, names[a], &r, dt, NULL);   /* SIS has no LWE instance */
            } else if (r.status == LE_ERROR) {
                printf("  %-10s :: failed: %s\n", names[a], r.error);
            } else {
                printf("  %-10s :: ", names[a]);
                bool f = true;
                put_human_log2("rop", r.cost.rop, &f);
                put_human_log2("red", r.cost.red, &f);
                put_human_log2("sieve", r.cost.sieve, &f);
                if (!isnan(r.cost.delta)) { printf(", \u03b4: %.6f", r.cost.delta); }
                put_human_long("\u03b2", r.cost.beta, &f);
                put_human_long("\u03b7", r.cost.eta, &f);
                put_human_long("\u03b6", r.cost.zeta, &f);
                put_human_long("\u2113", r.cost.ell_q, &f);
                put_human_long("d", r.cost.d, &f);
                put_human_log2("prob", r.cost.prob, &f);
                put_human_log2("\u21bb", r.cost.repetitions, &f);
                printf("\n");
            }
        }
        fflush(stdout);
    }
    free(line);
    return bad;
}

int main(int argc, char **argv)
{
    if (argc > 1 && (!strcmp(argv[1], "--version") || !strcmp(argv[1], "version"))) {
        printf("lest %s (reproduces malb/lattice-estimator@%s)\n", LEST_VERSION, LEST_REFERENCE_COMMIT);
        return 0;
    }
    if (argc > 1 && !strcmp(argv[1], "estimate")) return estimate_main(argc, argv);
    if (argc > 1 && !strcmp(argv[1], "sis")) return sis_main(argc, argv);
    if (argc > 1 && !strcmp(argv[1], "ntru")) return ntru_main(argc, argv);
    char attacks[256] = "usvp,bdd,dual,rough_usvp";
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--corrected")) {
            le_set_corrected(true);
        } else if (!strcmp(argv[i], "--check-invariants")) {
            check_invariants = true;
        } else if (!strcmp(argv[i], "--attacks") && i + 1 < argc) {
            snprintf(attacks, sizeof attacks, "%s", argv[++i]);
        } else {
            fprintf(stderr, "usage: %s estimate [options]    LWE.estimate()\n"
                            "       %s ntru [options]        NTRU.estimate()\n"
                            "       %s sis [options]         SIS.estimate()\n"
                            "       %s [--attacks usvp,bdd,...] [--corrected] [--check-invariants] < params.jsonl\n"
                            "       %s --version\n"
                            "Run a subcommand with --help for its options; see README.md.\n",
                    argv[0], argv[0], argv[0], argv[0], argv[0]);
            return 2;
        }
    }

    char *line = NULL;
    size_t cap = 0;
    int64_t lineno = 0;
    int bad = 0;
    while (le_getline(&line, &cap, stdin) > 0) {
        lineno++;
        if (*skip_ws(line) == 0) continue;
        le_params p;
        char id[128];
        if (!parse_params(line, &p, id, sizeof id)) {
            fprintf(stderr, "line %" PRId64 ": cannot parse parameter set\n", lineno);
            bad = 1;
            continue;
        }
        /* like the reference harness, every attack sees the normalised instance */
        const char *unusable = le_params_validate(&p);
        if (!unusable && !le_params_normalize(&p)) unusable = "InsufficientSamplesError: m < 1";
        char list[256];
        snprintf(list, sizeof list, "%s", attacks);
        for (char *a = strtok(list, ","); a; a = strtok(NULL, ",")) {
            double t0 = now();
            le_result r;
            if (!unusable) {
                r = run_attack(a, &p);
            } else {
                memset(&r, 0, sizeof r);
                r.status = LE_ERROR;
                snprintf(r.error, sizeof r.error, "%s", unusable);
            }
            print_result(id, a, &r, now() - t0, &p);
        }
    }
    free(line);
    return bad;
}
