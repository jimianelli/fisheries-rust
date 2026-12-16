#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include <string.h>

typedef struct Solver Solver;
extern Solver *admbfmm_create(const double *, size_t, double, double, double,
                              size_t, size_t, size_t);
extern int admbfmm_step(Solver *, double, const double *, double *, double *, double *);
extern void admbfmm_destroy(Solver *);

typedef struct {
    SEXP start, fn, gr, control, env;
    Solver *solver;
} Session;

static void cleanup(void *data) {
    Session *s = data;
    admbfmm_destroy(s->solver);
}

static SEXP run(void *data) {
    Session *s = data;
    int n = Rf_length(s->start);
    const double *c = REAL(s->control);
    s->solver = admbfmm_create(REAL(s->start), n, c[0], c[1], c[2],
                               (size_t)c[3], (size_t)c[4], (size_t)c[5]);
    if (!s->solver) Rf_error("Could not allocate the dense FMM workspace");

    SEXP par = PROTECT(Rf_duplicate(s->start));
    SEXP grad = PROTECT(Rf_allocVector(REALSXP, n));
    SEXP info = PROTECT(Rf_allocVector(REALSXP, 3));
    int code;
    do {
        R_CheckUserInterrupt();
        // A callback can retain x. Keep it separate from the mutable output.
        SEXP x = PROTECT(Rf_duplicate(par));
        SEXP call = PROTECT(Rf_lang2(s->fn, x));
        SEXP val = PROTECT(Rf_eval(call, s->env));
        if (!Rf_isNumeric(val) || XLENGTH(val) != 1 || TYPEOF(val) == LGLSXP)
            Rf_error("objective must return a numeric scalar");
        double f = Rf_asReal(val);
        SEXP gcall = PROTECT(Rf_lang2(s->gr, x));
        SEXP g = PROTECT(Rf_eval(gcall, s->env));
        if (!Rf_isNumeric(g) || XLENGTH(g) != n || TYPEOF(g) == LGLSXP)
            Rf_error("gradient must return one numeric value per parameter");
        SEXP values = PROTECT(Rf_coerceVector(g, REALSXP));
        code = admbfmm_step(s->solver, f, REAL(values), REAL(par), REAL(grad), REAL(info));
        UNPROTECT(6);
        if (code < -1) Rf_error("internal Rust optimizer error");
    } while (code == -1);
    SEXP result = PROTECT(Rf_allocVector(VECSXP, 4));
    SET_VECTOR_ELT(result, 0, par);
    SET_VECTOR_ELT(result, 1, grad);
    SET_VECTOR_ELT(result, 2, info);
    SET_VECTOR_ELT(result, 3, Rf_ScalarInteger(code));
    UNPROTECT(4);
    return result;
}

static SEXP fmm_solve(SEXP start, SEXP fn, SEXP gr, SEXP control, SEXP env) {
    if (TYPEOF(start) != REALSXP || XLENGTH(start) == 0 ||
        XLENGTH(start) > INT_MAX || !Rf_isFunction(fn) || !Rf_isFunction(gr) ||
        TYPEOF(control) != REALSXP || XLENGTH(control) != 6 || !Rf_isEnvironment(env))
        Rf_error("invalid arguments for FMM");
    for (int i = 3; i < 6; ++i) {
        double v = REAL(control)[i];
        if (!R_FINITE(v) || v < 1 || v > INT_MAX)
            Rf_error("invalid FMM limit");
    }
    Session s = {start, fn, gr, control, env, NULL};
    return R_ExecWithCleanup(run, &s, cleanup, &s);
}

static const R_CallMethodDef calls[] = {
    {"fmm_solve", (DL_FUNC) &fmm_solve, 5},
    {NULL, NULL, 0}
};

void attribute_visible R_init_admbfmm(DllInfo *dll) {
    R_registerRoutines(dll, NULL, calls, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
