/*
   dcov.c: distance correlation and covariance statistics
   and dCov test for multivariate independence

   Szekely, G.J., Rizzo, M.L., and Bakirov, N.K. (2007)
   "Measuring and testing dependence by correlation of distances"
   Annals of Statistics, Vol. 35 No. 6, pp. 2769-2794.

 Author: Maria L. Rizzo
 energy package
 github.com/mariarizzo/energy

 */

#include <float.h>
#include <stdint.h>
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>

extern void permute(int *J, int n);

/* Match the row sums and upper-triangle orientation of the original Akl.
   For R's column-major input, walking columns first gives contiguous reads
   while still adding the original elements in order within each row. */
static void center_distances(const double *input, int n, int row_major,
                             double *centered, double *mean)
{
    double overall = 0.0;
    if (row_major) {
        for (int k = 0; k < n; ++k) {
            const double *row = input + (size_t) k * n;
            double sum = 0.0;
            for (int j = 0; j < n; ++j)
                sum += row[j];
            mean[k] = sum;
        }
    } else {
        for (int k = 0; k < n; ++k)
            mean[k] = 0.0;
        for (int j = 0; j < n; ++j) {
            const double *column = input + (size_t) j * n;
            for (int k = 0; k < n; ++k)
                mean[k] += column[k];
        }
    }
    for (int k = 0; k < n; ++k) {
        overall += mean[k];
        mean[k] /= (double) n;
    }
    overall /= (double) n * n;

    if (row_major) {
        for (int k = 0; k < n; ++k) {
            const size_t row = (size_t) k * n;
            for (int j = k; j < n; ++j) {
                const double value = input[row + j] - mean[k] - mean[j] + overall;
                centered[row + j] = value;
                centered[(size_t) j * n + k] = value;
            }
        }
    } else {
        for (int j = 0; j < n; ++j) {
            const size_t column = (size_t) j * n;
            for (int k = 0; k <= j; ++k) {
                const double value = input[column + k] - mean[k] - mean[j] + overall;
                centered[(size_t) k * n + j] = value;
                centered[column + k] = value;
            }
        }
    }
}

/* Read the original matrix buffers directly and keep only two contiguous
   centered matrices. All reductions preserve the original addition order. */
static void distance_covariance(const double *x, const double *y, int n,
                                int row_major, int replicates, double *reps,
                                double *dcov, double *pval)
{
    if (n < 0 || (n > 0 && (size_t) n > SIZE_MAX / sizeof(double) / (size_t) n))
        error("distance matrix dimensions are too large");
    const size_t cells = (size_t) n * n;
    const double n2 = (double) n * n;
    double *a = (double *) R_alloc(cells, sizeof(double));
    double *b = (double *) R_alloc(cells, sizeof(double));
    double *mean = (double *) R_alloc(n, sizeof(double));

    center_distances(x, n, row_major, a, mean);
    center_distances(y, n, row_major, b, mean);

    for (int k = 0; k < 4; ++k)
        dcov[k] = 0.0;
    for (size_t k = 0; k < cells; ++k) {
        dcov[0] += a[k] * b[k];
        dcov[2] += a[k] * a[k];
        dcov[3] += b[k] * b[k];
    }
    for (int k = 0; k < 4; ++k) {
        dcov[k] /= n2;
        dcov[k] = dcov[k] > 0.0 ? sqrt(dcov[k]) : 0.0;
    }
    const double variance = dcov[2] * dcov[3];
    dcov[1] = variance > DBL_EPSILON ? dcov[0] / sqrt(variance) : 0.0;

    if (replicates <= 0)
        return;
    if (!(dcov[1] > 0.0)) {
        *pval = 1.0;
        return;
    }

    /* Preserve RNG order on the R thread and assign complete replicates to
       workers. Workers never call the R API. */
    const int batch = replicates < 64 ? replicates : 64;
    int *perm = (int *) R_alloc(n, sizeof(int));
    int *perms = (int *) R_alloc((size_t) batch * n, sizeof(int));
    int exceedances = 0;
    for (int i = 0; i < n; ++i)
        perm[i] = i;

    GetRNGstate();
    for (int first = 0; first < replicates;) {
        const int remaining = replicates - first;
        const int count = remaining < batch ? remaining : batch;
        for (int r = 0; r < count; ++r) {
            permute(perm, n);
            for (int i = 0; i < n; ++i)
                perms[(size_t) r * n + i] = perm[i];
        }

        #pragma omp parallel for schedule(static) if(count > 1)
        for (int r = 0; r < count; ++r) {
            const int *order = perms + (size_t) r * n;
            double result = 0.0;
            for (int row = 0; row < n; ++row) {
                const double *a_row = a + (size_t) row * n;
                const double *b_row = b + (size_t) order[row] * n;
                for (int col = 0; col < n; ++col)
                    result += a_row[col] * b_row[order[col]];
            }
            result /= n2;
            reps[first + r] = sqrt(result);
        }

        for (int r = 0; r < count; ++r)
            if (reps[first + r] >= dcov[0])
                ++exceedances;
        first += count;
    }
    *pval = ((double) exceedances + 1.0) / ((double) replicates + 1.0);
    PutRNGstate();
}

/* Registered legacy native interfaces still accept row-major input. */
void dCOVtest(double *x, double *y, int *nrow, int *nreps,
              double *reps, double *dcov, double *pval)
{
    distance_covariance(x, y, *nrow, 1, *nreps, reps, dcov, pval);
}

void dCOV(double *x, double *y, int *nrow, double *dcov)
{
    distance_covariance(x, y, *nrow, 1, 0, NULL, dcov, NULL);
}

static int all_finite(SEXP x)
{
    const double *values = REAL(x);
    for (R_xlen_t i = 0; i < XLENGTH(x); ++i)
        if (!R_FINITE(values[i]))
            return 0;
    return 1;
}

SEXP dCOVmatrix(SEXP x, SEXP y, SEXP replicates)
{
    const int n = nrows(x), count = asInteger(replicates);
    if (!isMatrix(x) || !isMatrix(y) || n != ncols(x) || n != nrows(y) ||
            n != ncols(y) || count < 0)
        error("invalid distance matrices or number of replicates");
    x = PROTECT(coerceVector(x, REALSXP));
    y = PROTECT(coerceVector(y, REALSXP));
    if (!all_finite(x) || !all_finite(y)) {
        UNPROTECT(2);
        return R_NilValue;
    }

    SEXP result = PROTECT(allocVector(VECSXP, 3));
    SEXP names = PROTECT(allocVector(STRSXP, 3));
    SEXP dcov = PROTECT(allocVector(REALSXP, 4));
    const R_xlen_t reps_length = count > 0 ? count : 1;
    SEXP reps = PROTECT(allocVector(REALSXP, reps_length));
    SEXP pval = PROTECT(ScalarReal(1.0));
    for (R_xlen_t i = 0; i < reps_length; ++i)
        REAL(reps)[i] = 0.0;
    distance_covariance(REAL(x), REAL(y), n, 0, count, REAL(reps), REAL(dcov), REAL(pval));

    SET_VECTOR_ELT(result, 0, dcov);
    SET_VECTOR_ELT(result, 1, reps);
    SET_VECTOR_ELT(result, 2, pval);
    SET_STRING_ELT(names, 0, mkChar("DCOV"));
    SET_STRING_ELT(names, 1, mkChar("reps"));
    SET_STRING_ELT(names, 2, mkChar("pval"));
    setAttrib(result, R_NamesSymbol, names);
    UNPROTECT(7);
    return result;
}
