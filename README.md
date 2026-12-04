# energy

## Performance work in this fork

Based on the CRAN Git mirror of energy 1.7-12. Set `OMP_NUM_THREADS=8` before starting R with an OpenMP-enabled build. The CPU path preserves the permutation order, p-values and R random state. The optional CUDA source under `inst/benchmarks/cuda` is a standalone prototype for centered inputs. Its GPU timings cover the permutation phase, including device allocations and transfers.

**Benchmark.** 1,024 rows and 199 permutations. Warm elapsed time was measured three times on a
Ryzen 5 5600 host. Median time went from 0.2703 s to 0.1309 s
with 8 worker(s) in the measured configuration.

```sh
git clone --branch dcov-openmp-cuda-probe https://github.com/ACORN0415/energy.git
cd energy
R CMD INSTALL .
```

energy package for R

[한국어](README.ko.md)

The energy package for R implements several methods in multivariate analysis
and multivariate inference based on the energy distance, which characterizes
equality of distributions. 

Distance correlation (multivariate independence), disco (nonparametric extension
of ANOVA), and goodness-of-fit tests are examples of some of the methods included.

energy is named based on the analogy with potential energy in physics. See
the references in the manual for more details. 

[![CRAN_Status_Badge](http://www.r-pkg.org/badges/version/energy)]https://cran.r-project.org/package=energy)

<!-- fork-validation: start -->
## Original vs. modified validation

Same inputs in separate R processes on a Ryzen 5 5600 with R 4.1.2. Synthetic inputs use seed 20261203. Timings are medians of three elapsed calls after one warm-up, in milliseconds. CPU worker counts are shown in the column headings. Extremely short timings are sensitive to call overhead.

Times include distance construction and permutations. Each call uses the same seed. The checks include the final R RNG state, replicate order and p-value. The optional standalone CUDA probe is outside this comparison.

| Input | Original 1 | Modified 1 | Modified 8 | Result |
| --- | ---: | ---: | ---: | --- |
| USArrests, 50 rows and 99 permutations | 0.483 | 0.468 | 0.578 | Identical |
| 320 rows, 127 permutations | 12.08 | 13.44 | 5.429 | Identical |
| 1200 rows, 127 permutations | 384.60 | 368.55 | 164.73 | Identical |

Results matched in all 3 cases. Equality checks cover return values, attributes and warning messages. Numeric comparisons allow a relative tolerance of 1e-12 when values are not identical.
<!-- fork-validation: end -->

## Expanded optimization

Distance construction uses CPU workers and the covariance paths reuse contiguous centered matrices. The tested covariance call fell from 211.6 ms to 78.5 ms. The permutation tests preserve replicate order and final R RNG state.

[Project benchmarks](https://github.com/ACORN0415/r-package-performance#expanded-validation)
