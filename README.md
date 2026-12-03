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

The energy package for R implements several methods in multivariate analysis
and multivariate inference based on the energy distance, which characterizes
equality of distributions. 

Distance correlation (multivariate independence), disco (nonparametric extension
of ANOVA), and goodness-of-fit tests are examples of some of the methods included.

energy is named based on the analogy with potential energy in physics. See
the references in the manual for more details. 

[![CRAN_Status_Badge](http://www.r-pkg.org/badges/version/energy)]https://cran.r-project.org/package=energy)