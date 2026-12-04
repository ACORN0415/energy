#include <cmath>
#include <Rcpp.h>
using namespace Rcpp;

/*
 Author: Maria L. Rizzo
 energy package
 github.com/mariarizzo/energy
 */


// [[Rcpp::export]]
NumericMatrix calc_dist(NumericMatrix x) {
  const int n = x.nrow(), d = x.ncol();
  NumericMatrix Dx(n, n);
  const double *input = x.begin();
  double *output = Dx.begin();

  // Each worker writes two cells for each pair, preserving feature order.
  #pragma omp parallel for schedule(guided) if(n >= 256)
  for (int i = 0; i < n; ++i) {
    const size_t offset_i = static_cast<size_t>(i) * n;
    output[offset_i + i] = 0.0;
    for (int j = i + 1; j < n; ++j) {
      double total = 0.0;
      for (int k = 0; k < d; ++k) {
        const size_t offset = static_cast<size_t>(k) * n;
        const double difference = input[offset + i] - input[offset + j];
        total += difference * difference;
      }
      const double distance = std::sqrt(total);
      output[offset_i + j] = distance;
      output[static_cast<size_t>(j) * n + i] = distance;
    }
  }
  return Dx;
}


