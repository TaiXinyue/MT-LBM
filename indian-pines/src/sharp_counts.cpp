#include <Rcpp.h>
#include <algorithm>
#include <cstdint>
#include <vector>

// The only quadratic object is the condensed double-precision distance.
// Counts are accumulated one lower-triangle column at a time. Every node pair
// and every perturbation is included; this is not a sampled approximation.
// [[Rcpp::export]]
Rcpp::NumericVector ip_sharp_distance_cpp(Rcpp::IntegerMatrix labels,
                                        const int groups) {
  const int n = labels.nrow(), B = labels.ncol();
  if (n < 3 || B < 2 || groups < 2 || groups >= n)
    Rcpp::stop("Invalid consensus dimensions or group count.");
  const R_xlen_t pairs = static_cast<R_xlen_t>(n) * (n - 1) / 2;
  std::vector<std::vector<int> > members(static_cast<size_t>(B) * groups);
  for (int b = 0; b < B; ++b) {
    for (int i = 0; i < n; ++i) {
      const int z = labels(i, b);
      if (z == NA_INTEGER || z < 1 || z > groups)
        Rcpp::stop("labels must be complete and in 1:groups.");
      members[static_cast<size_t>(b) * groups + z - 1].push_back(i);
    }
  }
  Rcpp::NumericVector distance(Rcpp::no_init(pairs));
  std::vector<unsigned int> counts(n - 1);
  R_xlen_t offset = 0;
  for (int i = 0; i < n - 1; ++i) {
    if ((i & 127) == 0) Rcpp::checkUserInterrupt();
    const int remaining = n - i - 1;
    std::fill(counts.begin(), counts.begin() + remaining, 0U);
    for (int b = 0; b < B; ++b) {
      const std::vector<int>& same =
        members[static_cast<size_t>(b) * groups + labels(i, b) - 1];
      for (auto it = std::upper_bound(same.begin(), same.end(), i);
           it != same.end(); ++it)
        ++counts[*it - i - 1];
    }
    for (int j = 0; j < remaining; ++j)
      distance[offset++] = 1.0 - static_cast<double>(counts[j]) / B;
  }
  distance.attr("Size") = n;
  distance.attr("Diag") = false;
  distance.attr("Upper") = false;
  distance.attr("method") = "one_minus_all_perturbation_co_membership";
  distance.attr("class") = "dist";
  return distance;
}
