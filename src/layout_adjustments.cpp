#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
using namespace Rcpp;

// Exchange existing slots only. For a pair of nodes i, j the increase in
// squared distance to their fixed group means is 2 * (pi - pj) . (mi - mj).
// Recomputing the means after a pass can only reduce the cost further.
// [[Rcpp::export]]
NumericMatrix ggnv_swap_slots_cpp(NumericMatrix start, IntegerVector group,
                                  double strength) {
  int n = start.nrow();
  if (start.ncol() != 2 || group.size() != n || !std::isfinite(strength) || strength < 0)
    stop("Invalid slot inputs.");
  NumericMatrix xy = clone(start);
  std::vector<int> count(n + 1, 0);
  std::vector<double> cx(n + 1), cy(n + 1);
  for (int i = 0; i < n; i++) {
    if (group[i] < 0 || group[i] > n)
      stop("Invalid module index.");
    ++count[group[i]];
  }
  // Bound the work and retain a preference for the original placement.
  int budget = int(std::ceil(std::min(strength, 4.0) * (n - count[0])));
  for (int pass = 0; pass < 8 && budget > 0; pass++) {
    std::fill(cx.begin(), cx.end(), 0.);
    std::fill(cy.begin(), cy.end(), 0.);
    for (int i = 0; i < n; i++) {
      int k = group[i];
      cx[k] += xy(i, 0) / count[k];
      cy[k] += xy(i, 1) / count[k];
    }
    bool changed = false;
    for (int i = 0; i < n && budget > 0; i++) {
      if (i % 256 == 0)
        checkUserInterrupt();
      int k = group[i];
      if (!k)
        continue;
      int best = i;
      double gain = 0;
      for (int j = i + 1; j < n; j++) {
        int h = group[j];
        if (!h || k == h)
          continue;
        double dx = xy(i, 0) - xy(j, 0), dy = xy(i, 1) - xy(j, 1);
        // After exchange the loss is +2*(pi-pj).(mi-mj). Prefer the
        // largest improvement after accounting for the move distance.
        double value = -2 * (dx * (cx[k] - cx[h]) + dy * (cy[k] - cy[h])) -
                       (dx * dx + dy * dy) / (1 + 4 * strength);
        if (value > gain) {
          best = j;
          gain = value;
        }
      }
      if (best != i) {
        for (int col = 0; col < 2; col++)
          std::swap(xy(i, col), xy(best, col));
        changed = true;
        --budget;
      }
    }
    if (!changed)
      break;
  }
  return xy;
}

// Spatial bins bound the neighbor search. Coordinates have unit long side.
// Alternating the sweep direction reduces traversal bias. No RNG is consumed.
// [[Rcpp::export]]
NumericMatrix ggnv_separate_cpp(NumericMatrix start, NumericVector radius,
                                double half_width = 0.5, double half_height = 0.5) {
  NumericMatrix xy = clone(start);
  const double limit[2] = {half_width, half_height};
  const int n = xy.nrow();
  if (xy.ncol() != 2 || radius.size() != n || n < 1 ||
      !(half_width > 0 && half_width <= .5 && half_height > 0 && half_height <= .5))
    stop("Invalid geometry.");
  for (int i = 0; i < n; i++) {
    if (!std::isfinite(radius[i]) || radius[i] < 0 || radius[i] > 1 ||
        !std::isfinite(xy(i, 0)) || !std::isfinite(xy(i, 1)))
      stop("Invalid point geometry.");
    for (int col = 0; col < 2; col++) {
      if (limit[col] < .5)
        xy(i, col) = std::max(-limit[col], std::min(limit[col], xy(i, col)));
    }
  }
  const double side = std::max(2 * max(radius), 1. / 512);
  const int cells = int(std::ceil(1.0 / side)) + 3;
  std::vector<int> head(cells * cells, -1), next(n);
  auto cell = [=](double val) {
    return 1 + int(std::max(0., std::min(1., val + .5)) / side);
  };
  for (int rep = 0; rep < 3000; rep++) {
    if (rep % 20 == 0)
      checkUserInterrupt();
    std::fill(head.begin(), head.end(), -1);
    double err = 0.;
    for (int t = 0; t < n; t++) {
      int i = rep % 2 ? t : n - t - 1;
      int pos = cell(xy(i, 0)) + cells * cell(xy(i, 1));
      for (int row = -cells; row <= cells; row += cells) {
        for (int slot = pos + row - 1; slot <= pos + row + 1; slot++) {
          for (int j = head[slot]; j != -1; j = next[j]) {
            double x = xy(i, 0) - xy(j, 0), y = xy(i, 1) - xy(j, 1);
            double sq = x * x + y * y, r = radius[i] + radius[j];
            if (sq >= r * r)
              continue;
            if (sq == 0) {
              double angle = (i + 2. * j) * 2.399963229728653;
              x = 1e-12 * std::cos(angle);
              y = 1e-12 * std::sin(angle);
              sq = 1e-24;
            }
            double d = std::sqrt(sq);
            err = std::max(err, r - d);
            double k = .68 * (r - d) / d;
            xy(i, 0) += k * x;
            xy(j, 0) -= k * x;
            xy(i, 1) += k * y;
            xy(j, 1) -= k * y;
            for (int col = 0; col < 2; col++) {
              xy(i, col) = std::max(-limit[col], std::min(limit[col], xy(i, col)));
              xy(j, col) = std::max(-limit[col], std::min(limit[col], xy(j, col)));
            }
          }
        }
      }
      pos = cell(xy(i, 0)) + cells * cell(xy(i, 1));
      next[i] = head[pos];
      head[pos] = i;
    }
    if (err < 1e-9)
      return xy;
  }
  warning("Some nodes may still overlap. Enlarge the network panel or reduce node sizes or padding.");
  return xy;
}
