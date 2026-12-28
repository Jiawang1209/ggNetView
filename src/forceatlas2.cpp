// ForceAtlas2, Jacomy et al. (2014).
// https://doi.org/10.1371/journal.pone.0098679
// Compare Gephi LayoutPlugin's ForceAtlas2 (force definitions and adaptive step).
// Undirected edges, influence 1, optional strong gravity, exact pairs, no size correction.
// cohesion = 0 disables all module information. The optional module force is specific to
// ggNetView.
#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
using std::vector;
using namespace Rcpp;

// [[Rcpp::export]]
NumericMatrix ggnv_forceatlas2_cpp(NumericMatrix start, IntegerMatrix links,
                                   NumericVector w, IntegerVector group, int steps,
                                   double scaling, double gravity, double cohesion,
                                   bool linlog, bool strong_gravity) {
  int n = start.nrow(), m = links.nrow();
  if (n < 1 || start.ncol() != 2 || links.ncol() != 2 || w.size() != m ||
      group.size() != n || !(scaling > 0) || !(gravity >= 0) || !(cohesion >= 0) ||
      steps < 0)
    stop("Invalid input");
  vector<double> x(n), y(n), mass(n, 1.), fx(n), fy(n), px(n), py(n), swing(n);
  vector<int> a(m), b(m);
  for (int e = 0; e < m; e++) {
    if (links(e, 0) < 1 || links(e, 1) < 1)
      stop("Invalid endpoint");
    a[e] = links(e, 0) - 1;
    b[e] = links(e, 1) - 1;
    if (a[e] < 0 || b[e] < 0 || a[e] >= n || b[e] >= n || !std::isfinite(w[e]) || w[e] < 0)
      stop("Invalid edge");
    ++mass[a[e]];
    ++mass[b[e]];
  }
  vector<double> cx(n + 1), cy(n + 1), total(n + 1);
  for (int i = 0; i < n; i++) {
    x[i] = start(i, 0);
    y[i] = start(i, 1);
    if (group[i] < 0 || group[i] > n || !std::isfinite(x[i] + y[i]))
      stop("Invalid node");
    total[group[i]] += mass[i];
  }
  double speed = 1, gain = 1;
  for (int t = 0; t < steps; t++) {
    if (t % 25 == 0)
      checkUserInterrupt();
    fx.swap(px);
    fy.swap(py);
    for (int i = 0; i < n; i++) {
      double pull = gravity * mass[i];
      if (!strong_gravity)
        pull /= std::max(1e-18, std::hypot(x[i], y[i]));
      fx[i] = -pull * x[i];
      fy[i] = -pull * y[i];
    }
    // Visit each pair once and apply opposite forces. No approximation.
    for (int i = 1; i < n; i++) {
      if (i % 2048 == 0)
        checkUserInterrupt();
      double sx = 0, sy = 0, k = scaling * mass[i];
      for (int j = 0; j < i; j++) {
        double dx = x[i] - x[j], dy = y[i] - y[j];
        double q = k * mass[j] / std::max(1e-18, dx * dx + dy * dy);
        sx += q * dx;
        sy += q * dy;
        fx[j] -= q * dx;
        fy[j] -= q * dy;
      }
      fx[i] += sx;
      fy[i] += sy;
    }
    for (int e = 0; e < m; e++) {
      int i = a[e], j = b[e];
      double dx = x[j] - x[i], dy = y[j] - y[i], q = w[e];
      if (linlog) {
        double d = std::sqrt(dx * dx + dy * dy);
        if (d > 0)
          q *= std::log1p(d) / d;
      }
      fx[i] += q * dx;
      fx[j] -= q * dx;
      fy[i] += q * dy;
      fy[j] -= q * dy;
    }
    // Optional spring to the current, mass-weighted module centre.
    // Group 0 includes all unassigned / Others nodes. No extra edges.
    if (cohesion > 0) {
      std::fill(cx.begin(), cx.end(), 0.);
      std::fill(cy.begin(), cy.end(), 0.);
      for (int i = 0; i < n; i++) {
        cx[group[i]] += mass[i] * x[i];
        cy[group[i]] += mass[i] * y[i];
      }
      for (int i = 0; i < n; i++) {
        int k = group[i];
        if (k == 0)
          continue;
        fx[i] += cohesion * mass[i] * (cx[k] / total[k] - x[i]);
        fy[i] += cohesion * mass[i] * (cy[k] / total[k] - y[i]);
      }
    }
    // Adapt the global speed to swinging versus effective traction.
    double S = 0, T = 0;
    for (int i = 0; i < n; i++) {
      swing[i] = mass[i] * std::hypot(fx[i] - px[i], fy[i] - py[i]);
      S += swing[i];
      T += 0.5 * mass[i] * std::hypot(fx[i] + px[i], fy[i] + py[i]);
    }
    if (!std::isfinite(S + T))
      stop("Non-finite forces. Check edge weights and force parameters.");
    if (S + T == 0)
      break;
    double opt = .05 * std::sqrt(double(n));
    double tol = std::max(std::sqrt(opt), std::min(10., opt * T / n / n));
    if (S > 2 * T) {
      if (gain > .05)
        gain *= .5;
      tol = std::max(1., tol);
    }
    double target = tol * gain * T / std::max(S, 1e-18);
    if (S > tol * T) {
      if (gain > .05)
        gain *= .7;
    } else if (speed < 1000)
      gain = std::min(1.e100, gain * 1.3);
    speed = std::min(1.5 * speed, target);
    for (int i = 0; i < n; i++) {
      double step = speed / (1. + std::sqrt(speed * swing[i]));
      x[i] += step * fx[i];
      y[i] += step * fy[i];
      if (!std::isfinite(x[i]) || !std::isfinite(y[i]))
        stop("Non-finite ForceAtlas2 coordinates.");
    }
  }
  NumericMatrix xy(n, 2);
  for (int i = 0; i < n; i++) {
    xy(i, 0) = x[i];
    xy(i, 1) = y[i];
  }
  return xy;
}
