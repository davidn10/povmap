// Leaf refresh of an xgboost squared-error model from stored leaf positions (R/xgb_sim.R). The trees keep their shapes,
// so the leaf each row falls into never changes. xgboost's "refresh" updater recomputes the leaf values tree by tree on
// new weights, and only needs the sums of gradients and weights by leaf. The arithmetic follows xgboost: predictions,
// gradients and leaf values in single precision, sums in double precision. As in its refresh updater, min_child_weight
// does not empty a leaf whose weight has become small (checked for each fit, see .xgb_leaf_cache()).
#include <Rcpp.h>
#include <vector>
#include <cstdint>
#include <cmath>
using namespace Rcpp;

// Leaf positions (rows x trees), one byte each where every position is below 256, else two bytes.
// [[Rcpp::export(rng = false)]]
RawVector leaf_pack_cpp(NumericMatrix leaf, int bytes) {
  const R_xlen_t n = leaf.size();
  RawVector out(n * bytes);
  if (bytes == 1) for (R_xlen_t i = 0; i < n; ++i) out[i] = static_cast<uint8_t>(leaf[i]);
  else {
    uint16_t* o = reinterpret_cast<uint16_t*>(RAW(out));
    for (R_xlen_t i = 0; i < n; ++i) o[i] = static_cast<uint16_t>(leaf[i]);
  }
  return out;
}

template <typename T>
static void refresh_trees(const T* L, R_xlen_t n, int nt, int nn, const std::vector<float>& y, const std::vector<float>& w,
                          float base, float eta, float lambda, float alpha, float mds, float* val) {
  std::vector<float> f(n, base);
  std::vector<double> G(nn), H(nn);
  for (int t = 0; t < nt; ++t) {
    const T* l = L + n * t; float* v = val + static_cast<R_xlen_t>(nn) * t;
    std::fill(G.begin(), G.end(), 0.0); std::fill(H.begin(), H.end(), 0.0);
    for (R_xlen_t i = 0; i < n; ++i) { float g = (f[i] - y[i]) * w[i]; G[l[i]] += g; H[l[i]] += w[i]; }
    for (int k = 0; k < nn; ++k) {
      double d = 0.0;
      if (H[k] > 0.0) {
        double g = G[k] > alpha ? G[k] - alpha : (G[k] < -alpha ? G[k] + alpha : 0.0);
        d = -g / (H[k] + lambda);
        if (mds != 0.0f && std::fabs(d) > mds) d = std::copysign(static_cast<double>(mds), d);
      }
      v[k] = static_cast<float>(d) * eta;
    }
    for (R_xlen_t i = 0; i < n; ++i) f[i] += v[l[i]];
  }
}
template <typename T>
static void add_trees(const T* L, R_xlen_t n, int nt, int nn, float base, const float* val, double* out) {
  // blocks of rows, so that the running sums stay in cache
  const R_xlen_t B = 4096; std::vector<float> f(B);
  for (R_xlen_t s = 0; s < n; s += B) {
    const R_xlen_t m = std::min(B, n - s);
    std::fill(f.begin(), f.begin() + m, base);
    for (int t = 0; t < nt; ++t) {
      const T* l = L + n * t + s; const float* v = val + static_cast<R_xlen_t>(nn) * t;
      for (R_xlen_t i = 0; i < m; ++i) f[i] += v[l[i]];
    }
    for (R_xlen_t i = 0; i < m; ++i) out[s + i] = f[i];
  }
}

// leaf: packed positions of the fitted rows. pred: a list of packed positions of the rows to predict, each with n rows
// given in npred. nn: positions per tree. Returns the list of predictions.
// [[Rcpp::export(rng = false)]]
List leaf_refresh_cpp(RawVector leaf, int bytes, int nt, int nn, NumericVector y, NumericVector w, double base, double eta,
                      double lambda, double alpha, double max_delta_step, List pred, NumericVector npred) {
  const R_xlen_t n = y.size();
  if (leaf.size() != n * nt * bytes || w.size() != n) stop("leaf_refresh_cpp: sizes do not match");
  std::vector<float> yf(y.begin(), y.end()), wf(w.begin(), w.end()), val(static_cast<size_t>(nn) * nt);
  if (bytes == 1) refresh_trees(reinterpret_cast<const uint8_t*>(RAW(leaf)), n, nt, nn, yf, wf, base, eta, lambda, alpha, max_delta_step, val.data());
  else refresh_trees(reinterpret_cast<const uint16_t*>(RAW(leaf)), n, nt, nn, yf, wf, base, eta, lambda, alpha, max_delta_step, val.data());
  List out(pred.size());
  for (int j = 0; j < pred.size(); ++j) {
    RawVector p = pred[j]; const R_xlen_t m = static_cast<R_xlen_t>(npred[j]);
    if (p.size() != m * nt * bytes) stop("leaf_refresh_cpp: sizes do not match");
    NumericVector o(m);
    if (bytes == 1) add_trees(reinterpret_cast<const uint8_t*>(RAW(p)), m, nt, nn, base, val.data(), REAL(o));
    else add_trees(reinterpret_cast<const uint16_t*>(RAW(p)), m, nt, nn, base, val.data(), REAL(o));
    out[j] = o;
  }
  return out;
}
