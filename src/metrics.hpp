#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <pthread.h>
#include <stdexcept>
#include <vector>
template <typename T> struct ResidualWorkerData {
  std::size_t n, tid, p;
  const T *a, *b, *x;
  T rn, bn;
};
template <typename T> void *residual_worker(void *arg) {
  auto *d = static_cast<ResidualWorkerData<T> *>(arg);
  T rn = 0, bn = 0;
  for (std::size_t i = d->tid; i < d->n; i += d->p) {
    T r = -d->b[i];
    for (std::size_t j = 0; j < d->n; ++j)
      r += d->a[i * d->n + j] * d->x[j];
    rn = std::hypot(rn, r);
    bn = std::hypot(bn, d->b[i]);
  }
  d->rn = rn;
  d->bn = bn;
  return nullptr;
}
template <typename T>
T relative_residual(std::size_t n, const T *a, const T *b, const T *x,
                    std::size_t p = 1) {
  if (!n || !p)
    throw std::invalid_argument("Invalid dimensions");
  p = std::min(p, n);
  std::vector<pthread_t> th(p);
  std::vector<ResidualWorkerData<T>> d(p);
  for (std::size_t t = 0; t < p; ++t) {
    d[t] = {n, t, p, a, b, x, 0, 0};
    if (pthread_create(&th[t], nullptr, residual_worker<T>, &d[t]) != 0)
      std::abort();
  }
  for (auto &v : th)
    if (pthread_join(v, nullptr) != 0)
      std::abort();
  T rn = 0, bn = 0;
  for (const auto &v : d) {
    rn = std::hypot(rn, v.rn);
    bn = std::hypot(bn, v.bn);
  }
  if (bn <= rn * 1e-16)
    throw std::runtime_error("Too big relative_residual");
  return rn / bn;
}
template <typename T> T solution_error(std::size_t n, const T *x) {
  T r = 0;
  for (std::size_t i = 0; i < n; ++i)
    r = std::hypot(r, x[i] - ((i % 2 == 0) ? T{1} : T{0}));
  return r;
}
