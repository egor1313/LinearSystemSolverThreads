#pragma once
#include <algorithm>
// #include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <pthread.h>
#include <vector>

template <typename T>
void rotate(std::size_t n, T *A, T *B, std::size_t c, std::size_t i,
            std::size_t j) {
  T x = A[i * n + c], y = A[j * n + c];
  if (i == j || std::abs(y) <= 1e-16 * std::abs(x))
    return;
  T l = std::hypot(x, y), co = x / l, si = y / l, bi = B[i], bj = B[j];
  B[i] = bi * co + bj * si;
  B[j] = -bi * si + bj * co;
  for (std::size_t o = c; o < n; ++o) {
    T ai = A[i * n + o], aj = A[j * n + o];
    A[i * n + o] = ai * co + aj * si;
    A[j * n + o] = -ai * si + aj * co;
  }
}
template <typename T> struct WorkerData {
  std::size_t n, tid, p;
  T *A, *B, *X, *sums, eps;
  int result;
  pthread_barrier_t *barrier;
  double forward_wait = 0, backward_wait = 0;
};
template <typename T> void *rotation_worker(void *arg) {
  auto *d = static_cast<WorkerData<T> *>(arg);
  for (std::size_t w = 0; w + 2 < 2 * d->n; ++w) {
    std::size_t first = w < d->n - 1 ? 0 : w - (d->n - 2);
    for (std::size_t c = first + d->tid; c <= w / 2; c += d->p) {
      std::size_t r = d->n - 1 + 2 * c - w;
      rotate(d->n, d->A, d->B, c, r - 1, r);
    }
    pthread_barrier_wait(d->barrier);
    /*
    auto s = std::chrono::steady_clock::now();
    pthread_barrier_wait(d->barrier);
    auto e = std::chrono::steady_clock::now();
    d->forward_wait += std::chrono::duration<double>(e - s).count();*/
  }
  for (std::size_t i = 0; i < d->n; ++i)
    if (std::abs(d->A[i * d->n + i]) <= d->eps) {
      d->result = -1;
      return nullptr;
    }
  for (std::size_t row = d->n; row > 0; --row) {
    std::size_t i = row - 1;
    if (i % d->p == d->tid)
      d->X[i] = (d->B[i] - d->sums[i]) / d->A[i * d->n + i];
    pthread_barrier_wait(d->barrier);
    /*auto s = std::chrono::steady_clock::now();
    pthread_barrier_wait(d->barrier);
    auto e = std::chrono::steady_clock::now();
    d->backward_wait += std::chrono::duration<double>(e - s).count();*/
    for (std::size_t j = d->tid; j < i; j += d->p)
      d->sums[j] += d->A[j * d->n + i] * d->X[i];
  }
  return nullptr;
}
template <typename T>
int parallel_startup(std::size_t n, T *A, T *B, T *X, std::size_t p, T eps) {
  std::vector<pthread_t> th(p);
  std::vector<WorkerData<T>> d(p);
  std::vector<T> sums(n);
  pthread_barrier_t barrier;
  if (pthread_barrier_init(&barrier, nullptr, (unsigned)p) != 0)
    return -1;
  for (std::size_t t = 0; t < p; ++t) {
    d[t] = {n, t, p, A, B, X, sums.data(), eps, 0, &barrier};
    if (pthread_create(&th[t], nullptr, rotation_worker<T>, &d[t]) != 0)
      std::abort();
  }
  for (auto &x : th)
    if (pthread_join(x, nullptr) != 0)
      std::abort();
  /*for (std::size_t t = 0; t < p; ++t)
    std::printf("Thread %zu: forward wait = %.6f s, backward wait = %.6f s\n",
                t, d[t].forward_wait, d[t].backward_wait);*/
  pthread_barrier_destroy(&barrier);
  return d[0].result;
}
template <typename T>
int solve(std::size_t n, T *A, T *B, T *X, std::size_t p) {
  if (!n || !p)
    return -1;
  p = std::min(p, n);
  T scale = 0;
  for (std::size_t i = 0; i < n * n; ++i)
    scale = std::max(scale, std::abs(A[i]));
  return parallel_startup(n, A, B, X, p,
                          std::numeric_limits<T>::epsilon() * n * scale);
}
