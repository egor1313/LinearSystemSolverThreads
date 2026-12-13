#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <pthread.h>
#include <vector>

constexpr std::size_t block_size = 32;

template <typename T> struct Rotation {
  std::size_t first, second;
  T cos, sin;

  void apply(T &x, T &y) const {
    const T upper = cos * x + sin * y;
    const T lower = cos * y - sin * x;
    x = upper;
    y = lower;
  }

  void apply_rows(T *A, std::size_t n, std::size_t begin,
                  std::size_t end) const {
    T *upper = A + first * n;
    T *lower = A + second * n;
    for (std::size_t j = begin; j < end; ++j)
      apply(upper[j], lower[j]);
  }
};

template <typename T> struct WorkerData {
  std::size_t n, tid, p;
  T *A, *B, *X, *sums;
  T eps;
  int result;
  pthread_barrier_t *barrier;
  std::vector<Rotation<T>> *rotations;
};

template <typename T>
void prepare_column_block(WorkerData<T> &d, std::size_t begin,
                          std::size_t end) {
  d.rotations->clear();
  for (std::size_t col = begin; col < end; ++col) {
    for (std::size_t row = col + 1; row < d.n; ++row) {
      const T x = d.A[col * d.n + col];
      const T y = d.A[row * d.n + col];
      if (std::abs(y) <= 1e-16 * std::abs(x))
        continue;

      const T length = std::sqrt(x * x + y * y);
      Rotation<T> rotation{col, row, x / length, y / length};
      rotation.apply_rows(d.A, d.n, col, end);
      rotation.apply(d.B[col], d.B[row]);
      d.rotations->push_back(rotation);
    }
  }
}

template <typename T> void forward_elimination(WorkerData<T> &d) {
  for (std::size_t begin = 0; begin < d.n - 1; begin += block_size) {
    const std::size_t end = std::min(begin + block_size, d.n);
    if (d.tid == 0)
      prepare_column_block(d, begin, end);
    pthread_barrier_wait(d.barrier);

    const std::size_t first = end + (d.n - end) * d.tid / d.p;
    const std::size_t last = end + (d.n - end) * (d.tid + 1) / d.p;
    for (std::size_t j = first; j < last; j += block_size) {
      const std::size_t stop = std::min(j + block_size, last);
      for (const auto &rotation : *d.rotations)
        rotation.apply_rows(d.A, d.n, j, stop);
    }
    pthread_barrier_wait(d.barrier);
  }
}

template <typename T> void *rotation_worker(void *arg) {
  auto &d = *static_cast<WorkerData<T> *>(arg);
  forward_elimination(d);

  for (std::size_t i = 0; i < d.n; ++i) {
    if (std::abs(d.A[i * d.n + i]) <= d.eps) {
      d.result = -1;
      return nullptr;
    }
  }

  for (std::size_t row = d.n; row > 0; --row) {
    const std::size_t i = row - 1;
    if (i % d.p == d.tid)
      d.X[i] = (d.B[i] - d.sums[i]) / d.A[i * d.n + i];
    pthread_barrier_wait(d.barrier);
    for (std::size_t j = d.tid; j < i; j += d.p)
      d.sums[j] += d.A[j * d.n + i] * d.X[i];
  }
  return nullptr;
}

template <typename T>
int parallel_startup(std::size_t n, T *A, T *B, T *X, std::size_t p, T eps) {
  std::vector<pthread_t> threads(p);
  std::vector<WorkerData<T>> data(p);
  std::vector<T> sums(n);
  std::vector<Rotation<T>> rotations;
  rotations.reserve(n * block_size);
  pthread_barrier_t barrier;
  if (pthread_barrier_init(&barrier, nullptr, static_cast<unsigned>(p)) != 0)
    return -1;

  for (std::size_t t = 0; t < p; ++t) {
    data[t] = {n, t, p, A, B, X, sums.data(), eps, 0, &barrier, &rotations};
    if (pthread_create(&threads[t], nullptr, rotation_worker<T>, &data[t]) != 0)
      std::abort();
  }
  for (auto thread : threads)
    if (pthread_join(thread, nullptr) != 0)
      std::abort();

  pthread_barrier_destroy(&barrier);
  return data[0].result;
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
