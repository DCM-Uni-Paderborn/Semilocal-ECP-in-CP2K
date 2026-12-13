// Validation only. Compare ordinary TF32 and TF32x3 at identical scope.
__device__ float chop_tf32(double x) {
  unsigned int bits;
  asm("cvt.rna.tf32.f32 %0, %1;" : "=r"(bits) : "f"(float(x)));
  return __uint_as_float(bits);
}

__global__ void split_tf32(const double *input, float *parts, int count) {
  int i = blockDim.x * blockIdx.x + threadIdx.x;
  if (i >= count)
    return;
  float hi = chop_tf32(input[i]);
  parts[i] = hi;
  parts[i + count] = chop_tf32(input[i] - double(hi));
}

__global__ void store_tf32(const float *input, double *out, int count) {
  int i = blockDim.x * blockIdx.x + threadIdx.x;
  if (i < count)
    out[i] = input[i];
}

void tf_product(Workspace &work, bool transpose, int m, int n, int inner,
                const double *left, const double *right, double *out,
                bool triple) {
  int na = m * inner, nb = n * inner, nc = m * n;
  float *a = nullptr;
  check(cudaMallocAsync(
      &a, sizeof(float) * (2 * size_t(na) + 2 * size_t(nb) + nc), work.stream));
  float *b = a + 2 * na, *c = b + 2 * nb;
  split_tf32<<<(na + 255) / 256, 256, 0, work.stream>>>(left, a, na);
  split_tf32<<<(nb + 255) / 256, 256, 0, work.stream>>>(right, b, nb);
  check(cudaGetLastError());
  auto gemm = [&](const float *x, const float *y, float beta) {
    float one = 1.;
    check(cublasGemmEx(work.handle, transpose ? CUBLAS_OP_T : CUBLAS_OP_N,
                       CUBLAS_OP_N, m, n, inner, &one, x, CUDA_R_32F,
                       transpose ? inner : m, y, CUDA_R_32F, inner, &beta, c,
                       CUDA_R_32F, m, CUBLAS_COMPUTE_32F_FAST_TF32,
                       CUBLAS_GEMM_DEFAULT));
  };
  if (triple) {
    gemm(a + na, b, 0.f);
    gemm(a, b + nb, 1.f);
  }
  gemm(a, b, triple ? 1.f : 0.f);
  store_tf32<<<(nc + 255) / 256, 256, 0, work.stream>>>(c, out, nc);
  check(cudaGetLastError());
  check(cudaFreeAsync(a, work.stream));
}
