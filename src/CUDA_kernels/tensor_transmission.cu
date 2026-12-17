// SPDX-License-Identifier: GPL-3.0-or-later

#include "../forward_model/transmission/transmission.h"
#include "data_management_kernels.h"
#include "error_check.h"
#include <algorithm>
#include <stdexcept>
#include <type_traits>

#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ < 800
#error "Build tensor transmission for SM80 or later"
#endif

namespace bear {
namespace {

// Tile both axes of the triangular ray-by-layer matrix. The wavelength
// tile always contains 32 columns. Zero padding is local to the final MMA.
constexpr int tile = 128;

template<class Reciprocal>
__global__ void chordLengths(int levels, const double* z_values, double radius, float* path,
                             Reciprocal* inverse_thickness, double* weights)
{
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  // Cloud depth is per layer. Reuse its conversion factor across all wavelengths.
  if (inverse_thickness && idx > 0 && idx < levels)
    inverse_thickness[idx] = 1.0 / (z_values[idx] - z_values[idx-1]);

  // Combine the two trapezoids that share each tangent ray. At the
  // bottom only the upper interval contributes. The top ray is transparent.
  if (idx < levels-1)
    weights[idx] = (radius + z_values[idx]) * (z_values[idx+1] - z_values[idx ? idx-1 : 0]);

  const int t = idx / levels;
  const int i = idx % levels;
  if (i < t || i >= levels-1) return;

  const double z = z_values[t];
  const double lo = z_values[i];
  const double hi = z_values[i+1];
  const double outer = sqrt((hi-z)*(2*radius+hi+z));
  const double inner = sqrt((lo-z)*(2*radius+lo+z));
  // Rationalize the difference to avoid subtracting nearly equal chords.
  path[idx] = hi == lo ? 0 : (hi-lo)*(2*radius+hi+lo)/(outer+inner);
}

__device__ __forceinline__ unsigned rounded(float x)
{
  unsigned bits;
  asm("cvt.rna.tf32.f32 %0, %1;" : "=r"(bits) : "f"(x));
  return bits;
}

__device__ __forceinline__ void multiply(float* sum, const unsigned* a, const unsigned* b)
{
  asm("mma.sync.aligned.m16n8k8.row.col.f32.tf32.tf32.f32 "
      "{%0,%1,%2,%3}, {%4,%5,%6,%7}, {%8,%9}, {%0,%1,%2,%3};"
      : "+f"(sum[0]), "+f"(sum[1]), "+f"(sum[2]), "+f"(sum[3])
      : "r"(a[0]), "r"(a[1]), "r"(a[2]), "r"(a[3]), "r"(b[0]), "r"(b[1]));
}

__device__ __forceinline__ void splitValue(float x, unsigned& hi, unsigned& lo)
{
  hi = rounded(x);
  lo = rounded(x - __uint_as_float(hi));
}

// Each warp integrates groups of eight tangent rays for 32 wavelengths.
// A holds 16 wavelengths at a time. B repeats the weights in each column,
// so lane zero of each four-lane group writes the two results in column 0.
__device__ __forceinline__ void integrateSplitArea(
    int length, const double* weights, const float* blocked, float* partial)
{
  const int group = threadIdx.x / 4;
  const int lane = threadIdx.x % 4;
  #pragma unroll
  for (int offset = 0; offset < 32; offset += 16)
  {
    float sum[2] = {};
    for (int k = threadIdx.y*8; k < length; k += blockDim.y*8)
    {
      unsigned a[4], residual_a[4], b[2], residual_b[2];
      #pragma unroll
      for (int i = 0; i < 2; ++i)
      {
        const int t = k + lane + 4*i;
        splitValue(t < length ? static_cast<float>(weights[t]) : 0, b[i], residual_b[i]);
      }
      #pragma unroll
      for (int i = 0; i < 4; ++i)
      {
        const int t = k + lane + 4*(i/2);
        const int column = offset + group + 8*(i%2);
        splitValue(t < length ? blocked[t*32 + column] : 0, a[i], residual_a[i]);
      }

      float leading[4] = {}, correction[4] = {};
      multiply(leading, a, b);
      multiply(correction, a, residual_b);
      multiply(correction, residual_a, b);
      sum[0] += leading[0] + correction[0];
      sum[1] += leading[2] + correction[2];
    }
    if (lane == 0)
    {
      const int index = threadIdx.y*32 + offset + group;
      partial[index] = sum[0];
      partial[index+8] = sum[1];
    }
  }
}

// One warp owns 8 or 16 tangent rays and four groups of 8 wavelengths.
// Keep the accumulators alive across all layer tiles intersecting these rays.
template<bool fp64, class Reciprocal>
__device__ __forceinline__ void tensorDepths(
    int ray_base, int levels, int count, const Reciprocal* inverse_thickness,
    const float* path, const float* absorption, const float* scattering,
    const float* cloud_depth, float* layers, float* transmission)
{
  const int w = blockIdx.x * 32 + threadIdx.x;
  const int n = levels-1;
  constexpr int rows_per_warp = fp64 ? 8 : 16;
  const int group = threadIdx.x / 4;
  const int lane = threadIdx.x % 4;
  const int first = threadIdx.y * rows_per_warp;
  const int row = first + group;
  std::conditional_t<fp64, double, float> sums[4][rows_per_warp/4] = {};
  float corrections[4][4] = {};
  const int ray = ray_base + row;
  for (int base = ray_base; base < n; base += tile)
  {
    const int length = min(tile, n-base);
    // Reuse the result tile while staging adjacent levels. The extra row
    // is the top boundary shared with the next layer tile.
    for (int i = threadIdx.y; i <= length; i += blockDim.y)
    {
      const int level = base + i;
      float value = 0;
      if (w < count)
      {
        const size_t idx = size_t(level)*count + w;
        value = absorption[idx];
        if (scattering) value += scattering[idx];
        if (cloud_depth && level > 0)
        {
          if constexpr (!fp64)
            value = fmaf(cloud_depth[idx-count], inverse_thickness[level], value);
          else
            value += cloud_depth[idx-count] * inverse_thickness[level];
        }
      }
      transmission[i*32 + threadIdx.x] = value;
    }
    __syncthreads();
    for (int i = threadIdx.y; i < length; i += blockDim.y)
      layers[i*32 + threadIdx.x] =
        transmission[i*32 + threadIdx.x] + transmission[(i+1)*32 + threadIdx.x];
    __syncthreads();

    // The first tile is triangular. Later tiles contain only higher layers.
    const int begin = base == ray_base ? first : 0;
    if constexpr (fp64)
    {
      #pragma unroll 4
      for (int k = begin; k < length; k += 4)
      {
        const int layer = k + lane;
        const double a = ray < n && base + layer >= ray && layer < length
          ? path[ray*levels + base + layer] : 0;
        #pragma unroll
        for (int j = 0; j < 4; ++j)
        {
          const double b = layer < length ? layers[layer*32 + 8*j + group] : 0;
          asm("mma.sync.aligned.m8n8k4.row.col.f64.f64.f64.f64 "
              "{%0,%1}, {%2}, {%3}, {%0,%1};"
              : "+d"(sums[j][0]), "+d"(sums[j][1]) : "d"(a), "d"(b));
        }
      }
    }
    else
    {
      // Approximate A*B with Ah*Bh + Ah*Bl + Al*Bh. Accumulate both
      // cross terms separately from the high product to limit rounding.
      #pragma unroll 2
      for (int k = begin; k < length; k += 8)
      {
        unsigned a[4], residual_a[4];
        #pragma unroll
        for (int i = 0; i < 4; ++i)
        {
          const int t = ray + (i%2)*8;
          const int layer = k + lane + (i/2)*4;
          const float x = t < n && base + layer >= t && layer < length
            ? path[t*levels + base + layer] : 0;
          splitValue(x, a[i], residual_a[i]);
        }
        #pragma unroll
        for (int j = 0; j < 4; ++j)
        {
          unsigned b[2], residual_b[2];
          #pragma unroll
          for (int i = 0; i < 2; ++i)
          {
            const int layer = k + lane + 4*i;
            const float x = layer < length ? layers[layer*32 + 8*j + group] : 0;
            splitValue(x, b[i], residual_b[i]);
          }
          multiply(sums[j], a, b);
          multiply(corrections[j], a, residual_b);
          multiply(corrections[j], residual_a, b);
        }
      }
    }

    __syncthreads();
  }

  #pragma unroll
  for (int j = 0; j < 4; ++j)
  {
    #pragma unroll
    for (int i = 0; i < rows_per_warp/4; ++i)
    {
      const int t = row + 8*(i/2);
      const int column = 8*j + 2*lane + i%2;
      float tau = static_cast<float>(sums[j][i]);
      if constexpr (!fp64) tau += corrections[j][i];
      if (ray_base + t < n) transmission[t*32 + column] = -expm1f(-tau);
    }
  }
}

template<bool fp64, bool clouds>
__global__ void tensorSpectrum(
  int count, int levels, const std::conditional_t<fp64, double, float>* inverse_thickness,
  const double* weights, double radius, double star_radius,
  const float* path, const float* absorption, const float* scattering,
  const float* cloud_depth, float* spectrum, bool residual)
{
  __shared__ float blocked[(tile+1)*32];
  __shared__ float layers[tile*32];
  const int w = blockIdx.x * 32 + threadIdx.x;
  double area = 0;
  // Integrate from the top down using the precomputed area weights.
  for (int base = ((levels-2)/tile)*tile; base >= 0; base -= tile)
  {
    tensorDepths<fp64>(base, levels, count, inverse_thickness, path, absorption, scattering,
                       clouds ? cloud_depth : nullptr, layers, blocked);
    __syncthreads();
    if constexpr (!fp64)
    {
      // The extinction tile is free after tensorDepths. Reuse it for one
      // partial per warp and wavelength, then reduce in double.
      integrateSplitArea(min(levels-1-base, tile), weights+base, blocked, layers);
      __syncthreads();
      if (threadIdx.y == 0 && w < count)
      {
        #pragma unroll
        for (int r = 0; r < tile/16; ++r) area += layers[r*32 + threadIdx.x];
      }
    }
    else if (threadIdx.y == 0 && w < count)
    {
      for (int t = min(levels-1-base, tile)-1; t >= 0; --t)
      {
        area += weights[base+t] * blocked[t*32 + threadIdx.x];
      }
    }
    __syncthreads();
  }
  if (threadIdx.y != 0 || w >= count) return;
  if (!residual) area += radius*radius;
  spectrum[w] = area / (star_radius*star_radius) * 1e6;
}

} // namespace

void TransmissionModel::checkTensorDevice()
{
  int device;
  cudaDeviceProp properties;
  if (cudaGetDevice(&device) != cudaSuccess ||
      cudaGetDeviceProperties(&properties, device) != cudaSuccess || properties.major < 8)
    throw std::invalid_argument("Tensor transmission requires an SM80+ GPU");
}

void TransmissionModel::calcTensorSpectrum(
  float* spectrum, size_t count, const float* absorption, const float* scattering,
  const float* cloud_depth, double radius, double star_radius, bool residual)
{
  // Reserve three aligned per-level regions in the existing allocation.
  // The middle region holds float reciprocals for split TF32, doubles for FP64.
  if (!tensor_altitudes_dev) allocateOnDevice(tensor_altitudes_dev, 3*nb_grid_points);
  moveToDevice(tensor_altitudes_dev, atmosphere.altitude);
  double* weights = tensor_altitudes_dev + 2*nb_grid_points;

  auto dispatch = [&](auto mode) {
    constexpr bool fp64 = decltype(mode)::value;
    using Reciprocal = std::conditional_t<fp64, double, float>;
    auto* inverse_thickness = cloud_depth
      ? reinterpret_cast<Reciprocal*>(tensor_altitudes_dev + nb_grid_points) : nullptr;
    chordLengths<<<(transmission_path_size+255)/256, 256>>>(
      nb_grid_points, tensor_altitudes_dev, radius, transmission_path_dev,
      inverse_thickness, weights);
    CUDA_CHECK_AFTER_KERNEL();

    const int blocks = (count+31)/32;
    auto launch = [&](auto cloudy) {
      constexpr bool clouds = decltype(cloudy)::value;
      tensorSpectrum<fp64, clouds><<<blocks, dim3(32, tile/(fp64 ? 8 : 16))>>>(
        count, nb_grid_points, inverse_thickness, weights, radius, star_radius,
        transmission_path_dev, absorption, scattering, cloud_depth, spectrum, residual);
    };
    if (cloud_depth) launch(std::true_type{});
    else launch(std::false_type{});
  };

  if (backend == Backend::fp64) dispatch(std::true_type{});
  else dispatch(std::false_type{});
  CUDA_CHECK_AFTER_KERNEL();
}

} // namespace bear
