// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Full double-precision (FP64) GPU Smooth Particle-Mesh Ewald (SPME) reciprocal
//! force engine using NVRTC FP64 B-spline kernels and dynamically loaded `libcufft`.
//!
//! Dynamic loading avoids any link-time dependency on `libcufft.so`, so CPU-only
//! builds and `cudarc/ci-check` type-checks succeed without the CUDA FFT library,
//! while CUDA nodes automatically offload 0.5 Å order-6 PME to the GPU in FP64.

use std::ffi::{c_char, c_int, c_void, CString};
use std::sync::{Arc, OnceLock};

use cudarc::driver::{
    CudaDevice, CudaSlice, DevicePtr, DevicePtrMut, DeviceSlice, LaunchAsync, LaunchConfig,
};
use gumol_core::{Matrix3, System, UnitCell};

use crate::kernels::{self, BlockVirialScratch};
use crate::profile::GpuProfile;
use crate::GpuError;

// Standard CUDA cuFFT type constants from `cufft.h`.
const CUFFT_D2Z: c_int = 0x6a;
const CUFFT_Z2D: c_int = 0x6c;
const CUFFT_SUCCESS: c_int = 0;

// Maximum B-spline order supported in device registers (covers orders 4, 6, and 8).
const MAX_GPU_PME_ORDER: usize = 8;

type CufftHandle = c_int;
type CufftPlan3dFn = unsafe extern "C" fn(*mut CufftHandle, c_int, c_int, c_int, c_int) -> c_int;
type CufftSetStreamFn = unsafe extern "C" fn(CufftHandle, *mut c_void) -> c_int;
type CufftDestroyFn = unsafe extern "C" fn(CufftHandle) -> c_int;
type CufftExecD2ZFn = unsafe extern "C" fn(CufftHandle, *mut f64, *mut f64) -> c_int;
type CufftExecZ2DFn = unsafe extern "C" fn(CufftHandle, *mut f64, *mut f64) -> c_int;

#[cfg(unix)]
mod dl {
    use std::ffi::{c_char, c_int, c_void};

    pub const RTLD_LAZY: c_int = 0x1;
    pub const RTLD_LOCAL: c_int = 0x0;

    extern "C" {
        pub fn dlopen(filename: *const c_char, flags: c_int) -> *mut c_void;
        pub fn dlsym(handle: *mut c_void, symbol: *const c_char) -> *mut c_void;
    }
}

struct CufftApi {
    plan_3d: CufftPlan3dFn,
    set_stream: CufftSetStreamFn,
    destroy: CufftDestroyFn,
    exec_d2z: CufftExecD2ZFn,
    exec_z2d: CufftExecZ2DFn,
}

// SAFETY: cuFFT function pointers are immutable process-wide symbols from libcufft.
unsafe impl Send for CufftApi {}
unsafe impl Sync for CufftApi {}

static CUFFT_API: OnceLock<Result<CufftApi, String>> = OnceLock::new();

#[cfg(unix)]
fn load_cufft_api() -> Result<&'static CufftApi, String> {
    CUFFT_API
        .get_or_init(|| {
            let mut candidates: Vec<String> = Vec::new();
            if let Ok(custom) = std::env::var("GUMOL_CUFFT_LIB") {
                if !custom.is_empty() {
                    candidates.push(custom);
                }
            }
            for default_path in [
                "libcufft.so",
                "libcufft.so.12",
                "libcufft.so.11",
                "libcufft.so.10",
                "/usr/local/cuda/lib64/libcufft.so",
                "/usr/local/cuda/lib64/libcufft.so.12",
                "/usr/local/cuda/lib64/libcufft.so.11",
                "/usr/lib/x86_64-linux-gnu/libcufft.so",
            ] {
                candidates.push(default_path.to_string());
            }
            let mut handle: *mut c_void = std::ptr::null_mut();
            for path in &candidates {
                let Ok(cpath) = CString::new(path.as_str()) else {
                    continue;
                };
                // SAFETY: valid NUL-terminated path passed to POSIX dlopen.
                let h = unsafe { dl::dlopen(cpath.as_ptr(), dl::RTLD_LAZY | dl::RTLD_LOCAL) };
                if !h.is_null() {
                    handle = h;
                    break;
                }
            }
            if handle.is_null() {
                return Err("libcufft shared library not found on system".into());
            }
            let sym = |name: &str| -> Result<*mut c_void, String> {
                let cname = CString::new(name).expect("static symbol has no NUL");
                // SAFETY: handle is a valid non-null dlopen handle and cname is NUL-terminated.
                let ptr = unsafe { dl::dlsym(handle, cname.as_ptr() as *const c_char) };
                if ptr.is_null() {
                    Err(format!("missing symbol `{name}` in libcufft"))
                } else {
                    Ok(ptr)
                }
            };
            // SAFETY: each symbol signature matches NVIDIA's cufft.h ABI.
            unsafe {
                Ok(CufftApi {
                    plan_3d: std::mem::transmute::<*mut c_void, CufftPlan3dFn>(sym("cufftPlan3d")?),
                    set_stream: std::mem::transmute::<*mut c_void, CufftSetStreamFn>(sym(
                        "cufftSetStream",
                    )?),
                    destroy: std::mem::transmute::<*mut c_void, CufftDestroyFn>(sym(
                        "cufftDestroy",
                    )?),
                    exec_d2z: std::mem::transmute::<*mut c_void, CufftExecD2ZFn>(sym(
                        "cufftExecD2Z",
                    )?),
                    exec_z2d: std::mem::transmute::<*mut c_void, CufftExecZ2DFn>(sym(
                        "cufftExecZ2D",
                    )?),
                })
            }
        })
        .as_ref()
        .map_err(Clone::clone)
}

#[cfg(not(unix))]
fn load_cufft_api() -> Result<&'static CufftApi, String> {
    Err("dynamic libcufft loading is only supported on Unix platforms".into())
}

struct CufftPlanPair {
    device: Arc<CudaDevice>,
    api: &'static CufftApi,
    dims: [usize; 3],
    plan_d2z: CufftHandle,
    plan_z2d: CufftHandle,
}

impl CufftPlanPair {
    fn new(
        device: &Arc<CudaDevice>,
        api: &'static CufftApi,
        dims: [usize; 3],
    ) -> Result<Self, GpuError> {
        device.bind_to_thread().map_err(|e| GpuError::Driver(e.to_string()))?;
        let stream = *device.cu_stream() as *mut c_void;
        let mut plan_d2z: CufftHandle = 0;
        let mut plan_z2d: CufftHandle = 0;
        let rc1 = unsafe {
            (api.plan_3d)(
                &mut plan_d2z,
                dims[0] as c_int,
                dims[1] as c_int,
                dims[2] as c_int,
                CUFFT_D2Z,
            )
        };
        if rc1 != CUFFT_SUCCESS {
            return Err(GpuError::Driver(format!("cufftPlan3d(D2Z) failed with code {rc1}")));
        }
        let rc_s1 = unsafe { (api.set_stream)(plan_d2z, stream) };
        if rc_s1 != CUFFT_SUCCESS {
            unsafe {
                let _ = (api.destroy)(plan_d2z);
            }
            return Err(GpuError::Driver(format!("cufftSetStream(D2Z) failed with code {rc_s1}")));
        }
        let rc2 = unsafe {
            (api.plan_3d)(
                &mut plan_z2d,
                dims[0] as c_int,
                dims[1] as c_int,
                dims[2] as c_int,
                CUFFT_Z2D,
            )
        };
        if rc2 != CUFFT_SUCCESS {
            unsafe {
                let _ = (api.destroy)(plan_d2z);
            }
            return Err(GpuError::Driver(format!("cufftPlan3d(Z2D) failed with code {rc2}")));
        }
        let rc_s2 = unsafe { (api.set_stream)(plan_z2d, stream) };
        if rc_s2 != CUFFT_SUCCESS {
            unsafe {
                let _ = (api.destroy)(plan_d2z);
                let _ = (api.destroy)(plan_z2d);
            }
            return Err(GpuError::Driver(format!("cufftSetStream(Z2D) failed with code {rc_s2}")));
        }
        Ok(Self {
            device: Arc::clone(device),
            api,
            dims,
            plan_d2z,
            plan_z2d,
        })
    }
}

impl Drop for CufftPlanPair {
    fn drop(&mut self) {
        let _ = self.device.bind_to_thread();
        unsafe {
            let _ = (self.api.destroy)(self.plan_d2z);
            let _ = (self.api.destroy)(self.plan_z2d);
        }
    }
}

const PME_KERNEL_SRC: &str = r#"
#define MAX_PME_ORDER 8

__device__ __forceinline__ void atomic_add_f64(double* address, double val) {
#if __CUDA_ARCH__ >= 600
    atomicAdd(address, val);
#else
    unsigned long long int* address_as_ull = (unsigned long long int*)address;
    unsigned long long int old = *address_as_ull, assumed;
    do {
        assumed = old;
        old = atomicCAS(
            address_as_ull,
            assumed,
            __double_as_longlong(val + __longlong_as_double(assumed))
        );
    } while (assumed != old);
#endif
}

__device__ __forceinline__ int wrap_grid(int idx, int size) {
    int r = idx % size;
    return (r < 0) ? (r + size) : r;
}

// Exact match to gumol-core/src/energy/global/pme.rs::bspline_into.
__device__ __forceinline__ void bspline_into_device(
    double frac,
    int order,
    double* values,
    double* derivatives
) {
    for (int t = 0; t < order; ++t) values[t] = 0.0;
    values[0] = 1.0;
    for (int k = 2; k < order; ++k) {
        double inv_km1 = 1.0 / (double)(k - 1);
        for (int t = order - 1; t >= 0; --t) {
            double x = frac + (double)t;
            double left = (t > 0) ? values[t - 1] : 0.0;
            values[t] = (x * values[t] + ((double)k - x) * left) * inv_km1;
        }
    }
    for (int t = 0; t < order; ++t) {
        derivatives[t] = values[t] - ((t > 0) ? values[t - 1] : 0.0);
    }
    double inv_om1 = 1.0 / (double)(order - 1);
    for (int t = order - 1; t >= 0; --t) {
        double x = frac + (double)t;
        double left = (t > 0) ? values[t - 1] : 0.0;
        values[t] = (x * values[t] + ((double)order - x) * left) * inv_om1;
    }
}

extern "C" __global__ void pme_bspline_spread(
    const double* __restrict__ positions,
    const double* __restrict__ charges,
    const double* __restrict__ cell_inv,
    double* __restrict__ real_grid,
    int* __restrict__ spline_base,
    double* __restrict__ spline_w,
    double* __restrict__ spline_d,
    int n_atoms,
    int k0,
    int k1,
    int k2,
    int order
) {
    int atom = blockIdx.x * blockDim.x + threadIdx.x;
    if (atom >= n_atoms) return;

    double q = charges[atom];
    if (q == 0.0) return;

    double x = positions[3 * atom];
    double y = positions[3 * atom + 1];
    double z = positions[3 * atom + 2];

    double u0 = cell_inv[0] * x + cell_inv[1] * y + cell_inv[2] * z;
    double u1 = cell_inv[3] * x + cell_inv[4] * y + cell_inv[5] * z;
    double u2 = cell_inv[6] * x + cell_inv[7] * y + cell_inv[8] * z;

    double s0 = u0 * (double)k0;
    double s1 = u1 * (double)k1;
    double s2 = u2 * (double)k2;
    double f0 = floor(s0);
    double f1 = floor(s1);
    double f2 = floor(s2);
    int b0 = (int)f0;
    int b1 = (int)f1;
    int b2 = (int)f2;

    double w0[MAX_PME_ORDER], d0[MAX_PME_ORDER];
    double w1[MAX_PME_ORDER], d1[MAX_PME_ORDER];
    double w2[MAX_PME_ORDER], d2[MAX_PME_ORDER];
    bspline_into_device(s0 - f0, order, w0, d0);
    bspline_into_device(s1 - f1, order, w1, d1);
    bspline_into_device(s2 - f2, order, w2, d2);

    spline_base[3 * atom]     = b0;
    spline_base[3 * atom + 1] = b1;
    spline_base[3 * atom + 2] = b2;

    int stride = 3 * order;
    double* w_out = &spline_w[atom * stride];
    double* d_out = &spline_d[atom * stride];
    for (int t = 0; t < order; ++t) {
        w_out[t]             = w0[t];
        w_out[order + t]     = w1[t];
        w_out[2 * order + t] = w2[t];
        d_out[t]             = d0[t];
        d_out[order + t]     = d1[t];
        d_out[2 * order + t] = d2[t];
    }

    int k1_k2 = k1 * k2;
    for (int t0 = 0; t0 < order; ++t0) {
        int i0_off = wrap_grid(b0 - t0, k0) * k1_k2;
        double q_w0 = q * w0[t0];
        for (int t1 = 0; t1 < order; ++t1) {
            int row_off = i0_off + wrap_grid(b1 - t1, k1) * k2;
            double q_w01 = q_w0 * w1[t1];
            for (int t2 = 0; t2 < order; ++t2) {
                int idx = row_off + wrap_grid(b2 - t2, k2);
                atomic_add_f64(&real_grid[idx], q_w01 * w2[t2]);
            }
        }
    }
}

extern "C" __global__ void pme_bspline_spread_fixed(
    const double* __restrict__ positions,
    const double* __restrict__ charges,
    const double* __restrict__ cell_inv,
    unsigned long long* __restrict__ fixed_grid,
    int* __restrict__ spline_base,
    double* __restrict__ spline_w,
    double* __restrict__ spline_d,
    double fixed_scale,
    const int* __restrict__ grid_info
) {
    int n_atoms = grid_info[0];
    int k0      = grid_info[1];
    int k1      = grid_info[2];
    int k2      = grid_info[3];
    int order   = grid_info[4];
    int atom = blockIdx.x * blockDim.x + threadIdx.x;
    if (atom >= n_atoms) return;

    double q = charges[atom];
    if (q == 0.0) return;

    long long pbase = (long long)atom * 3LL;
    double x = positions[pbase];
    double y = positions[pbase + 1];
    double z = positions[pbase + 2];

    double u0 = cell_inv[0] * x + cell_inv[1] * y + cell_inv[2] * z;
    double u1 = cell_inv[3] * x + cell_inv[4] * y + cell_inv[5] * z;
    double u2 = cell_inv[6] * x + cell_inv[7] * y + cell_inv[8] * z;

    double s0 = u0 * (double)k0;
    double s1 = u1 * (double)k1;
    double s2 = u2 * (double)k2;
    double f0 = floor(s0);
    double f1 = floor(s1);
    double f2 = floor(s2);
    int b0 = (int)f0;
    int b1 = (int)f1;
    int b2 = (int)f2;

    double w0[MAX_PME_ORDER], d0[MAX_PME_ORDER];
    double w1[MAX_PME_ORDER], d1[MAX_PME_ORDER];
    double w2[MAX_PME_ORDER], d2[MAX_PME_ORDER];
    bspline_into_device(s0 - f0, order, w0, d0);
    bspline_into_device(s1 - f1, order, w1, d1);
    bspline_into_device(s2 - f2, order, w2, d2);

    spline_base[pbase]     = b0;
    spline_base[pbase + 1] = b1;
    spline_base[pbase + 2] = b2;

    long long stride = (long long)(3 * order);
    double* w_out = &spline_w[(long long)atom * stride];
    double* d_out = &spline_d[(long long)atom * stride];
    for (int t = 0; t < order; ++t) {
        w_out[t]             = w0[t];
        w_out[order + t]     = w1[t];
        w_out[2 * order + t] = w2[t];
        d_out[t]             = d0[t];
        d_out[order + t]     = d1[t];
        d_out[2 * order + t] = d2[t];
    }

    long long k1_k2 = (long long)k1 * (long long)k2;
    double q_scaled = q * fixed_scale;
    for (int t0 = 0; t0 < order; ++t0) {
        long long i0_off = (long long)wrap_grid(b0 - t0, k0) * k1_k2;
        double q_w0 = q_scaled * w0[t0];
        for (int t1 = 0; t1 < order; ++t1) {
            long long row_off = i0_off + (long long)wrap_grid(b1 - t1, k1) * (long long)k2;
            double q_w01 = q_w0 * w1[t1];
            for (int t2 = 0; t2 < order; ++t2) {
                long long idx = row_off + (long long)wrap_grid(b2 - t2, k2);
                long long fixed = llrint(q_w01 * w2[t2]);
                atomicAdd(&fixed_grid[idx], (unsigned long long)fixed);
            }
        }
    }
}

extern "C" __global__ void pme_fixed_to_double(
    const unsigned long long* __restrict__ fixed_grid,
    double* __restrict__ real_grid,
    double inv_fixed_scale,
    int n_real
) {
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < n_real) {
        real_grid[idx] = (double)((long long)fixed_grid[idx]) * inv_fixed_scale;
    }
}

extern "C" __global__ void pme_influence_convolve(
    double* __restrict__ spec_complex,
    const double* __restrict__ prefactors,
    int n_complex
) {
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= n_complex) return;
    double pref = prefactors[idx];
    spec_complex[2 * idx]     *= pref;
    spec_complex[2 * idx + 1] *= pref;
}

extern "C" __global__ void pme_influence_convolve_virial(
    double* __restrict__ spec_complex,
    const double* __restrict__ influences_virial,
    int n_complex,
    double* __restrict__ block_virials
) {
    __shared__ double s_red[512];
    double v[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < n_complex) {
        long long base = (long long)idx * 6LL;
        double pref = influences_virial[base];
        double kx   = influences_virial[base + 1];
        double ky   = influences_virial[base + 2];
        double kz   = influences_virial[base + 3];
        double fac  = influences_virial[base + 4];
        double mult = influences_virial[base + 5];

        long long cidx = (long long)idx * 2LL;
        double re = spec_complex[cidx];
        double im = spec_complex[cidx + 1];
        double weight = mult * pref * (re * re + im * im);
        double wf = weight * fac;
        v[0] = weight + wf * kx * kx;
        v[1] = wf * kx * ky;
        v[2] = wf * kx * kz;
        v[3] = wf * ky * kx;
        v[4] = weight + wf * ky * ky;
        v[5] = wf * ky * kz;
        v[6] = wf * kz * kx;
        v[7] = wf * kz * ky;
        v[8] = weight + wf * kz * kz;

        spec_complex[cidx]     = re * pref;
        spec_complex[cidx + 1] = im * pref;
    }

    int tid = threadIdx.x;
    int p2 = 1;
    while (p2 < blockDim.x) p2 <<= 1;
    for (int c = 0; c < 9; ++c) {
        s_red[tid] = v[c];
        __syncthreads();
        for (int s = p2 >> 1; s > 0; s >>= 1) {
            if (tid < s && tid + s < blockDim.x) {
                s_red[tid] += s_red[tid + s];
            }
            __syncthreads();
        }
        if (tid == 0) {
            block_virials[(long long)blockIdx.x * 9LL + c] = s_red[0];
        }
        __syncthreads();
    }
}

extern "C" __global__ void pme_bspline_gather_add(
    const double* __restrict__ charges,
    const double* __restrict__ cell_inv_t,
    const double* __restrict__ potential_grid,
    const int* __restrict__ spline_base,
    const double* __restrict__ spline_w,
    const double* __restrict__ spline_d,
    double* __restrict__ forces,
    int n_atoms,
    int k0,
    int k1,
    int k2,
    int order
) {
    int atom = blockIdx.x * blockDim.x + threadIdx.x;
    if (atom >= n_atoms) return;

    double q = charges[atom];
    if (q == 0.0) return;

    int b0 = spline_base[3 * atom];
    int b1 = spline_base[3 * atom + 1];
    int b2 = spline_base[3 * atom + 2];

    int stride = 3 * order;
    const double* w_in = &spline_w[atom * stride];
    const double* d_in = &spline_d[atom * stride];

    double w0[MAX_PME_ORDER], w1[MAX_PME_ORDER], w2[MAX_PME_ORDER];
    double d0[MAX_PME_ORDER], d1[MAX_PME_ORDER], d2[MAX_PME_ORDER];
    for (int t = 0; t < order; ++t) {
        w0[t] = w_in[t];
        w1[t] = w_in[order + t];
        w2[t] = w_in[2 * order + t];
        d0[t] = d_in[t];
        d1[t] = d_in[order + t];
        d2[t] = d_in[2 * order + t];
    }

    double deriv0 = 0.0, deriv1 = 0.0, deriv2 = 0.0;
    int k1_k2 = k1 * k2;
    for (int t0 = 0; t0 < order; ++t0) {
        int i0_off = wrap_grid(b0 - t0, k0) * k1_k2;
        double w0t = w0[t0];
        double d0t = d0[t0];
        for (int t1 = 0; t1 < order; ++t1) {
            int row_off = i0_off + wrap_grid(b1 - t1, k1) * k2;
            double w1t = w1[t1];
            double d1t = d1[t1];
            double d0w1 = d0t * w1t;
            double w0d1 = w0t * d1t;
            double w0w1 = w0t * w1t;
            for (int t2 = 0; t2 < order; ++t2) {
                double phi = potential_grid[row_off + wrap_grid(b2 - t2, k2)];
                deriv0 += d0w1 * w2[t2] * phi;
                deriv1 += w0d1 * w2[t2] * phi;
                deriv2 += w0w1 * d2[t2] * phi;
            }
        }
    }

    deriv0 *= (double)k0;
    deriv1 *= (double)k1;
    deriv2 *= (double)k2;

    double factor = -2.0 * q;
    forces[3 * atom]     += factor * (cell_inv_t[0] * deriv0 + cell_inv_t[1] * deriv1 + cell_inv_t[2] * deriv2);
    forces[3 * atom + 1] += factor * (cell_inv_t[3] * deriv0 + cell_inv_t[4] * deriv1 + cell_inv_t[5] * deriv2);
    forces[3 * atom + 2] += factor * (cell_inv_t[6] * deriv0 + cell_inv_t[7] * deriv1 + cell_inv_t[8] * deriv2);
}
"#;

fn load_pme_kernels(device: &Arc<CudaDevice>, profile: &GpuProfile) -> Result<(), GpuError> {
    if device.has_func("gumol_pme_fp64", "pme_bspline_spread")
        && device.has_func("gumol_pme_fp64", "pme_bspline_spread_fixed")
        && device.has_func("gumol_pme_fp64", "pme_fixed_to_double")
        && device.has_func("gumol_pme_fp64", "pme_influence_convolve_virial")
    {
        return Ok(());
    }
    let ptx = kernels::compile_kernel_for_profile(PME_KERNEL_SRC, profile)?;
    device
        .load_ptx(
            ptx,
            "gumol_pme_fp64",
            &[
                "pme_bspline_spread",
                "pme_bspline_spread_fixed",
                "pme_fixed_to_double",
                "pme_influence_convolve",
                "pme_influence_convolve_virial",
                "pme_bspline_gather_add",
            ],
        )
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    Ok(())
}

/// Minimum fixed-point fractional shift accepted for deterministic GPU SPME.
/// At `shift >= 30`, `1 LSB <= 2^-30 ≈ 9.31e-10 e`; systems with astronomical
/// total charge that cannot fit within signed 64-bit headroom at `shift >= 30`
/// return `Ok(None)` so deterministic mode falls back cleanly to validated
/// deterministic CPU SPME rather than silently using FP64 `atomicAdd`.
const MIN_FIXED_POINT_SHIFT: u32 = 30;
const MAX_FIXED_POINT_SHIFT: u32 = 46;

/// Choose the largest exact power-of-two fixed-point scale `2^shift` (and exact
/// inverse `2^-shift`) in `[MIN_FIXED_POINT_SHIFT, MAX_FIXED_POINT_SHIFT]` that
/// unconditionally guarantees ZERO signed 64-bit wraparound for ANY particle
/// positions, grid dimensions, or thread interleaving:
///
/// ```text
/// max |fixed_grid[idx]| <= (sum_i |q_i|) * 2^shift + 0.5 * N * order^3 < 2^62
/// ```
///
/// Because every atom's B-spline weights are non-negative and sum to 1, the sum
/// of `|q_i * w|` across the entire mesh is unconditionally bounded by
/// `sum_i |q_i|`, and `llrint` adds at most `0.5` LSB per stencil write.
/// Leaving a full factor-of-2 margin below `i64::MAX = 2^63 - 1` proves signed
/// two's-complement decoding can never wrap.
fn compute_fixed_point_scale(
    charges: &[f64],
    order: usize,
) -> Result<Option<(f64, f64)>, GpuError> {
    let mut sum_abs = 0.0_f64;
    for &q in charges {
        if !q.is_finite() {
            return Err(GpuError::Driver("non-finite charge encountered in GPU PME".into()));
        }
        sum_abs += q.abs();
    }
    if !sum_abs.is_finite() {
        return Ok(None);
    }
    let stencil_writes = (charges.len() as f64) * (order as f64).powi(3);
    let rounding_bound = 0.5 * stencil_writes;
    let limit = (1_u64 << 62) as f64;
    if !rounding_bound.is_finite() || rounding_bound >= limit {
        return Ok(None);
    }

    for shift in (MIN_FIXED_POINT_SHIFT..=MAX_FIXED_POINT_SHIFT).rev() {
        let scale = (1_u64 << shift) as f64;
        let worst_case = sum_abs * scale + rounding_bound;
        if worst_case.is_finite() && worst_case < limit {
            let inv_scale = (-(shift as f64)).exp2();
            return Ok(Some((scale, inv_scale)));
        }
    }
    Ok(None)
}

pub(crate) struct GpuPmeState {
    plans: CufftPlanPair,
    n_atoms: usize,
    order: usize,
    alpha_bits: u64,
    cached_cell: Option<UnitCell>,
    virial_alpha_bits: u64,
    virial_cached_cell: Option<UnitCell>,
    fixed_scale_topology_rev: Option<u64>,
    cached_fixed_scale: Option<(f64, f64)>,
    real_grid: CudaSlice<f64>,
    /// Lazily allocated 64-bit two's-complement integer mesh for deterministic charge spreading.
    fixed_grid: Option<CudaSlice<u64>>,
    /// Complex half-spectrum stored as `2 * k0 * k1 * (k2 / 2 + 1)` interleaved FP64 values.
    spec_complex: CudaSlice<f64>,
    influences: CudaSlice<f64>,
    /// Lazily allocated 6-double-per-k-point virial influence table (only used when virial is requested).
    influences_virial: Option<CudaSlice<f64>>,
    virial_scratch: BlockVirialScratch,
    spline_base: CudaSlice<i32>,
    spline_w: CudaSlice<f64>,
    spline_d: CudaSlice<f64>,
    cell_inv: CudaSlice<f64>,
    cell_inv_t: CudaSlice<f64>,
    grid_info: CudaSlice<i32>,
}

/// Add FP64 reciprocal PME forces directly into device `forces_dev` using already-uploaded
/// `positions_dev` and `charges_dev`.
///
/// When `deterministic` is true (default), B-spline charge spreading accumulates
/// via exact two's-complement 64-bit integer `atomicAdd` before converting to FP64,
/// guaranteeing bit-for-bit identical forces and fresh-process restarts at full GPU speed.
#[allow(clippy::too_many_arguments)]
pub(crate) fn add_reciprocal_forces_on_device(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    slot: &mut Option<GpuPmeState>,
    positions_dev: &CudaSlice<f64>,
    charges_dev: &CudaSlice<f64>,
    forces_dev: &mut CudaSlice<f64>,
    system: &System,
    deterministic: bool,
) -> Result<bool, GpuError> {
    Ok(run_reciprocal_on_device(
        device,
        profile,
        slot,
        positions_dev,
        charges_dev,
        forces_dev,
        system,
        false,
        deterministic,
    )?
    .is_some())
}

/// Add FP64 reciprocal PME forces directly into `forces_dev` and return the exact
/// reciprocal atomic virial tensor computed in the same half-spectrum convolution pass.
/// Returns `Ok(None)` when the system should fall back to the CPU reciprocal solver.
#[allow(clippy::too_many_arguments)]
pub(crate) fn add_reciprocal_forces_and_virial_on_device(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    slot: &mut Option<GpuPmeState>,
    positions_dev: &CudaSlice<f64>,
    charges_dev: &CudaSlice<f64>,
    forces_dev: &mut CudaSlice<f64>,
    system: &System,
    deterministic: bool,
) -> Result<Option<Matrix3>, GpuError> {
    run_reciprocal_on_device(
        device,
        profile,
        slot,
        positions_dev,
        charges_dev,
        forces_dev,
        system,
        true,
        deterministic,
    )
}

#[allow(clippy::too_many_arguments)]
fn run_reciprocal_on_device(
    device: &Arc<CudaDevice>,
    profile: &GpuProfile,
    slot: &mut Option<GpuPmeState>,
    positions_dev: &CudaSlice<f64>,
    charges_dev: &CudaSlice<f64>,
    forces_dev: &mut CudaSlice<f64>,
    system: &System,
    want_virial: bool,
    deterministic: bool,
) -> Result<Option<Matrix3>, GpuError> {
    let Some(coulomb) = system.coulomb_potential() else {
        return Ok(None);
    };
    let Some((grid, order, alpha)) = coulomb.pme_reciprocal_header(system) else {
        return Ok(None);
    };
    let [k0, k1, k2] = grid;
    let Some(n_real) = k0.checked_mul(k1).and_then(|v| v.checked_mul(k2)) else {
        return Ok(None);
    };
    if !(2..=MAX_GPU_PME_ORDER).contains(&order)
        || !k2.is_multiple_of(2)
        || k2 < 4
        || n_real > i32::MAX as usize
    {
        return Ok(None);
    }
    let n_atoms = system.size();
    if n_atoms > (i32::MAX / 3) as usize {
        return Ok(None);
    }
    let api = match load_cufft_api() {
        Ok(api) => api,
        Err(reason) => {
            log::warn!("GPU FP64 PME unavailable ({reason}); using CPU R2C PME");
            return Ok(None);
        }
    };

    let _timer = gumol_core::profiling::span("gpu_pme_fp64");
    device.bind_to_thread().map_err(|e| GpuError::Driver(e.to_string()))?;
    load_pme_kernels(device, profile)?;

    let k2_c = k2 / 2 + 1;
    let n_complex = k0 * k1 * k2_c;
    let alpha_bits = alpha.to_bits();

    let needs_reinit = !matches!(
        slot,
        Some(s) if s.plans.dims == grid && s.n_atoms == n_atoms && s.order == order
    );
    if needs_reinit {
        let plans = CufftPlanPair::new(device, api, grid)?;
        let state = GpuPmeState {
            plans,
            n_atoms,
            order,
            alpha_bits: u64::MAX,
            cached_cell: None,
            virial_alpha_bits: u64::MAX,
            virial_cached_cell: None,
            fixed_scale_topology_rev: None,
            cached_fixed_scale: None,
            real_grid: device
                .alloc_zeros::<f64>(n_real)
                .map_err(|e| GpuError::Driver(e.to_string()))?,
            fixed_grid: None,
            spec_complex: device
                .alloc_zeros::<f64>(2 * n_complex)
                .map_err(|e| GpuError::Driver(e.to_string()))?,
            influences: device
                .alloc_zeros::<f64>(n_complex)
                .map_err(|e| GpuError::Driver(e.to_string()))?,
            influences_virial: None,
            virial_scratch: BlockVirialScratch::default(),
            spline_base: device
                .alloc_zeros::<i32>(3 * n_atoms)
                .map_err(|e| GpuError::Driver(e.to_string()))?,
            spline_w: device
                .alloc_zeros::<f64>(3 * order * n_atoms)
                .map_err(|e| GpuError::Driver(e.to_string()))?,
            spline_d: device
                .alloc_zeros::<f64>(3 * order * n_atoms)
                .map_err(|e| GpuError::Driver(e.to_string()))?,
            cell_inv: device.alloc_zeros::<f64>(9).map_err(|e| GpuError::Driver(e.to_string()))?,
            cell_inv_t: device
                .alloc_zeros::<f64>(9)
                .map_err(|e| GpuError::Driver(e.to_string()))?,
            grid_info: device
                .htod_sync_copy(&[
                    n_atoms as i32,
                    k0 as i32,
                    k1 as i32,
                    k2 as i32,
                    order as i32,
                ])
                .map_err(|e| GpuError::Driver(e.to_string()))?,
        };
        *slot = Some(state);
    }

    let state = slot.as_mut().expect("GPU PME state initialized");
    if state.cached_cell.as_ref() != Some(&system.cell) || state.alpha_bits != alpha_bits {
        let Some(params) = coulomb.pme_reciprocal_params(system) else {
            return Ok(None);
        };
        if params.influences_prefactor.len() != n_complex {
            return Err(GpuError::Driver("PME influence table length mismatch".into()));
        }
        device
            .htod_sync_copy_into(&params.influences_prefactor, &mut state.influences)
            .map_err(|e| GpuError::Driver(e.to_string()))?;

        let inv = system.cell.matrix().inverse();
        let inv_t = inv.transposed();
        let mut h_inv = [0.0; 9];
        let mut h_inv_t = [0.0; 9];
        for r in 0..3 {
            for c in 0..3 {
                h_inv[3 * r + c] = inv[r][c];
                h_inv_t[3 * r + c] = inv_t[r][c];
            }
        }
        device
            .htod_sync_copy_into(&h_inv, &mut state.cell_inv)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        device
            .htod_sync_copy_into(&h_inv_t, &mut state.cell_inv_t)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        state.cached_cell = Some(system.cell);
        state.alpha_bits = alpha_bits;
    }

    if want_virial
        && (state.virial_cached_cell.as_ref() != Some(&system.cell)
            || state.virial_alpha_bits != alpha_bits
            || state.influences_virial.is_none())
    {
        let Some(packed) = coulomb.pme_reciprocal_virial_influences(system) else {
            return Ok(None);
        };
        if packed.len() != 6 * n_complex {
            return Err(GpuError::Driver("PME virial influence table length mismatch".into()));
        }
        match state.influences_virial.as_mut() {
            Some(buf) if buf.len() == packed.len() => device
                .htod_sync_copy_into(&packed, buf)
                .map_err(|e| GpuError::Driver(e.to_string()))?,
            _ => {
                state.influences_virial = Some(
                    device.htod_sync_copy(&packed).map_err(|e| GpuError::Driver(e.to_string()))?,
                );
            }
        }
        state.virial_cached_cell = Some(system.cell);
        state.virial_alpha_bits = alpha_bits;
    }

    // 1. Zero charge grid on device and spread B-spline charges.
    let block = profile.block_size.clamp(64, 512);
    let atom_cfg = LaunchConfig {
        grid_dim: ((n_atoms as u32).div_ceil(block).max(1), 1, 1),
        block_dim: (block, 1, 1),
        shared_mem_bytes: 0,
    };

    let fixed_scale_pair = if deterministic {
        let topo_rev = system.topology_revision();
        if state.fixed_scale_topology_rev != Some(topo_rev) {
            state.cached_fixed_scale = compute_fixed_point_scale(system.particles().charge, order)?;
            state.fixed_scale_topology_rev = Some(topo_rev);
        }
        match state.cached_fixed_scale {
            Some(pair) => Some(pair),
            None => {
                // Never silently downgrade deterministic mode into non-deterministic
                // FP64 atomicAdd: route extreme total-charge inputs to deterministic CPU PME.
                log::warn!(
                    "Deterministic GPU PME fixed-point bound exceeded for total |q|; \
                     falling back to deterministic CPU PME"
                );
                return Ok(None);
            }
        }
    } else {
        None
    };

    if let Some((fixed_scale, inv_fixed_scale)) = fixed_scale_pair {
        if state.fixed_grid.as_ref().is_none_or(|b| b.len() != n_real) {
            state.fixed_grid = Some(
                device.alloc_zeros::<u64>(n_real).map_err(|e| GpuError::Driver(e.to_string()))?,
            );
        }
        let fixed_grid = state.fixed_grid.as_mut().unwrap();
        device.memset_zeros(fixed_grid).map_err(|e| GpuError::Driver(e.to_string()))?;
        let spread = device
            .get_func("gumol_pme_fp64", "pme_bspline_spread_fixed")
            .ok_or(GpuError::KernelLaunchFailed)?;
        unsafe {
            spread.launch(
                atom_cfg,
                (
                    positions_dev,
                    charges_dev,
                    &state.cell_inv,
                    &mut *fixed_grid,
                    &mut state.spline_base,
                    &mut state.spline_w,
                    &mut state.spline_d,
                    fixed_scale,
                    &state.grid_info,
                ),
            )
        }
        .map_err(|e| GpuError::Driver(e.to_string()))?;

        let convert_cfg = LaunchConfig {
            grid_dim: ((n_real as u32).div_ceil(block).max(1), 1, 1),
            block_dim: (block, 1, 1),
            shared_mem_bytes: 0,
        };
        let convert = device
            .get_func("gumol_pme_fp64", "pme_fixed_to_double")
            .ok_or(GpuError::KernelLaunchFailed)?;
        unsafe {
            convert.launch(
                convert_cfg,
                (&*fixed_grid, &mut state.real_grid, inv_fixed_scale, n_real as i32),
            )
        }
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    } else {
        device
            .memset_zeros(&mut state.real_grid)
            .map_err(|e| GpuError::Driver(e.to_string()))?;
        let spread = device
            .get_func("gumol_pme_fp64", "pme_bspline_spread")
            .ok_or(GpuError::KernelLaunchFailed)?;
        unsafe {
            spread.launch(
                atom_cfg,
                (
                    positions_dev,
                    charges_dev,
                    &state.cell_inv,
                    &mut state.real_grid,
                    &mut state.spline_base,
                    &mut state.spline_w,
                    &mut state.spline_d,
                    n_atoms as i32,
                    k0 as i32,
                    k1 as i32,
                    k2 as i32,
                    order as i32,
                ),
            )
        }
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    }

    // 2. Forward 3D FP64 R2C cuFFT (`real_grid` -> `spec_complex`).
    device.bind_to_thread().map_err(|e| GpuError::Driver(e.to_string()))?;
    let rc_fwd = unsafe {
        (state.plans.api.exec_d2z)(
            state.plans.plan_d2z,
            *state.real_grid.device_ptr() as *mut f64,
            *state.spec_complex.device_ptr_mut() as *mut f64,
        )
    };
    if rc_fwd != CUFFT_SUCCESS {
        return Err(GpuError::Driver(format!("cufftExecD2Z failed with code {rc_fwd}")));
    }

    // 3. Half-spectrum reciprocal influence convolution in FP64 (+ optional virial).
    let conv_blocks = (n_complex as u32).div_ceil(block).max(1);
    let conv_cfg = LaunchConfig {
        grid_dim: (conv_blocks, 1, 1),
        block_dim: (block, 1, 1),
        shared_mem_bytes: 0,
    };
    if want_virial {
        let block_virials = state.virial_scratch.ensure_device(device, conv_blocks)?;
        let convolve = device
            .get_func("gumol_pme_fp64", "pme_influence_convolve_virial")
            .ok_or(GpuError::KernelLaunchFailed)?;
        unsafe {
            convolve.launch(
                conv_cfg,
                (
                    &mut state.spec_complex,
                    state.influences_virial.as_ref().unwrap(),
                    n_complex as i32,
                    block_virials,
                ),
            )
        }
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    } else {
        let convolve = device
            .get_func("gumol_pme_fp64", "pme_influence_convolve")
            .ok_or(GpuError::KernelLaunchFailed)?;
        unsafe {
            convolve
                .launch(conv_cfg, (&mut state.spec_complex, &state.influences, n_complex as i32))
        }
        .map_err(|e| GpuError::Driver(e.to_string()))?;
    }

    // 4. Inverse 3D FP64 C2R cuFFT (`spec_complex` -> `real_grid` potential).
    let rc_inv = unsafe {
        (state.plans.api.exec_z2d)(
            state.plans.plan_z2d,
            *state.spec_complex.device_ptr() as *mut f64,
            *state.real_grid.device_ptr_mut() as *mut f64,
        )
    };
    if rc_inv != CUFFT_SUCCESS {
        return Err(GpuError::Driver(format!("cufftExecZ2D failed with code {rc_inv}")));
    }

    // 5. Gather B-spline force derivatives and add directly into `forces_dev`.
    let gather = device
        .get_func("gumol_pme_fp64", "pme_bspline_gather_add")
        .ok_or(GpuError::KernelLaunchFailed)?;
    unsafe {
        gather.launch(
            atom_cfg,
            (
                charges_dev,
                &state.cell_inv_t,
                &state.real_grid,
                &state.spline_base,
                &state.spline_w,
                &state.spline_d,
                forces_dev,
                n_atoms as i32,
                k0 as i32,
                k1 as i32,
                k2 as i32,
                order as i32,
            ),
        )
    }
    .map_err(|e| GpuError::Driver(e.to_string()))?;

    let virial = if want_virial {
        state.virial_scratch.download_sum(device, conv_blocks)?
    } else {
        Matrix3::zero()
    };
    Ok(Some(virial))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_point_scale_prevents_signed_64_wrap_on_vers_counterexample() {
        // Exact O7-VERS-01 counterexample: 131,072 unit charges all landing on one voxel at order 2.
        let charges = vec![1.0_f64; 131_072];
        let (scale, inv_scale) = compute_fixed_point_scale(&charges, 2)
            .expect("valid charges")
            .expect("131,072 unit charges must qualify for fixed-point GPU PME");
        assert!(scale < (1_u64 << 46) as f64, "shift 46 would wrap at 2^63; got scale={scale}");

        // Simulate two's-complement u64 accumulation + signed i64 decode.
        let mut acc: u64 = 0;
        for &q in &charges {
            let fixed = (q * scale).round_ties_even() as i64;
            acc = acc.wrapping_add(fixed as u64);
        }
        let decoded = (acc as i64) as f64 * inv_scale;
        assert_eq!(decoded, 131_072.0, "signed decode must match exact +131,072 without wrap");
    }

    #[test]
    fn fixed_point_scale_covers_cxcr4_scale_and_rejects_extreme_or_nan() {
        // CXCR4-scale worst case: 266,968 atoms with |q| = 1.0, order 6.
        let cxcr4_like = vec![-1.0_f64; 266_968];
        let (scale, inv_scale) = compute_fixed_point_scale(&cxcr4_like, 6)
            .expect("valid charges")
            .expect("CXCR4-scale total charge must qualify");
        assert!(inv_scale <= 1e-12, "LSB must stay <= 1e-12 e (got {inv_scale:.3e})");
        let worst = 266_968.0 * scale + 0.5 * 266_968.0 * 216.0;
        assert!(worst < (1_u64 << 62) as f64, "worst-case accumulator must stay < 2^62");

        // Astronomical charge sum that cannot fit in signed 64-bit at shift >= 30 -> None (CPU deterministic fallback).
        let huge = vec![1e10_f64; 10];
        assert!(
            compute_fixed_point_scale(&huge, 6).expect("finite huge").is_none(),
            "extreme total charge must return None to route to deterministic CPU PME"
        );

        // Non-finite charge -> Err.
        assert!(compute_fixed_point_scale(&[1.0, f64::NAN], 6).is_err());
        assert!(compute_fixed_point_scale(&[f64::INFINITY], 6).is_err());
    }
}
