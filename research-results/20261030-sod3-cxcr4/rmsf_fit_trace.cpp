// Diagnostic interposer for the pinned double-precision GROMACS do_fit ABI.
// It records the coordinates after the real routine returns; it changes none.
#include <cstdio>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <dlfcn.h>

using Fit = void (*)(int, double*, const double (*)[3], double (*)[3]);

extern "C" void _Z6do_fitiPdPA3_KdPA3_d(int count, double* weights,
                                         const double (*reference)[3], double (*x)[3]) {
    static auto real_fit = reinterpret_cast<Fit>(dlsym(RTLD_NEXT, "_Z6do_fitiPdPA3_KdPA3_d"));
    if (!real_fit) std::abort();
    real_fit(count, weights, reference, x);
    const char* path = std::getenv("GUMOL_RMSF_FIT_TRACE");
    if (!path) std::abort();
    FILE* file = std::fopen(path, "a");
    if (!file) std::abort();
    std::fprintf(file, "frame %d\n", count);
    for (int i = 0; i < count; ++i)
        std::fprintf(file, "%d %.17g %.17g %.17g\n", i, x[i][0], x[i][1], x[i][2]);
    if (std::fclose(file)) std::abort();
}

// On this pinned binary negative RMSF variances take the external sqrt path.
// Record the argument and return-address offset to distinguish that call site.
extern "C" double sqrt(double value) {
    using Sqrt = double (*)(double);
    static auto real_sqrt = reinterpret_cast<Sqrt>(dlsym(RTLD_NEXT, "sqrt"));
    if (!real_sqrt) std::abort();
    if (value < 0.0) {
        const char* path = std::getenv("GUMOL_RMSF_SQRT_TRACE");
        auto rmsf = reinterpret_cast<std::uintptr_t>(dlsym(RTLD_DEFAULT, "_Z8gmx_rmsfiPPc"));
        auto caller = reinterpret_cast<std::uintptr_t>(__builtin_return_address(0));
        if (!path || !rmsf) std::abort();
        FILE* file = std::fopen(path, "a");
        if (!file) std::abort();
        std::fprintf(file, "%td %.17g\n", static_cast<std::ptrdiff_t>(caller - rmsf), value);
        if (std::fclose(file)) std::abort();
    }
    return real_sqrt(value);
}
