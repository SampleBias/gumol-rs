// Capture the unrounded values passed to the pinned GROMACS RMSF output call.
// The original fprintf is always invoked with the same arguments.
#include <cstdarg>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dlfcn.h>

extern "C" int fprintf(FILE* stream, const char* format, ...) {
    using Vfprintf = int (*)(FILE*, const char*, va_list);
    static auto real_vfprintf = reinterpret_cast<Vfprintf>(dlsym(RTLD_NEXT, "vfprintf"));
    if (!real_vfprintf) std::abort();
    va_list args;
    va_start(args, format);
    if (std::strcmp(format, "%5d %8.4f\n") == 0) {
        auto rmsf = reinterpret_cast<std::uintptr_t>(dlsym(RTLD_DEFAULT, "_Z8gmx_rmsfiPPc"));
        auto caller = reinterpret_cast<std::uintptr_t>(__builtin_return_address(0));
        if (rmsf && caller - rmsf == 0x3587) {
            va_list copy;
            va_copy(copy, args);
            int atom = va_arg(copy, int);
            double value = va_arg(copy, double);
            va_end(copy);
            const char* path = std::getenv("GUMOL_RMSF_OUTPUT_TRACE");
            if (!path) std::abort();
            FILE* trace = std::fopen(path, "a");
            if (!trace) std::abort();
            std::fprintf(trace, "%d %.17g\n", atom, value);
            if (std::fclose(trace)) std::abort();
        }
    }
    int result = real_vfprintf(stream, format, args);
    va_end(args);
    return result;
}
