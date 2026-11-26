// Standalone Linux launcher for the full-size OpenMM Reference mesh checks.
// Only the tail of the complex grid uses disk-backed storage.
#include <Python.h>
#include <atomic>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <new>
#include <stdexcept>
#include <sys/mman.h>
#include <sys/vfs.h>
#include <unistd.h>

namespace {
std::size_t grid_bytes = 0;
int directory_fd = -1;
std::atomic<void*> mapped_grid{nullptr};
std::atomic<unsigned> mappings{0};
}

void* operator new(std::size_t size) {
    if (grid_bytes != 0 && size == grid_bytes) {
        int fd = openat(directory_fd, ".", O_TMPFILE | O_RDWR | O_CLOEXEC, 0600);
        if (fd < 0) throw std::bad_alloc();
        void* ptr = MAP_FAILED;
        // Keep the first part in ordinary RAM, with only the excess on disk. Reserve
        // the complete address range before replacing the tail inside this mapping.
        std::size_t page = static_cast<std::size_t>(sysconf(_SC_PAGESIZE));
        std::size_t ram = (size < (8ULL<<30) ? size/2 : (8ULL<<30)) / page * page;
        if (posix_fallocate(fd, 0, size - ram) == 0) {
            ptr = mmap(nullptr, size, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
            if (ptr != MAP_FAILED && mmap(static_cast<char*>(ptr) + ram, size - ram,
                    PROT_READ | PROT_WRITE, MAP_FIXED | MAP_SHARED, fd, 0) == MAP_FAILED) {
                munmap(ptr, size);
                ptr = MAP_FAILED;
            }
        }
        close(fd);
        if (ptr == MAP_FAILED) throw std::bad_alloc();
        void* expected = nullptr;
        if (!mapped_grid.compare_exchange_strong(expected, ptr)) {
            munmap(ptr, size);
            throw std::bad_alloc();
        }
        ++mappings;
        return ptr;
    }
    if (void* ptr = std::malloc(size ? size : 1)) return ptr;
    throw std::bad_alloc();
}
void operator delete(void* ptr) noexcept {
    void* expected = ptr;
    if (ptr && mapped_grid.compare_exchange_strong(expected, nullptr)) munmap(ptr, grid_bytes);
    else std::free(ptr);
}
void operator delete(void* ptr, std::size_t) noexcept { ::operator delete(ptr); }

int main(int argc, char** argv) {
    if (argc < 5) {
        std::fprintf(stderr, "expected scratch-directory grid python-executable script [args]\n");
        return 2;
    }
    struct statfs fs{};
    directory_fd = open(argv[1], O_DIRECTORY | O_RDONLY | O_CLOEXEC);
    if (directory_fd < 0 || fstatfs(directory_fd, &fs) != 0 || fs.f_type == 0x01021994) {
        std::fprintf(stderr, "expected disk-backed scratch directory\n");
        return 2;
    }
    std::size_t cells;
    if (!std::strcmp(argv[2], "calibration")) cells = 64 * 70 * 80;
    else if (!std::strcmp(argv[2], "dense-check")) cells = 768UL * 810 * 1024;
    else if (!std::strcmp(argv[2], "extra")) cells = 864UL * 900 * 1152;
    else if (!std::strcmp(argv[2], "pressure-refined")) cells = 800UL * 840 * 1050;
    else return 2;
    grid_bytes = cells * sizeof(std::complex<double>);
    int status = Py_BytesMain(argc - 3, argv + 3);
    std::fprintf(stderr, "Reference grid bytes=%zu disk_allocations=%u\n", grid_bytes, mappings.load());
    return status != 0 ? status : (mappings.load() == 0 ? 3 : 0);
}
