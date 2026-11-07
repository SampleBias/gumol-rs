/* Test-only: pause one real CLI at a chosen file-operation boundary. */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <fcntl.h>
#include <limits.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/syscall.h>
#include <sys/types.h>
#include <unistd.h>

static int fired;
static int selected(const char *name) {
    const char *value = getenv("GUMOL_MUTATION_STAGE");
    return !fired && value && strcmp(value, name) == 0;
}
static int target(const char *path, const char *suffix) {
    const char *dir = getenv("GUMOL_MUTATION_DIRECTORY");
    char expected[PATH_MAX];
    if (!dir || !path) return 0;
    int n = snprintf(expected, sizeof(expected), "%s/%s", dir, suffix);
    return n >= 0 && n < (int)sizeof(expected) && strcmp(expected, path) == 0;
}
static int target_fd(int fd, const char *suffix) {
    char descriptor[64], path[PATH_MAX];
    int n = snprintf(descriptor, sizeof(descriptor), "/proc/self/fd/%d", fd);
    if (n <= 0 || n >= (int)sizeof(descriptor)) return 0;
    ssize_t size = readlink(descriptor, path, sizeof(path) - 1);
    if (size < 0) return 0;
    path[size] = '\0';
    return target(path, suffix);
}
static int fd_env(const char *name) {
    const char *value = getenv(name);
    if (!value) _exit(126);
    char *end = NULL;
    long fd = strtol(value, &end, 10);
    if (!end || *end || fd < 0 || fd > INT_MAX) _exit(126);
    return (int)fd;
}
static void pause_once(char marker) {
    char command;
    fired = 1;
    if (syscall(SYS_write, fd_env("GUMOL_MUTATION_NOTIFY_FD"), &marker, 1) != 1) _exit(126);
    if (syscall(SYS_read, fd_env("GUMOL_MUTATION_RESUME_FD"), &command, 1) != 1 || command != 'R') _exit(126);
}
ssize_t write(int fd, const void *buffer, size_t count) {
    typedef ssize_t (*fn)(int, const void *, size_t);
    static fn original;
    if (!original) original = (fn)dlsym(RTLD_NEXT, "write");
    if (!original) _exit(126);
    if (selected("verify-before-stdout") && fd == STDOUT_FILENO) pause_once('S');
    if (selected("analysis-report-write") && target_fd(fd, "analysis.txt.tmp")) pause_once('W');
    return original(fd, buffer, count);
}
int rename(const char *old_path, const char *new_path) {
    typedef int (*fn)(const char *, const char *);
    static fn original;
    static int prepared;
    if (!original) original = (fn)dlsym(RTLD_NEXT, "rename");
    if (!original) _exit(126);
    int record = target(old_path, "record.json.tmp") && target(new_path, "record.json");
    if (record && prepared && selected("analysis-before-completed-rename")) pause_once('C');
    int result = original(old_path, new_path);
    if (result == 0 && record && !prepared) prepared = 1;
    return result;
}
int linkat(int old_dir, const char *old_path, int new_dir, const char *new_path, int flags) {
    typedef int (*fn)(int, const char *, int, const char *, int);
    static fn original;
    if (!original) original = (fn)dlsym(RTLD_NEXT, "linkat");
    if (!original) _exit(126);
    if (selected("analysis-before-link") && target(old_path, "analysis.txt.tmp") && target(new_path, "analysis.txt")) pause_once('L');
    return original(old_dir, old_path, new_dir, new_path, flags);
}
static int need_mode(int flags) { return (flags & O_CREAT) || (flags & O_TMPFILE) == O_TMPFILE; }
int open(const char *path, int flags, ...) {
    typedef int (*fn)(const char *, int, ...);
    static fn original;
    if (!original) original = (fn)dlsym(RTLD_NEXT, "open");
    if (!original) _exit(126);
    mode_t mode = 0;
    if (need_mode(flags)) { va_list args; va_start(args, flags); mode = va_arg(args, mode_t); va_end(args); }
    if (selected("verify-before-report-open") && target(path, "analysis.txt")) pause_once('V');
    return need_mode(flags) ? original(path, flags, mode) : original(path, flags);
}
int open64(const char *path, int flags, ...) {
    typedef int (*fn)(const char *, int, ...);
    static fn original;
    if (!original) original = (fn)dlsym(RTLD_NEXT, "open64");
    if (!original) _exit(126);
    mode_t mode = 0;
    if (need_mode(flags)) { va_list args; va_start(args, flags); mode = va_arg(args, mode_t); va_end(args); }
    if (selected("verify-before-report-open") && target(path, "analysis.txt")) pause_once('V');
    return need_mode(flags) ? original(path, flags, mode) : original(path, flags);
}
