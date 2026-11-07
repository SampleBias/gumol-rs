/* Test-only Linux syscall interposer for ordered compound I/O failures. */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <errno.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/syscall.h>
#include <unistd.h>

static int prepared, primary, secondary, failed_renamed;
static int mode(const char *name) {
    const char *value = getenv("GUMOL_COMPOUND_STAGE");
    return value && strcmp(value, name) == 0;
}
static int target(const char *path, const char *suffix) {
    const char *directory = getenv("GUMOL_COMPOUND_DIRECTORY");
    char expected[PATH_MAX];
    if (!directory || !path) return 0;
    int n = suffix[0] ? snprintf(expected, sizeof(expected), "%s/%s", directory, suffix)
                      : snprintf(expected, sizeof(expected), "%s", directory);
    return n >= 0 && n < (int)sizeof(expected) && strcmp(path, expected) == 0;
}
static int fd_target(int fd, const char *suffix) {
    char descriptor[64], path[PATH_MAX];
    int n = snprintf(descriptor, sizeof(descriptor), "/proc/self/fd/%d", fd);
    if (n <= 0 || n >= (int)sizeof(descriptor)) return 0;
    ssize_t size = readlink(descriptor, path, sizeof(path) - 1);
    if (size < 0) return 0;
    path[size] = '\0';
    return target(path, suffix);
}
static int fail(char marker, int code) {
    const char *value = getenv("GUMOL_COMPOUND_NOTIFY_FD");
    if (!value) _exit(126);
    char *end = NULL;
    long fd = strtol(value, &end, 10);
    if (!end || *end || fd < 0 || fd > INT_MAX) _exit(126);
    if (syscall(SYS_write, (int)fd, &marker, 1) != 1) _exit(126);
    errno = code;
    return -1;
}
static int persistent(void) {
    return mode("persistent-report-failed-write") || mode("persistent-report-failed-sync");
}
ssize_t write(int fd, const void *buffer, size_t count) {
    typedef ssize_t (*fn)(int, const void *, size_t);
    static fn original;
    if (!original) original = (fn)dlsym(RTLD_NEXT, "write");
    if (!original) _exit(126);
    if (prepared && persistent() && fd_target(fd, "analysis.txt.tmp")) {
        primary = 1;
        return fail('P', ENOSPC);
    }
    if (primary && !secondary && fd_target(fd, "record.json.tmp") &&
        (mode("link-failed-write") || mode("persistent-report-failed-write"))) {
        secondary = 1;
        return fail('Q', persistent() ? EIO : ENOSPC);
    }
    return original(fd, buffer, count);
}
int fsync(int fd) {
    typedef int (*fn)(int);
    static fn original;
    if (!original) original = (fn)dlsym(RTLD_NEXT, "fsync");
    if (!original) _exit(126);
    if (primary && !secondary && fd_target(fd, "record.json.tmp") &&
        (mode("link-failed-sync") || mode("persistent-report-failed-sync"))) {
        secondary = 1;
        return fail('Q', EIO);
    }
    if (failed_renamed && !secondary && fd_target(fd, "") && mode("link-failed-dir-sync")) {
        secondary = 1;
        return fail('Q', EIO);
    }
    return original(fd);
}
int rename(const char *old_path, const char *new_path) {
    typedef int (*fn)(const char *, const char *);
    static fn original;
    if (!original) original = (fn)dlsym(RTLD_NEXT, "rename");
    if (!original) _exit(126);
    int record = target(old_path, "record.json.tmp") && target(new_path, "record.json");
    if (record && primary && !secondary && mode("link-failed-rename")) {
        secondary = 1;
        return fail('Q', EIO);
    }
    int result = original(old_path, new_path);
    if (result == 0 && record) {
        if (prepared && primary) failed_renamed = 1;
        else prepared = 1;
    }
    return result;
}
int linkat(int old_dir, const char *old_path, int new_dir, const char *new_path, int flags) {
    typedef int (*fn)(int, const char *, int, const char *, int);
    static fn original;
    if (!original) original = (fn)dlsym(RTLD_NEXT, "linkat");
    if (!original) _exit(126);
    int report = target(old_path, "analysis.txt.tmp") && target(new_path, "analysis.txt");
    if (report && !primary && !persistent()) {
        primary = 1;
        return fail('P', EACCES);
    }
    return original(old_dir, old_path, new_dir, new_path, flags);
}
