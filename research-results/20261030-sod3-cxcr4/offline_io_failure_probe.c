/* Test-only interposer: inject one named filesystem error and notify parent. */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <errno.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/syscall.h>
#include <unistd.h>

static int fired;
static int prepared_renamed;
static int report_published;
static int completed_renamed;

static int selected(const char *name) {
    const char *stage = getenv("GUMOL_IO_FAILURE_STAGE");
    return !fired && stage && strcmp(stage, name) == 0;
}

static int target_path(const char *path, const char *suffix) {
    const char *directory = getenv("GUMOL_IO_FAILURE_DIRECTORY");
    char expected[PATH_MAX];
    if (!directory || !path) return 0;
    int length = suffix[0] ? snprintf(expected, sizeof(expected), "%s/%s", directory, suffix)
                           : snprintf(expected, sizeof(expected), "%s", directory);
    return length >= 0 && length < (int)sizeof(expected) && strcmp(path, expected) == 0;
}

static int target_fd(int fd, const char *suffix) {
    char descriptor[64], path[PATH_MAX];
    int length = snprintf(descriptor, sizeof(descriptor), "/proc/self/fd/%d", fd);
    if (length <= 0 || length >= (int)sizeof(descriptor)) return 0;
    ssize_t size = readlink(descriptor, path, sizeof(path) - 1);
    if (size < 0) return 0;
    path[size] = '\0';
    return target_path(path, suffix);
}

static int inject(char marker, int error_number) {
    const char *value = getenv("GUMOL_IO_FAILURE_NOTIFY_FD");
    if (!value) _exit(126);
    char *end = NULL;
    long fd = strtol(value, &end, 10);
    if (!end || *end || fd < 0 || fd > INT_MAX) _exit(126);
    fired = 1;
    if (syscall(SYS_write, (int)fd, &marker, 1) != 1) _exit(126);
    errno = error_number;
    return -1;
}

ssize_t write(int fd, const void *buffer, size_t count) {
    typedef ssize_t (*write_fn)(int, const void *, size_t);
    static write_fn original;
    if (!original) original = (write_fn)dlsym(RTLD_NEXT, "write");
    if (!original) _exit(126);
    if (target_fd(fd, "record.json.tmp")) {
        if (!prepared_renamed && selected("prepared-write")) return inject('A', ENOSPC);
        if (report_published && selected("completed-write")) return inject('K', ENOSPC);
    }
    if (target_fd(fd, "selections.toml") && selected("selection-write")) return inject('E', ENOSPC);
    if (target_fd(fd, "analysis.txt.tmp") && selected("report-write")) return inject('G', ENOSPC);
    return original(fd, buffer, count);
}

int fsync(int fd) {
    typedef int (*fsync_fn)(int);
    static fsync_fn original;
    if (!original) original = (fsync_fn)dlsym(RTLD_NEXT, "fsync");
    if (!original) _exit(126);
    if (target_fd(fd, "record.json.tmp")) {
        if (!prepared_renamed && selected("prepared-sync")) return inject('B', EIO);
        if (report_published && selected("completed-sync")) return inject('L', EIO);
    }
    if (target_fd(fd, "trajectory.trr") && selected("trajectory-sync")) return inject('F', EIO);
    if (target_fd(fd, "analysis.txt.tmp") && selected("report-sync")) return inject('H', EIO);
    if (target_fd(fd, "")) {
        if (prepared_renamed && !report_published && selected("prepared-dir-sync")) return inject('D', EIO);
        if (report_published && !completed_renamed && selected("report-dir-sync")) return inject('J', EIO);
        if (completed_renamed && selected("completed-dir-sync")) return inject('N', EIO);
    }
    return original(fd);
}

int rename(const char *old_path, const char *new_path) {
    typedef int (*rename_fn)(const char *, const char *);
    static rename_fn original;
    if (!original) original = (rename_fn)dlsym(RTLD_NEXT, "rename");
    if (!original) _exit(126);
    int record = target_path(old_path, "record.json.tmp") && target_path(new_path, "record.json");
    if (record && !prepared_renamed && selected("prepared-rename")) return inject('C', EIO);
    if (record && report_published && selected("completed-rename")) return inject('M', EIO);
    int result = original(old_path, new_path);
    if (result == 0 && record) {
        if (prepared_renamed) completed_renamed = 1;
        else prepared_renamed = 1;
    }
    return result;
}

int linkat(int old_dir, const char *old_path, int new_dir, const char *new_path, int flags) {
    typedef int (*linkat_fn)(int, const char *, int, const char *, int);
    static linkat_fn original;
    if (!original) original = (linkat_fn)dlsym(RTLD_NEXT, "linkat");
    if (!original) _exit(126);
    int report = target_path(old_path, "analysis.txt.tmp") && target_path(new_path, "analysis.txt");
    if (report && selected("report-link")) return inject('I', EACCES);
    int result = original(old_dir, old_path, new_dir, new_path, flags);
    if (result == 0 && report) report_published = 1;
    return result;
}
