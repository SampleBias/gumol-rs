/* Test-only interposer: pause at named offline-analysis file boundaries. */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/syscall.h>
#include <unistd.h>

static int selected(const char *name) {
    const char *stage = getenv("GUMOL_INTERRUPT_STAGE");
    return stage && strcmp(stage, name) == 0;
}

static int target_path(const char *path, const char *suffix) {
    const char *directory = getenv("GUMOL_INTERRUPT_DIRECTORY");
    char expected[PATH_MAX];
    if (!directory || !path || snprintf(expected, sizeof(expected), "%s/%s", directory, suffix) >= (int)sizeof(expected)) return 0;
    return strcmp(path, expected) == 0;
}

static void notify_and_wait(char marker) {
    const char *value = getenv("GUMOL_INTERRUPT_NOTIFY_FD");
    if (!value) _exit(126);
    char *end = NULL;
    long fd = strtol(value, &end, 10);
    if (!end || *end || fd < 0 || fd > INT_MAX) _exit(126);
    if (syscall(SYS_write, (int)fd, &marker, 1) != 1) _exit(126);
    for (;;) pause();
}

int rename(const char *old_path, const char *new_path) {
    typedef int (*rename_fn)(const char *, const char *);
    static rename_fn original;
    static unsigned record_renames;
    if (!original) original = (rename_fn)dlsym(RTLD_NEXT, "rename");
    if (!original) _exit(126);
    int record = target_path(old_path, "record.json.tmp") && target_path(new_path, "record.json");
    if (record) ++record_renames;
    if (record && record_renames == 2 && selected("before-completed-rename")) notify_and_wait('B');
    int result = original(old_path, new_path);
    if (result == 0 && record && record_renames == 1 && selected("after-prepared-rename")) notify_and_wait('P');
    if (result == 0 && record && record_renames == 2 && selected("after-completed-rename")) notify_and_wait('C');
    return result;
}

int linkat(int old_dir, const char *old_path, int new_dir, const char *new_path, int flags) {
    typedef int (*linkat_fn)(int, const char *, int, const char *, int);
    static linkat_fn original;
    if (!original) original = (linkat_fn)dlsym(RTLD_NEXT, "linkat");
    if (!original) _exit(126);
    int result = original(old_dir, old_path, new_dir, new_path, flags);
    if (result == 0 && target_path(old_path, "analysis.txt.tmp") && target_path(new_path, "analysis.txt") && selected("after-report-link")) notify_and_wait('L');
    return result;
}

ssize_t write(int fd, const void *buffer, size_t count) {
    typedef ssize_t (*write_fn)(int, const void *, size_t);
    static write_fn original;
    if (!original) original = (write_fn)dlsym(RTLD_NEXT, "write");
    if (!original) _exit(126);
    if (count > 1 && selected("during-report-write")) {
        char descriptor[64], path[PATH_MAX];
        int n = snprintf(descriptor, sizeof(descriptor), "/proc/self/fd/%d", fd);
        if (n > 0 && n < (int)sizeof(descriptor)) {
            ssize_t length = readlink(descriptor, path, sizeof(path) - 1);
            if (length >= 0) {
                path[length] = '\0';
                if (target_path(path, "analysis.txt.tmp")) {
                    size_t prefix = count > 128 ? 128 : count / 2;
                    ssize_t result = original(fd, buffer, prefix);
                    if (result > 0) notify_and_wait('W');
                    return result;
                }
            }
        }
    }
    return original(fd, buffer, count);
}
