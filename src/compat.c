/* Portability layer: see compat.h */
#include "compat.h"

#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>

void le_mutex_init(le_mutex *m) { InitializeSRWLock((PSRWLOCK)&m->srw); }
void le_mutex_lock(le_mutex *m) { AcquireSRWLockExclusive((PSRWLOCK)&m->srw); }
void le_mutex_unlock(le_mutex *m) { ReleaseSRWLockExclusive((PSRWLOCK)&m->srw); }
void le_mutex_destroy(le_mutex *m) { (void)m; }

typedef struct { void *(*fn)(void *); void *arg; } start;

static DWORD WINAPI trampoline(LPVOID p)
{
    start s = *(start *)p;
    free(p);
    s.fn(s.arg);
    return 0;
}

int le_thread_create(le_thread *t, void *(*fn)(void *), void *arg)
{
    start *s = malloc(sizeof *s);
    if (!s) return -1;
    s->fn = fn;
    s->arg = arg;
    HANDLE h = CreateThread(NULL, 0, trampoline, s, 0, NULL);
    if (!h) { free(s); return -1; }
    *t = h;
    return 0;
}

void le_thread_join(le_thread t)
{
    WaitForSingleObject((HANDLE)t, INFINITE);
    CloseHandle((HANDLE)t);
}

double le_now(void)
{
    LARGE_INTEGER f, c;
    QueryPerformanceFrequency(&f);
    QueryPerformanceCounter(&c);
    return (double)c.QuadPart / (double)f.QuadPart;
}
#else
void le_mutex_init(le_mutex *m) { pthread_mutex_init(m, NULL); }
void le_mutex_lock(le_mutex *m) { pthread_mutex_lock(m); }
void le_mutex_unlock(le_mutex *m) { pthread_mutex_unlock(m); }
void le_mutex_destroy(le_mutex *m) { pthread_mutex_destroy(m); }
int le_thread_create(le_thread *t, void *(*fn)(void *), void *arg) { return pthread_create(t, NULL, fn, arg); }
void le_thread_join(le_thread t) { pthread_join(t, NULL); }

double le_now(void)
{
    struct timespec ts;
#ifdef CLOCK_MONOTONIC
    clock_gettime(CLOCK_MONOTONIC, &ts);
#else
    timespec_get(&ts, TIME_UTC);
#endif
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}
#endif

int64_t le_getline(char **line, size_t *cap, FILE *f)
{
    size_t len = 0;
    for (;;) {
        if (*cap - len < 2 || !*line) {
            size_t n = *cap < 128 ? 128 : 2 * *cap;
            char *p = realloc(*line, n);
            if (!p) return -1;
            *line = p;
            *cap = n;
        }
        if (!fgets(*line + len, (int)(*cap - len > 0x7fffffff ? 0x7fffffff : *cap - len), f))
            return len ? (int64_t)len : -1;
        len += strlen(*line + len);
        if (len && (*line)[len - 1] == '\n') return (int64_t)len;
    }
}
