/*
 * Portability: the few things C11 leaves to the platform. POSIX systems (Linux, macOS, the BSDs,
 * MinGW/Cygwin) use pthreads and clock_gettime; native Windows uses the Win32 API.
 */
#ifndef LEST_COMPAT_H
#define LEST_COMPAT_H

#include <stdint.h>
#include <stdio.h>

#ifdef _WIN32
typedef struct { void *srw; } le_mutex;         /* an SRWLOCK, which is one pointer */
typedef void *le_thread;                        /* a HANDLE */
#else
#include <pthread.h>
typedef pthread_mutex_t le_mutex;
typedef pthread_t le_thread;
#endif

void le_mutex_init(le_mutex *m);
void le_mutex_lock(le_mutex *m);
void le_mutex_unlock(le_mutex *m);
void le_mutex_destroy(le_mutex *m);
/* 0 on success */
int le_thread_create(le_thread *t, void *(*fn)(void *), void *arg);
void le_thread_join(le_thread t);

/* seconds from an arbitrary origin, for timing */
double le_now(void);

/* getline(): reads a whole line into *line (grown as needed); -1 at end of input */
int64_t le_getline(char **line, size_t *cap, FILE *f);

#endif
