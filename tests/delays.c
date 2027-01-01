/* Loaded before OpenMP's library, it holds random threads back for some microseconds whenever they ask for work, a lock
   or the others. What depends on which thread comes first then differs from run to run, as it would on a busy computer.
   DELAYS is the seed. Used by run_repeat.py. */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <stdbool.h>
#include <stdlib.h>
#include <sys/syscall.h>
#include <time.h>
#include <unistd.h>

static unsigned base = 1;
static __thread unsigned seed;

__attribute__((constructor)) static void start(void)
{
    const char* given = getenv("DELAYS");
    if (given) base = (unsigned)atoi(given);
}

/* One time in `one_in`, wait for up to `most` microseconds. */
static void hold(unsigned one_in, unsigned most)
{
    if (!seed) seed = (base * 2654435761u) ^ ((unsigned)syscall(SYS_gettid) * 40503u) ^ 1u;
    seed = seed * 1103515245u + 12345u;
    const unsigned drawn = seed >> 8;
    if (drawn % one_in == 0)
    {
        struct timespec t = {0, (long)(drawn % most) * 1000};
        nanosleep(&t, 0);
    }
}

#define REAL(name) if (!real) real = dlsym(RTLD_NEXT, #name)

#define NEXT(name) \
    bool name(long* from, long* to) \
    { static bool (*real)(long*, long*); REAL(name); hold(4, 60); return real(from, to); }

#define START(name) \
    bool name(long first, long last, long step, long chunk, long* from, long* to) \
    { \
        static bool (*real)(long, long, long, long, long*, long*); \
        REAL(name); hold(2, 100); return real(first, last, step, chunk, from, to); \
    }

#define PLAIN(name) \
    void name(void) \
    { static void (*real)(void); REAL(name); hold(3, 60); real(); }

NEXT(GOMP_loop_dynamic_next)
NEXT(GOMP_loop_guided_next)
NEXT(GOMP_loop_nonmonotonic_dynamic_next)
NEXT(GOMP_loop_nonmonotonic_guided_next)
START(GOMP_loop_dynamic_start)
START(GOMP_loop_guided_start)
START(GOMP_loop_nonmonotonic_dynamic_start)
START(GOMP_loop_nonmonotonic_guided_start)
PLAIN(GOMP_critical_start)
PLAIN(GOMP_barrier)

void GOMP_critical_name_start(void** lock)
{
    static void (*real)(void**);
    REAL(GOMP_critical_name_start);
    hold(3, 60);
    real(lock);
}
