/* timer.h - chronomètre haute résolution (Windows / POSIX) */
#ifndef TIMER_H
#define TIMER_H

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
static inline double now_sec(void)
{
    static LARGE_INTEGER freq = { 0 };
    LARGE_INTEGER t;
    if (freq.QuadPart == 0) QueryPerformanceFrequency(&freq);
    QueryPerformanceCounter(&t);
    return (double)t.QuadPart / (double)freq.QuadPart;
}
#else
#include <time.h>
static inline double now_sec(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}
#endif

#endif
