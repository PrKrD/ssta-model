/* Strict translation unit. Never link the experimental flag set into startup. */
#include <stdint.h>
#include <math.h>
#include <fenv.h>

uint64_t environment(void) {
#if defined(__aarch64__)
    uint64_t fp;
    __asm__ volatile ("mrs %0, fpcr" : "=r"(fp));
    return fp;
#else
    return (uint64_t)fegetround();
#endif
}

double gradual(double x) { return x * .5; }

static int bad(const double *v, int64_t n) {
    int b=0;
    for (int64_t i=0;i<n;i++) b |= !isfinite(v[i]);
    return b;
}

int invalid(int64_t fused, int64_t n, int64_t m, const double *sx, const double *sy,
            const double *q, const double *rate, const double *bins) {
    return bad(sx,n) | bad(sy,n) | bad(q,m) | bad(rate,n) | bad(bins,fused?2*n:0);
}
