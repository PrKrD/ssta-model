/* E04g-4c strict Stream: float64 NEON only, no contraction or reciprocal approximation. */
#include <stdint.h>
/* Two independent MC stencils at one cell. Gather explicitly: NEON lacks
   arbitrary indexed loads. Keep disabled slopes exactly +0. */
#include <arm_neon.h>
static inline void slopes(double a, double w, double e, double n, double s,
                          int mx, int my, double *x, double *y) {
    float64x2_t c = vdupq_n_f64(a);
    float64x2_t l = c - (float64x2_t){w,n};
    float64x2_t r = (float64x2_t){e,s} - c;
    uint64x2_t mask = (uint64x2_t){-(uint64_t)mx,-(uint64_t)my};
    float64x2_t z = vdupq_n_f64(0.);
    float64x2_t mag = vminnmq_f64(2.*vminnmq_f64(vabsq_f64(l),vabsq_f64(r)),
                                   .5*vabsq_f64(l+r));
    mask &= vcgtq_f64(l*r,z);
    float64x2_t result = vbslq_f64(mask,vbslq_f64(vcltq_f64(l,z),-mag,mag),z);
    vst1q_lane_f64(x,result,0);
    vst1q_lane_f64(y,result,1);
}

/* Adjacent, distinct incidences on a single axis only. No gathering across
   a mask break. The second pass still completes right contributions last. */
static inline void pair_faces(int64_t f, int64_t l, int64_t r, int64_t n,
                              const double *t, const double *sl, const double *flux,
                              double *q, double *bins, double *rate) {
    float64x2_t v=vld1q_f64(flux+f), a=vld1q_f64(t+l), b=vld1q_f64(t+r);
    uint64x2_t positive=vcgeq_f64(v,vdupq_n_f64(0.));
    float64x2_t slope=vbslq_f64(positive,vld1q_f64(sl+l),-vld1q_f64(sl+r));
    float64x2_t face=vbslq_f64(positive,a,b)+.5*slope;
    vst1q_f64(q+f,face);
    if (bins) {
        float64x2_t amount=v*face;
        vst1q_f64(bins+l,vld1q_f64(bins+l)-amount);
        vst1q_f64(bins+n+r,vld1q_f64(bins+n+r)+amount);
    }
    vst1q_f64(rate+l,vld1q_f64(rate+l)-v*(face-a));
}

/* Optional float64 MC face/RHS kernel. No fast-math or change to RK2/CFL. */
#include <math.h>
#include <stdint.h>

int muscl_rhs(int64_t n, int64_t faces, const double *t, const double *volume,
    const double *flux, const int32_t *left, const int32_t *right,
    const int32_t *west, const int32_t *east, const int32_t *north, const int32_t *south,
    const uint8_t *slope_x, const uint8_t *slope_y, int64_t split,
    const int32_t *boundary_index, const double *boundary,
    double *sx, double *sy, double *q, double *rate, int64_t openings, double *bins) {
    if (bins) for (int64_t i=0;i<2*n;i++) bins[i]=0.0;
    for (int64_t i=0;i<n;i++) {
        if ((uint64_t)west[i]>=(uint64_t)n || (uint64_t)east[i]>=(uint64_t)n ||
            (uint64_t)north[i]>=(uint64_t)n || (uint64_t)south[i]>=(uint64_t)n)
            return 1;
        slopes(t[i],t[west[i]],t[east[i]],t[north[i]],t[south[i]],slope_x[i],slope_y[i],sx+i,sy+i);
        rate[i]=0.0;
    }
    for (int64_t f=0;f<faces;f++) {
        int64_t l=left[f],r=right[f];
        if (l>=n || r>=n || l< -1 || r< -1 || (l<0 && r<0)) return 2;
        if (f+1<faces && f+1!=split && l>=0 && r>=0 && l+1<n && r+1<n &&
            left[f+1]==l+1 && right[f+1]==r+1) {
            pair_faces(f,l,r,n,t,f<split?sx:sy,flux,q,bins,rate);
            f++;
            continue;
        }
        if (l>=0 && r>=0) {
            int64_t donor=flux[f]>=0.0 ? l : r;
            double slope=f<split ? sx[donor] : sy[donor];
            q[f]=t[donor]+(flux[f]>=0.0 ? 0.5 : -0.5)*slope;
        } else {
            if ((uint64_t)boundary_index[f]>=(uint64_t)openings) return 3;
            int64_t cell=l>=0?l:r;
            double outward=l>=0?flux[f]:-flux[f];
            q[f]=outward>=0.0 ? t[cell] : boundary[boundary_index[f]];
        }
        /* Independent conservative bins use q, not the gradient-form rate.
           Keep left and right accumulation order even for repeated cells. */
        if (bins) {
            double transport=flux[f]*q[f];
            if (l>=0) bins[l]+=-transport;
            if (r>=0) bins[n+r]+=transport;
        }
        if (l>=0) rate[l]+=-flux[f]*(q[f]-t[l]);
    }
    /* Complete all left contributions before any right contributions. */

    for (int64_t f=0;f<faces;f++) {
        int64_t r=right[f];
        if (r<0) continue;
        if (f+1<faces && right[f+1]==r+1) {
            float64x2_t d=vld1q_f64(q+f)-vld1q_f64(t+r);
            vst1q_f64(rate+r,vld1q_f64(rate+r)+vld1q_f64(flux+f)*d);
            ++f;
        } else rate[r]+=flux[f]*(q[f]-t[r]);
    }
    for (int64_t i=0;i<n;i++) rate[i]/=volume[i];
    return 0;
}

/* Match the two separate bincounts, then add to the running RK ledger.
   Never combine the signed face bins with the advective difference. */
int muscl_account(int64_t n, int64_t faces, int64_t openings,
    const double *t, const double *divergence, const double *flux,
    const int32_t *left, const int32_t *right, const double *q,
    const int64_t *open_cell, const double *incoming, const double *outgoing,
    double *restrict sums, double *restrict work, int binned) {
    double *lbin=work, *rbin=work+n;
    double *up=work+2*n, *down=work+3*n, *absolute=work+4*n;
    if (!binned) {
        for (int64_t i=0;i<2*n;i++) work[i]=0.0;
        for (int64_t f=0;f<faces;f++) {
            int64_t l=left[f], r=right[f];
            if (l>=n || r>=n || l< -1 || r< -1 || (l<0 && r<0)) return 1;
            double transport=flux[f]*q[f];
            if (l>=0) lbin[l]+=-transport;
            if (r>=0) rbin[r]+=transport;
        }
    }
    #ifdef __clang__
    #pragma clang loop vectorize(enable)
    #endif
    for (int64_t i=0;i<n;i++) {
        double d=divergence[i], v=t[i], signed_term=d*v;
        up[i]=(d>0.0 ? d : 0.0)*v;
        down[i]=(d<0.0 ? -d : 0.0)*v;
        absolute[i]=fabs(signed_term);
        sums[i]+=lbin[i]+rbin[i];
        sums[n+i]+=signed_term;
        sums[2*n+i]+=up[i];
        sums[3*n+i]+=down[i];
    }
    /* Reuse the two bins only on the sparse open support. Multiple
       openings can share a cell: finish its entire bin before adding. */
    for (int64_t j=0;j<openings;j++) {
        int64_t c=open_cell[j];
        if (c<0 || c>=n) return 2;
        lbin[c]=rbin[c]=0.0;
    }
    for (int64_t j=0;j<openings;j++) {
        lbin[open_cell[j]]+=incoming[j];
        rbin[open_cell[j]]+=outgoing[j];
    }
    for (int64_t j=0;j<openings;j++) {
        int64_t c=open_cell[j];
        sums[4*n+c]+=lbin[c];
        sums[5*n+c]+=rbin[c];
        lbin[c]=rbin[c]=0.0;
    }
    return 0;
}

#include <fenv.h>
int standard_fp(void) {
    volatile double tiny = 0x1p-1022;
    return fegetround() == FE_TONEAREST && tiny * 0.5 == 0x1p-1023;
}
