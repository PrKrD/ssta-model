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
#if NARROW
    float32x2_t u = vcvt_f32_f64(l), v = vcvt_f32_f64(r);
    float32x2_t m = vminnm_f32(2.f*vminnm_f32(vabs_f32(u),vabs_f32(v)),
                                .5f*vabs_f32(u+v));
    float64x2_t mag = vcvt_f64_f32(m);
    mask &= vmovl_s32(vreinterpret_s32_u32(vcgt_f32(u*v,vdup_n_f32(0.f))));
#else
    float64x2_t mag = vminnmq_f64(2.*vminnmq_f64(vabsq_f64(l),vabsq_f64(r)),
                                   .5*vabsq_f64(l+r));
    mask &= vcgtq_f64(l*r,z);
#endif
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

static inline void approximate(int64_t n, double *rate, const double *vol) {
    int64_t i=0;
    for (;i+1<n;i+=2) {
        float64x2_t v=vld1q_f64(vol+i);
        float64x2_t x=vrecpeq_f64(v);
        for (int j=0;j<NEWTON;j++) x*=vrecpsq_f64(v,x);
        vst1q_f64(rate+i,vld1q_f64(rate+i)*x);
    }
    if (i<n) rate[i]/=vol[i];
}
