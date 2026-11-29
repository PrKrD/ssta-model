/* Optional float64 MC face/RHS kernel. No fast-math or change to RK2/CFL. */
#include <math.h>
#include <stdint.h>

static double mc(double a, double b) {
    if (!(a*b > 0.0)) return 0.0;
    double magnitude=fmin(fmin(2.0*fabs(a),2.0*fabs(b)),0.5*fabs(a+b));
    return a>0.0 ? magnitude : -magnitude;
}

void muscl_rhs(int64_t n, int64_t faces, const double *t, const double *volume,
    const double *flux, const int64_t *left, const int64_t *right,
    const int64_t *west, const int64_t *east, const int64_t *north, const int64_t *south,
    const uint8_t *slope_x, const uint8_t *slope_y, const int64_t *axis,
    const int64_t *boundary_index, const double *boundary,
    double *sx, double *sy, double *q, double *rate) {
    for (int64_t i=0;i<n;i++) {
        sx[i]=slope_x[i] ? mc(t[i]-t[west[i]],t[east[i]]-t[i]) : 0.0;
        sy[i]=slope_y[i] ? mc(t[i]-t[north[i]],t[south[i]]-t[i]) : 0.0;
        rate[i]=0.0;
    }
    for (int64_t f=0;f<faces;f++) {
        int64_t l=left[f],r=right[f];
        if (l>=0 && r>=0) {
            q[f]=flux[f]>=0.0 ? t[l]+0.5*(axis[f]==0?sx[l]:sy[l])
                                     : t[r]-0.5*(axis[f]==0?sx[r]:sy[r]);
        } else {
            int64_t cell=l>=0?l:r;
            double outward=l>=0?flux[f]:-flux[f];
            q[f]=outward>=0.0 ? t[cell] : boundary[boundary_index[f]];
        }
    }
    /* Match NumPy's left-then-right accumulation ordering. */
    for (int64_t f=0;f<faces;f++) if(left[f]>=0)
        rate[left[f]]+=-flux[f]*(q[f]-t[left[f]]);
    for (int64_t f=0;f<faces;f++) if(right[f]>=0)
        rate[right[f]]+=flux[f]*(q[f]-t[right[f]]);
    for (int64_t i=0;i<n;i++) rate[i]/=volume[i];
}
