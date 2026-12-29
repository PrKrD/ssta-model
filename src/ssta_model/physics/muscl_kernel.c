/* Optional float64 MC face/RHS kernel. No fast-math or change to RK2/CFL. */
#include <math.h>
#include <stdint.h>

static double mc(double a, double b) {
    double magnitude=fmin(fmin(2.0*fabs(a),2.0*fabs(b)),0.5*fabs(a+b));
    return a*b>0.0 ? copysign(magnitude,a) : 0.0;
}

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
        sx[i]=slope_x[i] ? mc(t[i]-t[west[i]],t[east[i]]-t[i]) : 0.0;
        sy[i]=slope_y[i] ? mc(t[i]-t[north[i]],t[south[i]]-t[i]) : 0.0;
        rate[i]=0.0;
    }
    for (int64_t f=0;f<faces;f++) {
        int64_t l=left[f],r=right[f];
        if (l>=n || r>=n || l< -1 || r< -1 || (l<0 && r<0)) return 2;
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
    for (int64_t f=0;f<faces;f++) if(right[f]>=0)
        rate[right[f]]+=flux[f]*(q[f]-t[right[f]]);
    for (int64_t i=0;i<n;i++) rate[i]/=volume[i];
    return 0;
}

/* Match the two separate bincounts, then add to the running RK ledger.
   Never combine the signed face bins with the advective difference. */
int muscl_account(int64_t n, int64_t faces, int64_t openings,
    const double *t, const double *divergence, const double *flux,
    const int32_t *left, const int32_t *right, const double *q,
    const int64_t *open_cell, const double *incoming, const double *outgoing,
    double *sums, double *work, int binned) {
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
