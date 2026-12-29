/* E04g-3 only. Validated natural-order CSC factors; unit L and explicit U. */
void lines(int n, const int *lp, const int *li, const double *lv,
           const int *up, const int *ui, const double *uv, double *x) {
    for (int j = 0; j < n; ++j) {
        double y = x[j];
        for (int k = lp[j]+1; k < lp[j+1]; ++k)
            x[li[k]] -= lv[k]*y;
    }
    for (int j = n-1; j >= 0; --j) {
        int end = up[j+1]-1;
        double y = x[j] / uv[end];
        x[j] = y;
        for (int k = up[j]; k < end; ++k)
            x[ui[k]] -= uv[k]*y;
    }
}
