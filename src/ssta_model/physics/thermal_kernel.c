/* Same order as two independent bincounts. All output storage is fresh. */
#include <stdint.h>

int thermal_faces(int64_t n, int64_t faces, const int64_t *left,
                  const int64_t *right, const double *conductance,
                  const double *state, double *out, double *incoming) {
    for (int64_t k = 0; k < faces; ++k) {
        int64_t i = left[k], j = right[k];
        if (i < 0 || j < 0 || i >= n || j >= n) return 1;
        double flux = conductance[k] * (state[i] - state[j]);
        out[i] += flux;
        incoming[j] += flux;
    }
    for (int64_t i = 0; i < n; ++i) out[i] -= incoming[i];
    return 0;
}

int thermal_reduce(int64_t n, int64_t cells, int64_t wet,
                   const int64_t *active, const int64_t *mapping,
                   const double *field, const double *weight, double *out) {
    for (int64_t k = 0; k < wet; ++k) {
        int64_t i = active[k], j = mapping[k];
        if (i < 0 || i >= cells || j < 0 || j >= n) return 1;
        out[j] += field[i] * weight[k];
    }
    return 0;
}

int thermal_expand(int64_t n, int64_t cells, int64_t wet,
                   const int64_t *active, const int64_t *mapping,
                   const double *state, double *out) {
    for (int64_t k = 0; k < wet; ++k) {
        int64_t i = active[k], j = mapping[k];
        if (i < 0 || i >= cells || j < 0 || j >= n) return 1;
        out[i] = state[j];
    }
    return 0;
}
