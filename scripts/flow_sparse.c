// Fixed 28x28 MNIST integer inputs and nonnegative weights summing to 16.
// All prefix sums fit in int32, all distances are truncated at eight.
#include <stdint.h>
#include <stdlib.h>

static int min2(int a, int b) { return a < b ? a : b; }

void predict(const int64_t *b, const int64_t *weights, int64_t *p) {
    int prefix[29][29] = {0}, mass = 0;
    int sign = b[784] <= 0 ? 1 : -1;
    for (int i = 0; i < 28; i++) {
        int row = 0;
        for (int j = 0; j < 28; j++) {
            int v = (int)b[28*i+j];
            row += sign*v;
            mass += abs(v);
            prefix[i+1][j+1] = prefix[i][j+1] + row;
        }
    }
    const int64_t *w = weights + 32*(3*llabs(b[784]) >= mass);
    for (int i = 0; i < 784; i++) p[i] = sign*8*w[1]*((prefix[28][28] > 0) - (prefix[28][28] < 0));
    p[784] = 0;
    const int radii[] = {0, 1, 3, 6, 10};
    for (int k = 0; k < 5; k++) {
        int r = radii[k];
        for (int side = 0; side < 2; side++) {
            const int64_t *a = w + 2 + 6*k + side;
            if (!(a[0] | a[2] | a[4])) continue;
            int d[784], s = side ? -1 : 1;
            for (int i = 0; i < 28; i++) {
                int t = i < r ? 0 : i-r, u = min2(i+r+1, 28);
                for (int j = 0; j < 28; j++) {
                    int l = j < r ? 0 : j-r, h = min2(j+r+1, 28);
                    int v = prefix[u][h]-prefix[u][l]-prefix[t][h]+prefix[t][l];
                    int m = 28*i+j;
                    d[m] = s*v < 0 ? 0 : 8;
                    if (i) d[m] = min2(d[m], d[m-28]+1);
                    if (j) d[m] = min2(d[m], d[m-1]+1);
                }
            }
            for (int m = 783; m >= 0; m--) {
                if (m < 756) d[m] = min2(d[m], d[m+28]+1);
                if (m%28 < 27) d[m] = min2(d[m], d[m+1]+1);
                int v = s*d[m];
                p[m] += sign*(a[0]*v + a[2]*min2(v+3,8) + a[4]*min2(v+6,8));
            }
        }
    }
}
