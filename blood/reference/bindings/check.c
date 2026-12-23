#include "reference.h"
#include <stdio.h>
#include <stdlib.h>

int main(int argc, char **argv) {
    if (argc != 3) return 2;
    FILE *f = fopen(argv[1], "rb");
    if (!f || fseek(f, 0, SEEK_END)) return 3;
    long len = ftell(f);
    if (len <= 0) return 4;
    rewind(f);
    size_t size = (size_t)len;
    uint8_t *input = malloc(size);
    if (!input || fread(input, 1, size, f) != size) return 5;
    fclose(f);
    const uint64_t config[] = {strtoull(argv[2], NULL, 10), 1000000};
    uint8_t sentinel = 123;
    int64_t n = jkopt_reference(input, size, config, 2, &sentinel, 1);
    if (n <= 1 || sentinel != 123) return 6;
    uint8_t *output = malloc((size_t)n);
    if (!output || jkopt_reference(input, size, config, 2, output, (size_t)n) != n) return 7;
    if (fwrite(output, 1, (size_t)n, stdout) != (size_t)n) return 8;
    free(input);
    free(output);
    blood_thread_leave();
    return 0;
}
