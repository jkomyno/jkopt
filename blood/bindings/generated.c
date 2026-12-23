/* Exercise Blood's emitted C declarations independently of the release header. */
#include "blood.h"
#include <assert.h>
#include <string.h>

int main(void) {
    const uint8_t input[] = "NAME q\nROWS\n N c\nCOLUMNS\n x c -2\nENDATA\n";
    uint8_t output[1024];
    int64_t n = jkopt_parse(input, sizeof(input) - 1, NULL, 0);
    assert(n > 0 && n < (int64_t)sizeof(output));
    assert(jkopt_parse(input, sizeof(input) - 1, output, sizeof(output)) == n);
    output[n] = 0;
    assert(strstr((const char *)output, "\"column_names\":[\"x\"]"));
    assert(!blood_cdylib_last_trap());
    blood_thread_leave();
    return 0;
}
