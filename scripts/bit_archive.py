"""Lossless LP vector codec. Dimensions and model order come from the TSV."""

from fractions import Fraction as F

from bit_cost import encoding
from grid_certificate import require


def uint(n):
    require(n >= 0, "unsigned")
    while n >= 128:
        yield (n & 127) | 128
        n >>= 7
    yield n


def read_uint(data):
    n = shift = 0
    for b in data:
        n |= (b & 127) << shift
        if b < 128:
            return n
        shift += 7
    raise ValueError("truncated varint")


def encode(x, d, local):
    parts, size = encoding(x, d, local)
    header = bytearray()
    if local:
        table = {v: i for i, v in enumerate(sorted({b for _, b in parts}))}
        header.extend(uint(len(table)))
        for b in table:
            header.extend(uint(b))
    else:
        header.extend(uint(d))
    dense = bytearray()
    sparse = bytearray(uint(sum(bool(v) for v in x)))
    last = -1
    for j, (n, b) in enumerate(parts):
        term = bytearray(uint(2 * n if n >= 0 else -2 * n - 1))
        if local:
            term.extend(uint(table[b]))
        dense.extend(term)
        if n:
            sparse.extend(uint(j - last))
            sparse.extend(term)
            last = j
    use_sparse = len(sparse) < len(dense)
    result = (
        bytes([int(local) * 2 + int(use_sparse)])
        + header
        + (sparse if use_sparse else dense)
    )
    require(len(result) == size, "size model")
    return result


def decode(data, length):
    mode = next(data)
    require(mode < 4, "mode")
    if mode & 2:
        count = read_uint(data)
        require(0 < count <= length, "table")
        ds = [read_uint(data) for _ in range(count)]
    else:
        ds = [read_uint(data)]
    require(min(ds) > 0, "positive scales")
    x = [F(0)] * length
    count = read_uint(data) if mode & 1 else length
    require(count <= length, "length")
    j = -1
    for _ in range(count):
        step = read_uint(data) if mode & 1 else 1
        j += step
        require(step > 0 and j < length, "index")
        t = read_uint(data)
        b = read_uint(data) if mode & 2 else 0
        require(b < len(ds), "scale index")
        x[j] = F(-((t + 1) // 2) if t & 1 else t // 2, ds[b])
    return x
