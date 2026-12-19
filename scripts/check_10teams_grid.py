"""Find a second proof using only parity on the forced rows and boxes."""

import json

from grid_certificate import PROOFS, check, forced, require


def verify(data):
    dual = check(data)
    require(dual == 917 and data["dx"] == 2, "unexpected objective or denominator")
    equations = forced(data)[0][:-1]
    x = data["x"]
    # Bit 0 holds the RHS. XOR tracks the original forced rows giving 0 = 1 mod 2.
    pivots = {}
    for i, (a, b) in enumerate(equations):
        bits = (b & 1) | sum((v & 1) << (j+1) for j, v in a.items())
        used = 1 << i
        while bits > 1:
            j = bits.bit_length()
            if j not in pivots:
                pivots[j] = bits, used
                break
            mask, support = pivots[j]
            bits ^= mask
            used ^= support
        if bits == 1:
            coeff = [0]*len(x)
            total = 0
            for k, (row, value) in enumerate(equations):
                if (used >> k) & 1:
                    total += value
                    for j, v in row.items():
                        coeff[j] += v
            require(total % 2 and all(v % 2 == 0 for v in coeff), "bad obstruction")
            return dual, used.bit_count(), total
    raise ValueError("no parity obstruction")


if __name__ == "__main__":
    with PROOFS.open() as stream:
        data, = (p for p in map(json.loads, stream) if p["name"] == "10teams")
    print("LP optimum, forced equations in parity proof, RHS sum", verify(data))
