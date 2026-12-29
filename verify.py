"""Energy of the piecewise Lipschitz trial maps in the note."""

import json
from pathlib import Path

from flint import acb, arb, ctx

SIZES = (2, 6, 12, 20, 36)
SCALE = 10**10


def energy(m):
    eps = arb(2) ** (-m)
    s = arb(3).sqrt()
    c = 2 + s
    k = 4 * c
    b = 8 * s
    q = 32 / s
    # After the short edges disappear the perimeter squared is q*(1-t).
    turn = (q - k) / (q - b)
    p2 = q * (1 - turn)
    pi2 = arb.pi() ** 2

    def polar(t, h):
        p = k - b * t
        return 4 * pi2 * h * (1 - h) / p * (10 + 2 * p2 / p) / 9

    def shell(u, _):
        t = eps * u
        h = t * u * (2 - u)
        return (k - b * t) * (4 - 3 * u) ** 2 / (4 * (2 - u) * (1 - h)) + eps * polar(
            t, h
        )

    def rest(t, _):
        return polar(t, t)

    wall = acb.integral(shell, 0, 1)
    middle = c * (turn / eps).log() - (k - b) / 4 * ((1 - turn) / (1 - eps)).log()
    middle += acb.integral(rest, eps, turn)
    inner = -q / 4 * turn.log() + 32 * pi2 / (9 * q) * (1 - turn**2)
    z = wall + middle + inner
    if not z.imag.contains(0):
        raise ValueError("imaginary residual")
    return z.real


def verify(data):
    if type(data) is not list or len(data) != len(SIZES):
        raise ValueError("list")
    for m, row in zip(SIZES, data):
        if (
            type(row) is not list
            or len(row) != 2
            or any(type(v) is not int for v in row)
        ):
            raise ValueError("format")
        n, a = row
        if n != m or not 0 < a < 10**14:
            raise ValueError("row")
        z = energy(n)
        if not arb(a) / SCALE < z < arb(a + 1) / SCALE:
            raise ValueError("bracket")
        print(m, z.str(15))


if __name__ == "__main__":
    ctx.prec = 176
    verify(json.loads(Path("energy.json").read_text()))
