"""Independent integration on polygon sides, in distance and arclength."""

import json
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path

import mpmath as mp
from flint import ctx
from verify import verify


def geometry():
    # Outward normal angles in units of 15 degrees.
    alphas = [-7, -3, 1, 5, 9, 13]
    points = [mp.expjpi(mp.mpf(k) / 12) for k in alphas]
    ha = mp.cospi(mp.mpf(1) / 12) / 2
    hb = mp.sqrt(mp.mpf(1) / 2)
    h = [ha, hb, ha, ha, hb, ha]
    return points, h, ha, mp.sinpi(mp.mpf(1) / 12)


def dot(a, b):
    return (a.conjugate() * b).real


def build(shrunk):
    axes, support, H, _cross = geometry()
    if shrunk:
        axes = [axes[i] for i in [0, 2, 3, 5]]
        support = [H] * 4
    sides = []
    for i, w in enumerate(axes):
        tang = w * 1j

        def intercept(j, i=i, w=w, tang=tang):
            v = axes[j % len(axes)]
            return (
                (support[j % len(axes)] - dot(w, v) * support[i]) / dot(tang, v),
                (dot(w, v) - 1) / dot(tang, v),
            )

        z, dz = intercept(i - 1)
        u, du = intercept(i + 1)
        # Arclength coordinates of the endpoints on this support line.
        sides.append((support[i], z, dz, u - z, du - dz))
    return sides


def area_terms(sides):
    c0 = sum(h * l for h, z, d, l, v in sides) / 2
    c1 = sum(h * v - l for h, z, d, l, v in sides) / 2
    c2 = -sum(v for h, z, d, l, v in sides) / 2
    return c0, c1, c2


def direct(q, sides, eps):
    lengths = [l + q * v for _, _, _, l, v in sides]
    L = sum(lengths)
    dL = sum(v for *_, v in sides)
    a, b, c = area_terms(sides)
    t = 1 - a - q * (b + c * q)
    dt = -b - 2 * c * q
    if t < eps:
        v = t / eps
        height = 2 * v * v * eps - v**3 * eps
        dh = dt * (4 * v - 3 * v**2)
    else:
        height = t
        dh = dt
    radius = 2 * mp.sqrt(height * (1 - height))
    dr = 2 * dh * (1 - 2 * height) / radius
    S = mp.mpf(0)
    dS = mp.mpf(0)
    total = mp.mpf(0)
    # In the side tangent and inward normal directions, compute all
    # derivatives of the Bloch vector. These squared norms are quadratic
    # in the position along the side, so Simpson is exact in that variable.
    for (_, _, dz, _, v), ell in zip(sides, lengths):
        for u, weight in ((0, 1), (mp.mpf("0.5"), 4), (1, 1)):
            omega = 2 * mp.pi / L
            vnormal = omega * (dS - dz - dL * (S + ell * u) / L)
            grad2 = dr**2 + 4 * dh**2 + radius**2 * (vnormal**2 + omega**2)
            total += ell * weight * grad2 / 24
        dS += v
        S += ell
    return total


def integrate(data, order):
    xa, wa = mp.gauss_quadrature(order, "legendre")

    def gauss(func, a, b):
        r = (b - a) / 2
        return r * mp.fsum(w * func(a + (x + 1) * r) for x, w in zip(xa, wa))

    _, _, H, cross = geometry()
    outer, inner = build(False), build(True)
    a, b, c = area_terms(outer)
    assert abs(a - 1) < mp.mpf("1e-45")
    # Split the logarithmic singularity into geometric panels in q.
    core = gauss(lambda q: direct(q, inner, 0), cross, H)
    for n, k in data:
        eps = mp.power(2, -n)
        cut = mp.findroot(lambda q, eps=eps: 1 - a - q * (b + c * q) - eps, eps / 4)

        def layer(q, eps=eps):
            return direct(q, outer, eps)

        value = core + gauss(layer, 0, cut)
        left = cut
        while left < cross:
            right = min(2 * left, cross)
            value += gauss(layer, left, right)
            left = right
        assert k < value * 10**10 < k + 1
        print("Direct", order, n, mp.nstr(value, 19))


def controls(data):
    wrong = [None, [], data[:-1], data[::-1], data + [data[0]]]
    for j, (n, k) in enumerate(data):
        for item in ([n, k + 1], [n, k - 1], [n, True], [n, 0]):
            bad = data.copy()
            bad[j] = item
            wrong.append(bad)
    for case in wrong:
        with redirect_stdout(StringIO()):
            try:
                verify(case)
            except ValueError:
                continue
            raise ValueError("accepted modified input")
    print("Rejected", len(wrong), "invalid inputs")


if __name__ == "__main__":
    mp.mp.dps = 54
    ctx.prec = 224
    data = json.loads(Path("energy.json").read_text())
    for order in (14, 22):
        integrate(data, order)
    controls(data)
