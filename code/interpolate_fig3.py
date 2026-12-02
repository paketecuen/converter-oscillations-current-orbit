"""Draw shape-preserving guides through the unchanged cycle samples of Fig. 3(c).

The cubic Hermite interpolant passes through every exported residual and stays
within adjacent sample values. It is only a guide to the eye: no fitted slope,
reported residual, original data file, or simulation is modified. The manuscript
shows the original samples as markers and identifies the curves as guides.

Uses only the Python standard library so that `make all` needs no SciPy install.
"""

from pathlib import Path


def slopes(x, y):
    h = [b - a for a, b in zip(x, x[1:])]
    if not all(v > 0 for v in h):
        raise ValueError("Sample times must increase strictly")
    sec = [(b - a) / step for a, b, step in zip(y, y[1:], h)]

    def endpoint(h0, h1, s0, s1):
        d = ((2 * h0 + h1) * s0 - h0 * s1) / (h0 + h1)
        if d * s0 <= 0:
            return 0.0
        if s0 * s1 <= 0 and abs(d) > 3 * abs(s0):
            return 3 * s0
        return d

    out = [endpoint(h[0], h[1], sec[0], sec[1])]
    for j in range(1, len(x) - 1):
        left, right = sec[j - 1], sec[j]
        if left * right <= 0:
            out.append(0.0)
        else:
            w1, w2 = 2 * h[j] + h[j - 1], h[j] + 2 * h[j - 1]
            out.append((w1 + w2) / (w1 / left + w2 / right))
    out.append(endpoint(h[-1], h[-2], sec[-1], sec[-2]))
    return out


def interpolate(x, y, subdivisions=16):
    d = slopes(x, y)
    out = []
    for j in range(len(x) - 1):
        h = x[j + 1] - x[j]
        for k in range(subdivisions):
            u = k / subdivisions
            v = ((2 * u**3 - 3 * u**2 + 1) * y[j]
                 + (u**3 - 2 * u**2 + u) * h * d[j]
                 + (-2 * u**3 + 3 * u**2) * y[j + 1]
                 + (u**3 - u**2) * h * d[j + 1])
            out.append((x[j] + u * h, v))
    return out + [(x[-1], y[-1])]


if __name__ == "__main__":
    data = Path(__file__).resolve().parent.parent / "figs" / "data"
    rows = [list(map(float, line.split())) for line in
            (data / "fig3_areas.dat").read_text().splitlines()[1:] if line.strip()]
    t = [r[0] for r in rows]
    area = interpolate(t, [r[3] for r in rows])
    norm = interpolate(t, [r[4] for r in rows])
    path = data / "fig3_guides.dat"
    with path.open("w") as f:
        f.write("t res_R res_N\n")
        for (time, r_area), (_, r_norm) in zip(area, norm):
            f.write(f"{time:.12g} {r_area:.12g} {r_norm:.12g}\n")
    print(f"Figure 3(c): {len(rows)} original samples; {len(area)} guide points.")
