"""Write the plotting selections of two exported tables.

figS3_fm.dat holds one detection flag per method and modulation frequency.
Fig. S3(a) draws detected and missed cases with different marks, so each
series is split into two files, figS3_<am|pm>_<method>_<det|miss>.dat.
fig2_theta.dat is the angle column of fig2_returns.dat with a break where the
angle wraps. Uses only the Python standard library.
"""
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "figs" / "data"
METHODS = ["geo_v5", "m_pencil", "tf_ls", "gdsc", "pmu_P"]


def read(name):
    lines = (DATA / name).read_text().splitlines()
    return lines[0].split(), [line.split() for line in lines[1:] if line.strip()]


def write(name, lines):
    (DATA / name).write_text("\n".join(lines) + "\n")


def main():
    header, rows = read("figS3_fm.dat")
    for level, method in enumerate(METHODS, 1):
        for kind, offset in (("am", -0.15), ("pm", 0.15)):
            col = header.index("%s_%s" % (kind, method))
            for state, flag in (("det", "1"), ("miss", "0")):
                points = ["%s %g" % (r[0], level + offset) for r in rows if r[col] == flag]
                write("figS3_%s_%s_%s.dat" % (kind, method, state), ["fm y"] + points)

    header, rows = read("fig2_returns.dat")
    col = header.index("theta_raw")
    lines = ["tau_ms theta"]
    for previous, row in zip([None] + rows[:-1], rows):
        if previous is not None and abs(float(row[col]) - float(previous[col])) > 180:
            lines.append("%g nan" % ((float(previous[0]) + float(row[0])) / 2))
        lines.append("%s %s" % (row[0], row[col]))
    write("fig2_theta.dat", lines)
    print("21 files written to", DATA)


if __name__ == "__main__":
    main()
