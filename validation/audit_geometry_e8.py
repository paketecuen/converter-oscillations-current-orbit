"""Independent algebraic checks and direct checks on six stored plant records.

Uses complex numbers only as coordinates of the oriented Kirchhoff plane.
The per-phase products are constructed independently via the Clarke transpose.
No frozen MATLAB helper is executed or changed by this script.
"""
import csv
import hashlib
import json
import os
from pathlib import Path
import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
E8 = PAPER / "experiments/e8"
DATA = Path(os.environ.get("RECORDS_DIR", str(PAPER / "records")))
C = np.sqrt(2/3) * np.array([[1, -.5, -.5], [0, np.sqrt(3)/2, -np.sqrt(3)/2]])
rng = np.random.RandomState(20261019)


def phase(z):
    return np.stack((z.real, z.imag), axis=-1) @ C


def plane(x):
    q = x @ C.T
    return q[..., 0] + 1j*q[..., 1]


def rms(z):
    return np.sqrt(np.mean(abs(z)**2))


def powers(z, w):
    return np.conj(w)*z, z/w, np.conj(w)*z/abs(w)


z = rng.uniform(.5, 2, (2, 10000))*np.exp(1j*rng.uniform(-np.pi, np.pi, (2, 10000)))
w = rng.uniform(.5, 2, (2, 10000))*np.exp(1j*rng.uniform(-np.pi, np.pi, (2, 10000)))
p = phase(z)*phase(w)
pk = plane(p)
pn = p.sum(axis=-1)/np.sqrt(3)
errs = {
    "power_plane": float(np.max(abs(pk-np.conj(w*z)/np.sqrt(6)))),
    "normal_component": float(np.max(abs(pn-np.real(np.conj(w)*z)/np.sqrt(3)))),
    "p_spinor": float(np.max(abs(pk[1]/pk[0]-np.conj(w[1]/w[0]*z[1]/z[0])))),
}
M, Y, V = powers(z, w)
Su, Si = w[1]/w[0], z[1]/z[0]
errs.update({"M_spinor": float(np.max(abs(M[1]/M[0]-np.conj(Su)*Si))),
             "Y_spinor": float(np.max(abs(Y[1]/Y[0]-Si/Su))),
             "V_spinor": float(np.max(abs(V[1]/V[0]-np.conj(Su)*Si/abs(Su))))})
chi = rng.uniform(-np.pi, np.pi, z.shape)
rot = np.exp(1j*chi)
Mr, Yr, Vr = powers(rot*z, rot*w)
errs["common_rotation"] = float(max(np.max(abs(M-Mr)), np.max(abs(Y-Yr)), np.max(abs(V-Vr))))
u0 = rng.uniform(-1, 1, z.shape)
errs["zero_sequence_correction"] = float(np.max(abs(plane(phase(z)*(phase(w)+u0[..., None])) - pk - u0*z)))
assert max(errs.values()) < 1e-12

# A perfectly locked current makes rho_p equal the voltage locked fraction.
t = np.arange(30000)/10000
carrier, side = np.exp(2j*np.pi*50*t), np.exp(2j*np.pi*21*t)
rho = lambda x, k: abs(np.mean(x*carrier**(-k)))/rms(x)
z0, w0 = carrier, carrier*(1+.7*side+.5/side)
clean_current_error = abs(rho(w0, 1)-rho(np.conj(w0*z0), -2))
assert clean_current_error < 1e-13
# Opposite sidebands contribute to the product's 2f1 line; factorization fails.
z1, w1 = carrier*(1+side), carrier*(1+1/side)
factor = dict(rho_i=float(rho(z1, 1)), rho_u=float(rho(w1, 1)),
              rho_p=float(rho(np.conj(w1*z1), -2)), product=float(rho(z1, 1)*rho(w1, 1)))
assert abs(factor["rho_p"]-factor["product"]) > .3
# A zero 50-Hz component in both signals can still give rho_p=1.
z2, w2 = carrier*side, carrier/side
counter = dict(rho_i=float(rho(z2, 1)), rho_u=float(rho(w2, 1)), rho_p=float(rho(np.conj(z2*w2), -2)))
assert counter["rho_p"] > .999999 and counter["rho_u"] < 1e-12

# Unit phasors and equal, independent circular input noise: V has sqrt(3/2)
# noise gain; product and quotient have sqrt(2), to first order.
n = 400000
noise = lambda: 1e-4*(rng.randn(n)+1j*rng.randn(n))/np.sqrt(2)
ni, nu = noise(), noise()
mn, yn, vn = powers(1+ni, 1+nu)
noise_gains = {k: float(rms(x-1)/rms(ni)) for k, x in [("V", vn), ("M", mn), ("Y", yn)]}
assert abs(noise_gains["V"]-np.sqrt(1.5)) < .01
assert max(abs(noise_gains[k]-np.sqrt(2)) for k in ["M", "Y"]) < .01

# Ideal imposed AM, with a common operating angle for all three laws.
A = 1+.1*np.cos(2*np.pi*21*t)
wi = A*carrier
c0 = np.exp(-1j*np.pi/6)
ideal = {}
for law, zi in [("current", c0*carrier), ("admittance", c0*wi), ("product", c0/np.conj(wi))]:
    mi, yi, vi = powers(zi, wi)
    signals = dict(current=zi, product=mi, admittance=yi, voltage_frame=vi)
    defects = {k: float(rms(s[200:]-s[:-200])/rms(s)) for k, s in signals.items()}
    assert defects[law] < 1e-12
    ideal[law] = defects

records = []
for name, start in [("cont_wn200", 6), ("wV_0400", 2), ("e4x_Qmode_wP_200", 2),
                    ("e4x_wV_0300", 1), ("showcase30", 10), ("cont_wn360", 6)]:
    path = DATA/("e3c_"+name+".mat")
    with h5py.File(str(path), "r") as f:
        tr = f["t"][()].ravel()
        I, U = f["IG"][()], f["VM"][()]
        I = I.T if I.shape[0] == 3 else I
        U = U.T if U.shape[0] == 3 else U
    mask = (tr >= start) & (tr < start+1.5)
    tr, I, U = tr[mask], I[mask], U[mask]
    ir, ur = plane(I), plane(U)
    pkr = plane(phase(ir)*phase(ur))
    ci = abs(np.mean(ir*np.exp(-2j*np.pi*50*tr)))/rms(ir)
    cu = abs(np.mean(ur*np.exp(-2j*np.pi*50*tr)))/rms(ur)
    cp = abs(np.mean(pkr*np.exp(2j*np.pi*100*tr)))/rms(pkr)
    records.append(dict(record=name, start_s=start, rho_i_50=float(ci), rho_u_50=float(cu), rho_p_100=float(cp),
                        rho_product=float(ci*cu), voltage_zero_sequence_rms=float(rms(U.sum(axis=1)/np.sqrt(3))),
                        sha256=hashlib.sha256(path.read_bytes()).hexdigest()))

rows = list(csv.DictReader((E8/"E8_B.csv").open()))
figrows = []
for nlaw, law in enumerate(["current", "admittance", "power"]):
    case = "B2 grid-AM conv="+law
    rr = {r["method"]: r for r in rows if r["case"] == case}
    # Preserve the numerical E8 experiment, including its stated background.
    figrows.append(dict(row=nlaw+1, current=float(rr["geo_v5"]["defect"]),
                        quotient=float(rr["adm"]["defect"]), product=float(rr["pow"]["defect"])))
dest = PAPER/"figs/data/fig4_invariants.dat"
with dest.open("w") as f:
    f.write("row current quotient product\n")
    for r in figrows:
        f.write("{row} {current:.12g} {quotient:.12g} {product:.12g}\n".format(**r))

out = dict(max_algebra_errors=errs, common_clock_clean_current_error=float(clean_current_error),
           coherence_nonfactorization=factor, coherence_counterexample=counter,
           noise_gains=noise_gains, ideal_laws=ideal, nominal_clock_records=records,
           figure_data=figrows, figure_source_sha256=hashlib.sha256((E8/"E8_B.csv").read_bytes()).hexdigest())
(HERE/"geometry.json").write_text(json.dumps(out, indent=2)+"\n")
print(json.dumps(out, indent=2))
