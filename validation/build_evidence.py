"""Regenerate the numerical evidence of the campaign scoring with the
chronological latch, of the exact polarization bound and of the area estimator.

Requires numpy, scipy, h5py and matplotlib. Run from any directory:
  python3 validation/build_evidence.py
The monitor and the original scores are read only. Check figures are written
to validation/check_figures/.
"""
import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

import h5py
import numpy as np
from scipy.signal import detrend, firwin, lfilter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Ellipse

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
parser = argparse.ArgumentParser()
parser.add_argument("--data-root", type=Path, default=ROOT/"records")
parser.add_argument("--campaign-root", type=Path, default=ROOT/"experiments"/"e6")
args = parser.parse_args()
FIGS = HERE / "check_figures"
FIGS.mkdir(exist_ok=True)
OUT = {"definitions": {
    "area_amplitude": "R_n = mean_phase(b_n^2)^(1/4)",
    "area_log_residual": "rms(log(R_n) - fitted straight line)",
    "area_timestamp": "mean time of d_n, with b_n = d_n wedge d_(n+1)",
    "recurrence_fit": "pooled area least squares, all phases, no area mask",
    "claim": "Exploratory output-mode estimates; no independent plant eigenvalue truth."}}
CLASSES = ["STABLE", "MOD", "RESONANCE", "LOSS-OF-SYNC"]
ABST = {"MOD-INDET", "INVALID-CLOCK", "INVALID"}
BLUE, ORANGE, GREEN = "#176b92", "#be5a25", "#2b8062"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8,
    "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "lines.linewidth": 1.2, "pdf.fonttype": 42, "svg.fonttype": "none"})


def savefig(fig, name):
    fig.savefig(FIGS / (name + ".pdf"), bbox_inches="tight", pad_inches=.035)
    fig.savefig(FIGS / (name + ".png"), dpi=170, bbox_inches="tight", pad_inches=.035)
    plt.close(fig)


def hashfile(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def wedge(a, b):
    return a[..., 0]*b[..., 1] - a[..., 1]*b[..., 0]


def fit(t, v):
    p = np.polyfit(t, np.log(v), 1)
    e = np.log(v)-np.polyval(p, t)
    return {"sigma": float(p[0]), "log_residual_rms": float(np.sqrt(np.mean(e*e)))}, e


def load_current(name):
    path = args.data_root / name
    with h5py.File(str(path), "r") as f:
        t = f["t"][()].ravel()
        abc = f["IG"][()]
        if abc.shape[0] != 3:
            abc = abc.T
        xy = (np.sqrt(2/3)*np.array([[1, -.5, -.5], [0, np.sqrt(3)/2, -np.sqrt(3)/2]]) @ abc).T
    OUT.setdefault("raw_sha256", {})[name] = hashfile(path)
    fs = 1/np.median(np.diff(t))
    assert abs(fs-10000) < .001
    xy = lfilter(firwin(81, 1500, fs=fs), [1.], xy, axis=0)[80:]
    return t[40:-40], xy


def cycle_data(t, xy, start):
    j = np.argmin(abs(t-start))
    n = (len(t)-j)//200
    cycles = xy[j:j+200*n].reshape(n, 200, 2)
    tc = t[j:j+200*n].reshape(n, 200).mean(axis=1)
    d = np.diff(cycles, axis=0)
    b = wedge(d[:-1], d[1:])
    return tc, d, b


def area_result(tc, d, b, lo, hi):
    # Anchor all quantities to the first chord in each pair/triple.
    ta, td = tc[1:-1], tc[1:]
    ma = (ta >= lo) & (ta < hi)
    mn = (td >= lo) & (td < hi)
    R = np.mean(b*b, axis=1)**.25
    N = np.sqrt(np.mean(np.sum(d*d, axis=2), axis=1))
    af, ae = fit(ta[ma], R[ma])
    nf, ne = fit(td[mn], N[mn])
    m = (tc[1:-2] >= lo) & (tc[1:-2] < hi)
    b0, b1 = b[:-1][m], b[1:][m]
    c = wedge(d[:-2], d[2:])[m]
    den = np.sum(b0*b0)
    det = np.sum(b0*b1)/den
    tr = np.sum(b0*c)/den
    res = d[2:][m]-tr*d[1:-1][m]+det*d[:-2][m]
    discriminant = tr*tr-4*det
    fa = float(np.arccos(tr/(2*np.sqrt(det)))/(2*np.pi*.02)) if det>0 and discriminant<0 else None
    result = {"interval_s": [lo, hi], "cycles": int(ma.sum()),
        "area": af, "norm": nf, "determinant": float(det), "trace": float(tr),
        "sigma_determinant": float(np.log(det)/.04) if det>0 else None,
        "frequency_aliases_hz": [fa, 50-fa] if fa is not None else None,
        "recurrence_residual": float(np.linalg.norm(res)/np.linalg.norm(d[2:][m])),
        "discriminant": float(discriminant)}
    return result, (ta[ma], R[ma], ae, td[mn], N[mn], ne)


def metric(rows):
    den = Counter(r["truth"] for r in rows)
    num = Counter()
    for r in rows:
        num[r["truth"]] += hit(r["class_c"], r["truth"])
    rec = {k: num[k]/den[k] if den[k] else None for k in CLASSES}
    return {"n": len(rows), "denominator": dict(den), "correct": dict(num),
        "recall": rec, "balanced_accuracy": float(np.mean([x for x in rec.values() if x is not None])),
        "abstentions": sum(r["class_c"] in ABST for r in rows)}


def hit(p, t):
    return p == t or (t == "MOD" and p in {"MOD-T", "MOD-N", "MOD-MIXED"})


def key(r):
    return (r["tag"], r["variant"], float(r["win_s"]), float(r["t0_rel"]))


def paired(a, b):
    ka = {key(r): r for r in a}; kb = {key(r): r for r in b}
    kk = sorted(ka.keys() & kb.keys())
    diff = np.array([int(hit(ka[k]["class_c"], ka[k]["truth"]))-int(hit(kb[k]["class_c"], kb[k]["truth"])) for k in kk])
    tags, inv = np.unique([k[0] for k in kk], return_inverse=True)
    counts = np.bincount(inv); total = np.bincount(inv, weights=diff)
    picks = np.random.RandomState(20261019).randint(0, len(tags), (20000, len(tags)))
    boot = total[picks].sum(axis=1)/counts[picks].sum(axis=1)
    return {"n": len(kk), "records": len(tags), "difference": float(diff.mean()),
        "ci95": np.quantile(boot, [.025, .975]).tolist(), "replicates": 20000, "seed": 20261019}


# Correct the evaluation chronology without changing features or calibrated gates.
rawpath, scorepath = args.campaign_root/"E6_windows.csv", args.campaign_root/"E6_scored.csv"
raw = list(csv.DictReader(rawpath.open()))
rows = list(csv.DictReader(scorepath.open()))
groups = defaultdict(list)
for r in raw:
    if r["class"] != "n/a":
        groups[(r["tag"], r["variant"], r["method"], r["win_s"])].append(r)
latched = {}
for rr in groups.values():
    state = False
    for r in sorted(rr, key=lambda x: float(x["t0_rel"])):
        state = state or r["class"] == "LOSS-OF-SYNC"
        latched[(r["method"], key(r))] = state
changes = []
for r in rows:
    old = r["class_c"]
    r["class_c_original"] = r["class_c"]
    r["class_l_original"] = r["class_l"]
    if latched.get((r["method"], key(r)), False):
        r["class_c"] = "LOSS-OF-SYNC"
        r["class_l"] = "LOSS-OF-SYNC"
    if old != r["class_c"]:
        changes.append({"method": r["method"], "key": key(r), "split": r["split"], "truth": r["truth"], "old": old, "new": r["class_c"]})
with (HERE/"E6_chronological.csv").open("w") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
methods = sorted({r["method"] for r in rows})
test = {m: [r for r in rows if r["method"] == m and r["split"] == "test"] for m in methods}
scores = {}
for m in methods:
    cal = [r for r in rows if r["method"] == m and r["split"] == "cal" and r["truth"] == "STABLE"]
    scores[m] = {"test": metric(test[m]), "calibration_stable_n": len(cal),
        "calibration_alarms": sum(r["class_c"] != "STABLE" for r in cal)}
OUT["campaign"] = {"source_sha256": {p.name: hashfile(p) for p in [rawpath, scorepath]},
    "methods": scores, "changed_predictions": changes,
    "paired_geo_tf": paired(test["geo_v5"], test["tf_ls"]),
    "paired_shared_classes": paired([r for r in test["geo_v5"] if r["truth"] != "LOSS-OF-SYNC"], test["tf_ls"])}

# Exact polar bound, including explicit sharp examples rather than relying on search.
rng = np.random.RandomState(20261019)
bound = []
for eta in [.01, .1, .2, .3, .6, .9]:
    A = rng.uniform(.2, 2, 100000); B = A+rng.uniform(.002, 2, A.shape)
    h = eta*A*np.exp(1j*rng.uniform(-np.pi, np.pi, A.shape))
    wrong_am = 1-(abs(B+h)-abs(A+h))**2/(B-A)**2
    p = rng.uniform(-np.pi, np.pi, A.shape)
    q = p+rng.uniform(.001, 2*np.pi-.001, A.shape)
    x, y = A*np.exp(1j*p)+h, A*np.exp(1j*q)+h
    wrong_pm = (abs(x)-abs(y))**2/abs(x-y)**2
    assert np.max(wrong_am) <= eta**2+1e-9 and np.max(wrong_pm) <= eta**2+1e-9
    # PM: antipodal endpoints parallel to h. AM: endpoint separation -> 0.
    hm = complex(-eta*eta, eta*np.sqrt(1-eta*eta))
    eps = 1e-5
    sharp_am = 1-((abs(1+eps+hm)-abs(1+hm))/eps)**2
    bound.append({"eta": eta, "pairs_per_type": len(A), "max_am": float(max(wrong_am)),
        "max_pm": float(max(wrong_pm)), "sharp_am_small_step": float(sharp_am), "sharp_pm": eta**2})
OUT["polar_checks"] = bound

# Verify the exact determinant/trace identities and their coordinate invariance.
modal_checks = []
for sigma in [-2.3, 0., 2.3]:
    for ellipticity in [1., .28, .05]:
        Q = np.array([[1., -.2], [.1, 1.]]) @ np.diag([1., ellipticity])
        theta = 2*np.pi*21*.02
        rotation = np.array([[np.cos(theta), -np.sin(theta)],
                             [np.sin(theta), np.cos(theta)]])
        M = np.exp(sigma*.02)*rotation
        y = np.empty((60, 2)); v = np.array([.4, -.3])
        for n in range(60):
            y[n] = Q @ v + np.array([3.7, -1.3])
            v = M @ v
        dd = np.diff(y, axis=0)
        b0 = wedge(dd[:-2], dd[1:-1]); b1 = wedge(dd[1:-1], dd[2:])
        cc = wedge(dd[:-2], dd[2:])
        det, trace = b1/b0, cc/b0
        err_sigma = float(np.max(abs(np.log(det)/.04-sigma)))
        err_trace = float(np.max(abs(trace-np.trace(M))))
        map2 = np.array([[2., 1.1], [-.4, .7]])
        transformed = dd @ map2.T
        det2 = wedge(transformed[1:-1], transformed[2:])/wedge(transformed[:-2], transformed[1:-1])
        err_invariance = float(np.max(abs(det2-det)))
        assert max(err_sigma, err_trace, err_invariance) < 1e-8
        modal_checks.append({"sigma":sigma, "ellipticity":ellipticity,
            "max_sigma_error":err_sigma, "max_trace_error":err_trace,
            "max_coordinate_change":err_invariance})
OUT["exact_modal_checks"] = modal_checks

tg, xg = load_current("e3c_e4x_wV_0250.mat")
tc, d, b = cycle_data(tg, xg, .6)
intervals = [(1.5, 2.5), (2, 3), (2.5, 3.5), (3, 4), (5, 5.8)]
OUT["growing_record"] = [area_result(tc, d, b, lo, hi)[0] for lo, hi in intervals]
ts, xs = load_current("e3c_showcase30.mat")
tcs, ds, bs = cycle_data(ts, xs, 9.5)
OUT["sustained_fixed_period"] = area_result(tcs, ds, bs, 10, 12)[0]

# Figure 1: endpoints; controlled AM/PM; the simulated sustained orbit.
fig, ax = plt.subplots(1, 3, figsize=(7.15, 2.1), constrained_layout=True)
a, bb = np.array([.92, .12]), np.array([.65, .74])
ax[0].add_patch(Polygon([[0, 0], a, bb], facecolor=BLUE, alpha=.12))
for v, c, lab in [(a, "#555555", r"$\mathbf{i}(t-T)$"), (bb, BLUE, r"$\mathbf{i}(t)$")]:
    ax[0].annotate("", v, (0, 0), arrowprops={"arrowstyle": "->", "color": c})
    ax[0].text(v[0]-.03, v[1]+(.07 if c==BLUE else -.22), lab, ha="center")
ax[0].annotate("", bb, a, arrowprops={"arrowstyle": "->", "color": ORANGE})
ax[0].text(.91, .48, r"$\mathbf{d}_T$", color=ORANGE)
ax[0].text(.33, .24, r"$\frac{1}{2}|\mathbf{a}\wedge\mathbf{b}|$", fontsize=8)
ax[0].set(xlim=(-.05, 1.17), ylim=(-.24, 1.02), xlabel=r"$i_1$", ylabel=r"$i_2$")
ax[0].set_aspect("equal"); ax[0].set_title("(a) A stretch, a turn and a chord")
time = np.arange(30000)/10000
h = .05*np.exp(-5j*2*np.pi*50*time)+.03*np.exp(7j*2*np.pi*50*time)+.02*np.exp(-1j*2*np.pi*50*time)
for typ, col in [("AM", ORANGE), ("PM", BLUE)]:
    env = 1+.28*np.cos(2*np.pi*21*time) if typ=="AM" else np.exp(1j*.28*np.cos(2*np.pi*21*time))
    z = env*np.exp(1j*2*np.pi*50*time)+h
    s = z[200:]/z[:-200]
    pts = detrend(np.stack([np.log(abs(s)), np.angle(s)], axis=1), axis=0)
    ax[1].plot(pts[::12, 0], pts[::12, 1], ".", ms=.7, color=col, alpha=.6, label=typ)
ax[1].legend(loc="upper right", markerscale=5)
ax[1].set(xlabel=r"$\ln |S_T|$", ylabel=r"$\arg S_T$ (rad)", xlim=(-.7,.7), ylim=(-.7,.7))
ax[1].set_aspect("equal"); ax[1].set_title("(b) Distorted pure modulations")
z = xs[:, 0]+1j*xs[:, 1]
m = (ts[200:] >= 10) & (ts[200:] < 11.5)
s = (z[200:]/z[:-200])[m]
pts = detrend(np.stack([np.log(abs(s)), np.angle(s)], axis=1), axis=0)
v, Q = np.linalg.eigh(np.cov(pts.T)); eps = np.sqrt(v[0]/v[1]); psi = np.degrees(np.arctan2(abs(Q[1,1]),abs(Q[0,1])))
ax[2].plot(pts[::5,0], pts[::5,1], ".", color=BLUE, ms=.65, alpha=.45)
ax[2].add_patch(Ellipse((0,0),4*np.sqrt(v[1]),4*np.sqrt(v[0]),angle=np.degrees(np.arctan2(Q[1,1],Q[0,1])),fill=False,edgecolor="black",lw=.9))
ax[2].set(xlabel=r"$\ln |S_T|$", ylabel=r"$\arg S_T$ (rad)")
ax[2].set_aspect("equal",adjustable="datalim"); ax[2].set_title("(c) Sustained converter oscillation")
OUT["sustained_ellipse"] = {"epsilon": float(eps), "psi_degrees": float(psi)}
savefig(fig,"geometry")

# Return scan: all delays use the same finite overlap convention.
def returns(z):
    shifts = np.arange(250, 1201)
    residual, angle = [], []
    for k in shifts:
        a, c = z[:-k], z[k:]
        A = np.vdot(a, c)
        E = np.vdot(a,a).real
        residual.append(np.sqrt(max(0.,(E+np.vdot(c,c).real-2*abs(A))/E)))
        angle.append(np.degrees(np.angle(A)))
    return shifts/10., np.array(residual), np.array(angle)

mask = (ts>=10)&(ts<11.5)
zr = z[mask]; tr = ts[mask]
zdis = zr + .05*np.sqrt(np.mean(abs(zr)**2))*np.exp(-5j*2*np.pi*50*tr)+.03*np.sqrt(np.mean(abs(zr)**2))*np.exp(7j*2*np.pi*50*tr)
dr = zdis[200:]-zdis[:-200]
fig, ax = plt.subplots(1,2,figsize=(7.15,2.15),constrained_layout=True)
ret = {}
for name, zz, col, style in [("Current",zr,BLUE,"-"),("Added periodic distortion",zdis,ORANGE,"--"),("Chord of distorted current",dr,GREEN,"-")]:
    delay, r, ang = returns(zz)
    ax[0].plot(delay,r,color=col,ls=style,label=name)
    near=(delay>43)&(delay<52); idx=np.flatnonzero(near)[np.argmin(r[near])]
    ret[name]={"delay_ms":float(delay[idx]),"residual":float(r[idx]),"angle_degrees":float(ang[idx])}
    if name=="Current":
        ax[1].plot(delay,ang,color=BLUE)
        ax[1].plot(delay[idx],ang[idx],"o",color=ORANGE,ms=4)
        ax[1].annotate("%.1f ms, %.1f°"%(delay[idx],ang[idx]),(delay[idx],ang[idx]),(40.8,-130),arrowprops={"arrowstyle":"-","color":".4"},fontsize=7)
ax[0].set(xlim=(40,55),ylim=(0,.28),xlabel="Delay (ms)",ylabel="Relative return residual")
ax[0].legend(loc="upper right"); ax[0].set_title("(a) A return retained after differencing")
ax[1].set(xlim=(40,55),ylim=(-180,180),xlabel="Delay (ms)",ylabel="Optimal rotation (degrees)")
ax[1].set_title("(b) Rotation associated with the return")
OUT["relative_returns"]=ret
savefig(fig,"returns")

# Figure 3: the oriented-area construction and the observed growth.
fig, ax = plt.subplots(1,3,figsize=(7.15,2.2),constrained_layout=True)
ang=np.arange(3)*1.0+.15
v=np.stack([np.cos(ang),.42*np.sin(ang)],axis=1)*np.exp(.07*np.arange(3))[:,None]
for j,col in [(0,BLUE),(1,ORANGE)]:
    ax[0].add_patch(Polygon([[0,0],v[j],v[j]+v[j+1],v[j+1]],facecolor=col,edgecolor=col,alpha=.17,lw=.7))
for j in range(3):
    ax[0].annotate("",v[j],(0,0),arrowprops={"arrowstyle":"->","color":".25"})
    ax[0].text(v[j,0],v[j,1]+.065,r"$\mathbf{d}_{n%s}$"%(["","+1","+2"][j]),ha="center",fontsize=7)
ax[0].set(xlim=(-.9,1.7),ylim=(-.1,1.03),xlabel="component 1",ylabel="component 2")
ax[0].set_aspect("equal",adjustable="datalim");ax[0].set_title("(a) Consecutive oriented areas")
res, dat = area_result(tc,d,b,1.5,2.5)
ta,R,ea,tn,N,en=dat
for tt, val, col, lab in [(ta,R,BLUE,"Area amplitude"),(tn,N,ORANGE,"Chord norm")]:
    ax[1].semilogy(tt,val/val[0],color=col,label=lab)
ax[1].set(xlabel="Time (s)",ylabel="Amplitude / initial value")
ax[1].set_title("(b) Growing converter oscillation");ax[1].legend()
ax[2].plot(tn,en,color=ORANGE,label="Chord norm")
ax[2].plot(ta,ea,color=BLUE,label="Area amplitude")
ax[2].set(xlabel="Time (s)",ylabel="Log-amplitude fit residual")
ax[2].set_title("(c) Elliptic ripple removed");ax[2].legend()
savefig(fig,"area_growth")

# Supplement: sharp envelope, and noise sensitivity in a fully specified model.
fig,ax=plt.subplots(figsize=(3.4,2.3),constrained_layout=True)
ee=np.linspace(0,.99,300)
ax.fill_between(ee,1-2*ee**2,1,color=BLUE,alpha=.15,label="Allowed PM polarization")
ax.fill_between(ee,-1,-1+2*ee**2,color=ORANGE,alpha=.15,label="Allowed AM polarization")
ax.axhline(0,color=".5",lw=.6);ax.axvline(1/np.sqrt(2),color=".4",lw=.8,ls=":")
ax.plot(ee,1-2*ee**2,color=BLUE);ax.plot(ee,-1+2*ee**2,color=ORANGE)
ax.set(xlabel=r"Peak distortion / minimum unperturbed radius, $\eta$",ylabel=r"$\Pi_{\rm chord}$",xlim=(0,1),ylim=(-1.03,1.03))
ax.legend(loc="center left",fontsize=6)
savefig(fig,"bound")
noise=[]
tt=np.arange(30001)/10000
for snr in [80,50,40]:
    estimates=[]
    for seed in range(30):
        rr=np.random.RandomState(seed)
        mod=.002*np.exp(2.3*tt)*(np.cos(2*np.pi*28*tt)+1j*.28*np.sin(2*np.pi*28*tt))
        zz=np.exp(1j*2*np.pi*50*tt)*(1+mod)+.05*np.exp(-5j*2*np.pi*50*tt)+.03*np.exp(7j*2*np.pi*50*tt)
        zz+=10**(-snr/20)*(rr.randn(len(tt))+1j*rr.randn(len(tt)))/np.sqrt(2)
        zf=lfilter(firwin(81,1500,fs=10000),[1.],zz)[80:]
        tx=tt[40:-40]; xx=np.stack([zf.real,zf.imag],axis=1)
        cdx=cycle_data(tx,xx,.6)
        nr,_=area_result(*cdx,1.,2.5)
        estimates.append([nr["area"]["sigma"],nr["norm"]["sigma"]])
    est=np.array(estimates)
    noise.append({"noise_db_below_unit_carrier":snr,"runs":30,
        "area_mean":float(est[:,0].mean()),"area_rmse":float(np.sqrt(np.mean((est[:,0]-2.3)**2))),
        "norm_mean":float(est[:,1].mean()),"norm_rmse":float(np.sqrt(np.mean((est[:,1]-2.3)**2)))})
OUT["noise_synthetic"]=noise
(HERE/"results.json").write_text(json.dumps(OUT,indent=2)+"\n")
for k in ["growing_record","sustained_fixed_period","sustained_ellipse","relative_returns","noise_synthetic"]:
    print(k,json.dumps(OUT[k]))
print("campaign",json.dumps({m:scores[m] for m in ["geo_v5","geo_v5_vi","tf_ls"]}))
print("paired",json.dumps(OUT["campaign"]["paired_geo_tf"]))
print("Evidence written to", HERE)
