"""Independent E8 scoring audit. Frozen inputs are read only.

Run with python3 audit_e8.py. Uses numpy for the record bootstrap.
The stored calibration gates, truth labels and split are retained. Alarm memory
is applied to ALL raw windows before the stored evaluation mask is consulted.
Abstentions stay in denominators. The optional coherence flag is post hoc.
"""
import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
E8 = PAPER / "experiments/e8"
CLASSES = ["STABLE", "MOD", "RESONANCE", "LOSS-OF-SYNC"]
ABST = {"MOD-INDET", "INVALID-CLOCK", "INVALID"}


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def key(r):
    return r["tag"], r["variant"], float(r["win_s"]), float(r["t0_rel"])


def hit(pred, truth):
    return pred == truth or (truth == "MOD" and pred in {"MOD-T", "MOD-N", "MOD-MIXED"})


def metric(rows, field):
    n = Counter(r["truth"] for r in rows)
    h = Counter()
    for r in rows:
        h[r["truth"]] += int(hit(r[field], r["truth"]))
    recall = {c: h[c] / n[c] for c in CLASSES if n[c]}
    return dict(n=len(rows), denominator=dict(n), correct=dict(h), recall=recall,
                BA=float(np.mean(list(recall.values()))),
                abstentions=sum(r[field] in ABST for r in rows))


def paired(a, b, field="class_c", regime=None):
    aa = {key(r): r for r in a if regime is None or r["regime"] == regime}
    bb = {key(r): r for r in b if regime is None or r["regime"] == regime}
    kk = sorted(aa.keys() & bb.keys())
    diff = np.array([int(hit(aa[k][field], aa[k]["truth"])) -
                     int(hit(bb[k][field], bb[k]["truth"])) for k in kk])
    tags, inv = np.unique([k[0] for k in kk], return_inverse=True)
    counts, total = np.bincount(inv), np.bincount(inv, weights=diff)
    picks = np.random.RandomState(20261019).randint(len(tags), size=(20000, len(tags)))
    boot = total[picks].sum(axis=1) / counts[picks].sum(axis=1)
    return dict(n=len(kk), records=len(tags), difference=float(diff.mean()),
                ci95=np.quantile(boot, [.025, .975]).tolist())


raw, scored = read(E8 / "E8_windows.csv"), read(E8 / "E8_scored.csv")
rawmap = {(r["method"], key(r)): r for r in raw}
assert len(rawmap) == len(raw)
rho = {}
for r in raw:
    if r["method"] == "pvec":
        value = float(re.search(r"rho_p=([\d.]+)", r["note"]).group(1))
        # The export has three decimals. A rounded 0.100 is ambiguous.
        assert value != .100, "Need the unrounded coherence to resolve this flag"
        rho[key(r)] = value

groups = defaultdict(list)
for r in raw:
    if r["class"] != "n/a":
        groups[(r["method"], r["tag"], r["variant"], float(r["win_s"]))].append(r)
latched, post_latched = {}, {}
for group in groups.values():
    state, post_state = False, False
    for r in sorted(group, key=lambda x: float(x["t0_rel"])):
        state |= r["class"] == "LOSS-OF-SYNC"
        latched[(r["method"], key(r))] = state
        if r["method"] == "geo_v5":
            post_state |= state or rho[key(r)] < .1
            post_latched[key(r)] = post_state

changes = []
for r in scored:
    rr = rawmap[(r["method"], key(r))]
    assert r["class"] == rr["class"] and r["stat"] == rr["stat"]
    for field in ["class_l", "class_c"]:
        r[field + "_original"] = r[field]
        if latched[(r["method"], key(r))]:
            r[field] = "LOSS-OF-SYNC"
    if r["class_c"] != r["class_c_original"]:
        changes.append({k: r[k] for k in ["tag", "method", "variant", "win_s", "t0_rel", "split", "truth", "class_c_original", "class_c"]})
    r["rho_p_rounded"] = rho[key(r)]
    r["class_posthoc"] = ("LOSS-OF-SYNC" if post_latched[key(r)] else r["class_c"]) if r["method"] == "geo_v5" else ""

with (HERE / "E8_chronological.csv").open("w") as f:
    writer = csv.DictWriter(f, fieldnames=list(scored[0]))
    writer.writeheader()
    writer.writerows(scored)
methods = sorted({r["method"] for r in scored})
test = {m: [r for r in scored if r["method"] == m and r["split"] == "test"] for m in methods}
out = dict(source_sha256={f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in [E8 / "E8_windows.csv", E8 / "E8_scored.csv"]},
           bootstrap=dict(replicates=20000, seed=20261019, unit="record", statistic="paired fraction of correct windows"),
           raw_rows=len(raw), scored_rows=len(scored), changes=changes, methods={})
for m in methods:
    cal = [r for r in scored if r["method"] == m and r["split"] == "cal" and r["truth"] == "STABLE"]
    ramp = [r for r in test[m] if r["truth"] == "STABLE" and "ramp" in r["variant"]]
    out["methods"][m] = {
        "test": {field: metric(test[m], field) for field in ["class_l", "class_c", "class_l_original", "class_c_original"]},
        "calibration_stable": dict(n=len(cal), alarms=sum(r["class_c"] != "STABLE" for r in cal)),
        "stable_ramp": {field: dict(n=len(ramp), alarms=sum(r[field] != "STABLE" for r in ramp),
                                   by_length={str(L): dict(n=sum(float(r["win_s"]) == L for r in ramp),
                                                          alarms=sum(r[field] != "STABLE" and float(r["win_s"]) == L for r in ramp)) for L in [.5, 1., 2.]})
                        for field in ["class_l", "class_c", "class_l_original", "class_c_original"]}}
    if m != "geo_v5":
        out["methods"][m]["paired_geo_minus_method"] = paired(test["geo_v5"], test[m])
        out["methods"][m]["paired_by_regime"] = {r: paired(test["geo_v5"], test[m], regime=r) for r in sorted({x["regime"] for x in test[m]})}

p = test["pvec"]
out["power_flags"] = {
    "LOSS_final": sum(r["truth"] == "LOSS-OF-SYNC" and r["class_c"] == "LOSS-OF-SYNC" for r in p),
    "LOSS_raw_coherence": sum(r["truth"] == "LOSS-OF-SYNC" and rho[key(r)] < .1 for r in p),
    "LOSS_raw_slip_only": sum(r["truth"] == "LOSS-OF-SYNC" and r["class"] == "LOSS-OF-SYNC" and rho[key(r)] >= .1 for r in p),
    "MOD_false_final": sum(r["truth"] == "MOD" and r["class_c"] == "LOSS-OF-SYNC" for r in p),
    "MOD_false_raw": sum(r["truth"] == "MOD" and r["class"] == "LOSS-OF-SYNC" for r in p),
    "MOD_false_coherence": sum(r["truth"] == "MOD" and rho[key(r)] < .1 for r in p)}
out["posthoc"] = metric(test["geo_v5"], "class_posthoc")
out["posthoc"]["changed_nonloss"] = [{k: r[k] for k in ["tag", "variant", "win_s", "t0_rel", "truth", "class_c", "class_posthoc"]}
                                       for r in test["geo_v5"] if r["truth"] != "LOSS-OF-SYNC" and r["class_c"] != r["class_posthoc"]]
out["raw_synchronism_flags"] = {m: sum(float(r["lost"]) for r in scored if r["method"] == m) for m in methods}

# Cross-check the repeated monitor against the independently corrected E6 run.
e6 = read(HERE / "E6_chronological.csv")
e6map = {(r["method"], key(r)): r for r in e6}
for r in scored:
    if r["method"] in {"geo_v5", "geo_v5_vi"}:
        old = e6map[(r["method"], key(r))]
        assert all(r[k] == old[k] for k in ["truth", "split", "class_c", "class_l"])
        assert abs(float(r["stat"]) - float(old["stat"])) < 1e-10
out["E6_repeat_matches"] = True
(HERE / "scores.json").write_text(json.dumps(out, indent=2) + "\n")
for m, result in out["methods"].items():
    a, b = result["test"]["class_l"], result["test"]["class_c"]
    print(m, 'frozen', round(a['BA'], 6), 'calibrated', round(b['BA'], 6),
          'counts', b['correct'], 'abstentions', b['abstentions'],
          'changes', sum(c['method'] == m for c in changes))
print('power flags:', out['power_flags'])
print('post hoc:', out['posthoc'])
print('E6 repeat matches:', out['E6_repeat_matches'])
