"""
generate_scenarios.py  --  creates the 20 FIXED simulation scenarios (run ONCE, then never again)
==========================================================================================
Every scenario = two robots (A = estimator, B = the other one) moving on hand-defined paths,
10 Hz, 120 s (1200 steps). The files contain the TRUE paths and the NOISY measurements
(odometry of both robots + UWB range), generated once with a fixed seed and saved, so every
version of every algorithm sees EXACTLY the same data.

  scenarios/Sxx_<family>_<variant>.csv   one file per scenario
  scenarios/manifest.json                names, noise, distance stats and a SHA-256 of every file
  scenarios/overview.png                 picture of all 20 paths

5 families x 4 variants; the 4 variants of a family use UWB noise 0.10, 0.15, 0.20, 0.25 m.
Odometry noise per step (body frame, unchanged from before): 0.003 m (x), 0.002 m (y), 0.002 rad (yaw).
"""
import csv, hashlib, json, math, os, sys
import numpy as np

DT = 0.1                      # 10 Hz
T_TOTAL = 120.0
N = int(round(T_TOTAL / DT))  # 1200 steps
SIG_ODO = (0.003, 0.002, 0.002)
NOISE_LEVELS = [0.10, 0.15, 0.20, 0.25]
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "scenarios")


# ---------------- path building blocks: a schedule is a list of (duration_s, v_mps, w_radps) ----------------
def straight(d, v=0.3): return [(d, v, 0.0)]
def stop(d): return [(d, 0.0, 0.0)]
def turn(angle, rate=0.5):                     # turn on the spot by `angle` rad
    n = max(1, round(abs(angle) / rate / DT)); w = angle / (n * DT)
    return [(n * DT, 0.0, w)]
def arc(d, v, w): return [(d, v, w)]
def circle(v, R, s): return [(T_TOTAL * 2, v, s * v / R)]          # s=+1 counter-clockwise, -1 clockwise
def eight(v, R, s=+1, phase=0.0):
    lap = 2 * math.pi * R / v
    segs = [((1 - phase) * lap, v, s * v / R)]
    for k in range(1, 20): segs.append((lap, v, (-1) ** k * s * v / R))
    return segs
def rectangle(L1, L2, v=0.3, s=+1):
    seg = []
    for _ in range(40): seg += straight(L1 / v, v) + turn(s * math.pi / 2) + straight(L2 / v, v) + turn(s * math.pi / 2)
    return seg
def sine_w(W, P, v=0.3, phase=0.0):
    t = np.arange(0, T_TOTAL * 2, DT)
    return [(DT, v, W * math.sin(2 * math.pi * (tt / P + phase))) for tt in t]
def zigzag(v=0.3, w=0.1, d=15.0, first=+1):
    seg = []
    for k in range(40): seg += arc(d, v, first * (-1) ** k * w)
    return seg

def to_arrays(schedule):
    v, w = [], []
    for d, vv, ww in schedule:
        n = max(1, int(round(d / DT)))
        v += [vv] * n; w += [ww] * n
    v = (v + [0.0] * N)[:max(len(v), N)]; w = (w + [0.0] * N)[:max(len(w), N)]
    return np.array(v, float), np.array(w, float)

def with_stops(v, w, stops):
    """robot pauses during the (t0,t1) intervals; the path resumes where it stopped."""
    ov, ow, k = [], [], 0
    for i in range(N):
        t = i * DT
        if any(a <= t < b for a, b in stops): ov.append(0.0); ow.append(0.0)
        else: ov.append(v[k]); ow.append(w[k]); k += 1
    return np.array(ov), np.array(ow)

def simulate(start, v, w):
    x, y, th = start; P = [(x, y, th)]
    for i in range(N):
        x += math.cos(th) * v[i] * DT; y += math.sin(th) * v[i] * DT; th += w[i] * DT     # translate in old frame, then rotate
        P.append((x, y, th))
    inc = np.stack([v[:N] * DT, np.zeros(N), w[:N] * DT], 1)                              # true body-frame increments
    return np.array(P), inc

def on_circle(C, R, phi, s):
    """pose on a circle: centre C, radius R, polar angle phi, travelling ccw (s=+1) or cw (s=-1)"""
    return (C[0] + R * math.cos(phi), C[1] + R * math.sin(phi), phi + s * math.pi / 2)

def rob(start, sched, stops=None):
    v, w = to_arrays(sched)
    if stops: v, w = with_stops(v, w, stops)
    return start, v[:N], w[:N]


# ---------------- the 20 scenarios ----------------
D = math.radians
S = []   # (family, variant, A, B)
# F1 circles (variant a is the example from the project discussion: centres (2,2) and (8,0), radii 4 and 8, opposite directions)
S.append(("circles", "opposite",   rob(on_circle((2, 2), 4, D(200), +1), circle(0.30, 4, +1)), rob(on_circle((8, 0), 8, D(150), -1), circle(0.30, 8, -1))))
S.append(("circles", "same_dir",   rob(on_circle((0, 0), 3, D(0), +1),   circle(0.25, 3, +1)), rob(on_circle((6, 2), 5, D(200), +1), circle(0.30, 5, +1))))
S.append(("circles", "speeds",     rob(on_circle((2, 2), 4, D(200), +1), circle(0.30, 4, +1)), rob(on_circle((8, 0), 8, D(150), +1), circle(0.20, 8, +1))))
S.append(("circles", "concentric", rob(on_circle((0, 0), 6, D(0), -1),   circle(0.30, 6, -1)), rob(on_circle((0, 0), 3, D(120), +1), circle(0.25, 3, +1))))
# F2 figure-eights
S.append(("eights", "e3_e4",   rob((0, 0, 0.0), eight(0.30, 3)),            rob((6, 5, math.pi / 2), eight(0.30, 4, +1, 0.7))))
S.append(("eights", "mirror",  rob((0, 0, 0.0), eight(0.30, 3, +1)),        rob((5, -4, math.pi), eight(0.30, 3, -1, 0.5))))
S.append(("eights", "e4_e25",  rob((0, 0, 0.0), eight(0.30, 4)),            rob((-5, 4, 0.0), eight(0.25, 2.5, +1, 0.2))))
S.append(("eights", "e25_e5",  rob((0, 0, 0.0), eight(0.30, 2.5, -1)),      rob((7, 0, math.pi / 2), eight(0.30, 5, +1, 0.7))))
# F3 straight lines and turns (includes the paper's degenerate cases)
S.append(("lines", "crossing_uturn", rob((0, 0, 0.0), straight(55) + turn(math.pi) + straight(T_TOTAL)), rob((11, -6, math.pi / 2), straight(55) + turn(math.pi) + straight(T_TOTAL))))
S.append(("lines", "parallel",  rob((0, 0, 0.0), straight(T_TOTAL)),         rob((0, 3, 0.0), straight(T_TOTAL))))
S.append(("lines", "headon_turn", rob((-12, 0, 0.0), straight(40) + turn(math.pi / 2) + straight(T_TOTAL)), rob((12, 2, math.pi), straight(40) + turn(-math.pi / 2) + straight(T_TOTAL))))
S.append(("lines", "L_shapes",  rob((0, 0, 0.0), straight(25) + turn(math.pi / 2) + straight(25) + turn(-math.pi / 2) + straight(25) + turn(math.pi / 2) + straight(T_TOTAL)),
                                  rob((9, 6, -math.pi / 2), straight(25) + turn(math.pi / 2) + straight(25) + turn(math.pi / 2) + straight(25) + turn(-math.pi / 2) + straight(T_TOTAL))))
# F4 stop-and-go
S.append(("stopgo", "B_pauses",  rob(on_circle((2, 2), 4, D(200), +1), circle(0.30, 4, +1)), rob(on_circle((8, 0), 8, D(150), -1), circle(0.30, 8, -1), [(30, 50), (80, 100)])))
S.append(("stopgo", "A_pauses_8", rob((0, 0, 0.0), eight(0.30, 3), [(20, 40), (70, 90)]),     rob((6, 3, math.pi / 2), eight(0.30, 4, +1, 0.3))))
S.append(("stopgo", "alternate", rob(on_circle((0, 0), 6, D(0), -1), circle(0.30, 6, -1), [(20, 40), (80, 100)]), rob(on_circle((0, 0), 3, D(120), +1), circle(0.25, 3, +1), [(50, 70)])))
S.append(("stopgo", "A_long_stop", rob(on_circle((0, 0), 3, D(0), +1), circle(0.25, 3, +1), [(30, 90)]), rob(on_circle((0, 0), 5, D(150), -1), circle(0.30, 5, -1))))
# F5 patrols
S.append(("patrol", "rect_rect_opp", rob((0, 0, 0.0), rectangle(8, 6, 0.3, +1)),     rob((4, 4, math.pi), rectangle(10, 4, 0.3, -1))))
S.append(("patrol", "S_rect",     rob((0, 0, 0.0), sine_w(0.15, 40)),                rob((5, 4, 0.0), rectangle(8, 6, 0.3, +1))))
S.append(("patrol", "rect_same",  rob((0, 0, 0.0), rectangle(8, 6, 0.3, +1)),        rob((3, 3, 0.0), rectangle(10, 5, 0.25, +1))))
S.append(("patrol", "zigzag_S",   rob((0, 0, 0.0), zigzag()),                        rob((6, 3, 0.0), sine_w(0.15, 40, 0.3, 0.25))))
FAMILY_SHORT = {"circles": "F1", "eights": "F2", "lines": "F3", "stopgo": "F4", "patrol": "F5"}


def build_all():
    scen = []
    for idx, (fam, var, A, B) in enumerate(S):
        sigma_u = NOISE_LEVELS[idx % 4]
        rng = np.random.default_rng(20260101 + idx)                  # fixed seed per scenario (never changes)
        PA, incA = simulate(*A[:1], A[1], A[2]); PB, incB = simulate(*B[:1], B[1], B[2])
        odoA = incA + rng.normal(0, 1, incA.shape) * np.array(SIG_ODO)
        odoB = incB + rng.normal(0, 1, incB.shape) * np.array(SIG_ODO)
        dist = np.hypot(PB[1:, 0] - PA[1:, 0], PB[1:, 1] - PA[1:, 1])
        uwb = dist + rng.normal(0, sigma_u, N)
        name = f"S{idx + 1:02d}_{FAMILY_SHORT[fam]}_{fam}_{var}"
        scen.append(dict(name=name, family=fam, variant=var, sigma_uwb=sigma_u, PA=PA, PB=PB, odoA=odoA, odoB=odoB, uwb=uwb, dist=dist))
    return scen


def write(scen):
    os.makedirs(OUT, exist_ok=True)
    man = []
    for s in scen:
        p = os.path.join(OUT, s["name"] + ".csv")
        with open(p, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["step", "t", "A_x", "A_y", "A_yaw", "B_x", "B_y", "B_yaw",
                        "odoA_dx", "odoA_dy", "odoA_dth", "odoB_dx", "odoB_dy", "odoB_dth", "uwb_true", "uwb_meas"])
            for i in range(N):
                w.writerow([i + 1, f"{(i + 1) * DT:.1f}"] + [f"{x:.6f}" for x in (*s["PA"][i + 1], *s["PB"][i + 1], *s["odoA"][i], *s["odoB"][i], s["dist"][i], s["uwb"][i])])
        h = hashlib.sha256(open(p, "rb").read()).hexdigest()
        man.append(dict(file=s["name"] + ".csv", name=s["name"], family=s["family"], variant=s["variant"], sigma_uwb=s["sigma_uwb"],
                        sigma_odo=list(SIG_ODO), dt=DT, steps=N, start_dist=round(float(s["dist"][0]), 2),
                        min_dist=round(float(s["dist"].min()), 2), max_dist=round(float(s["dist"].max()), 2),
                        mean_dist=round(float(s["dist"].mean()), 2), sha256=h))
    json.dump(dict(dt=DT, steps=N, scenarios=man), open(os.path.join(OUT, "manifest.json"), "w"), indent=1)
    return man


def overview(scen):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(4, 5, figsize=(22, 16))
    for k, s in enumerate(scen):
        a = ax[k % 4, k // 4]
        a.plot(s["PA"][:, 0], s["PA"][:, 1], color="#1565c0", lw=1.5, label="A (estimator)")
        a.plot(s["PB"][:, 0], s["PB"][:, 1], color="#ef6c00", lw=1.5, label="B")
        a.plot(*s["PA"][0, :2], "o", color="#1565c0"); a.plot(*s["PB"][0, :2], "o", color="#ef6c00")
        a.plot(*s["PA"][-1, :2], "s", color="#1565c0"); a.plot(*s["PB"][-1, :2], "s", color="#ef6c00")
        a.set_aspect("equal", adjustable="datalim"); a.grid(alpha=0.3)
        a.set_title(f"{s['name']}\nUWB {s['sigma_uwb']:.2f} m | dist {s['dist'].min():.1f}-{s['dist'].max():.1f} m", fontsize=9)
    ax[0, 0].legend(fontsize=8)
    fig.suptitle("The 20 fixed scenarios (dot = start, square = end). Columns = families F1..F5, rows = variants", fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.97]); fig.savefig(os.path.join(OUT, "overview.png"), dpi=90)


if __name__ == "__main__":
    scen = build_all()
    for s in scen:
        d = s["dist"]
        flag = "" if (d.min() >= 1.0 and d.max() <= 30) else "   <-- CHECK DISTANCE"
        print(f"{s['name']:34s} sigma_uwb {s['sigma_uwb']:.2f} | start {d[0]:5.1f} m | min {d.min():5.1f} | max {d.max():5.1f} | mean {d.mean():5.1f}{flag}")
    if "--write" in sys.argv:
        man = write(scen); overview(scen); print("written", len(man), "scenarios to", OUT)
