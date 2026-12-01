"""
experiment.py -- runs ONE estimator (A, B or C) on the 20 fixed scenarios and writes everything into <folder>/results:
    per_step/Sxx_*.csv          every time step (truth, estimate, errors, particles alive, FIM columns)
    per_scenario_summary.csv    one row per scenario (all metrics)
    overall_summary.csv         the averages over the 20 scenarios
    summary.txt                 the written statements: one per scenario + overall + other data
    figures/Sxx_*.png           4-panel picture for every scenario
    figures/overall_dashboard.png  and  figures/overall_errors.png

Definitions used in all texts
  error        = distance between the true and the estimated position of robot B in robot A's frame [m]
  steady       = after the first 20 s (the filter needs some seconds to settle)
  accuracy X   = share of the time steps in which the error is below X  (10 cm, 50 cm, 1 m)
  verdict      = GOOD if the steady median error <= 0.30 m, FAIR if <= 1.00 m, POOR if larger
  AMBIGUOUS    = scenarios S09 (straight lines) and S10 (parallel motion): the paper shows that the pose cannot be
                 determined there (flip / parallel ambiguity), so a large error is expected for ANY method
"""
import hashlib, json, os, sys, time
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SC = os.path.join(ROOT, "scenarios")
sys.path.insert(0, HERE)
import upf_core as U

STEADY_FROM = 20.0
LIMITS = (0.10, 0.50, 1.00)
GOOD, FAIR = 0.30, 1.00
AMBIGUOUS = ("crossing_uturn", "parallel")
# Teensy 4.1 estimate: measured 2098 us per step for the 256-particle filter (fast trig), FIM monitor +117 us
TEENSY_US_PER_PARTICLE = 2098.0 / 256.0
TEENSY_FIM_US = 117.0
TEENSY_PERIOD_US = 100000.0       # 10 Hz

DESCRIPTION = {
    "A": ("A - ALL 256 PARTICLES", "256 particles from the first to the last second. Nothing is eliminated."),
    "B": ("B - ELIMINATION BY WEIGHT", "256 particles at the start. After 5 s, every particle whose score (log-weight) is more than 20 nats below "
                                       "the best one is removed for good (never fewer than 8 left)."),
    "C": ("C - ELIMINATION BY FIM", "256 particles at the start. The FIM (Fisher information, Nguyen & Xie 2023) decides: when both robots move, "
                                   "the FIM is well conditioned and the best guess has been stable for 5 s, every particle outside the FIM 99.7% "
                                   "confidence region of the best guess is removed (drift allowance 0.3 m, every 100th sample)."),
}


def wrap(a):
    return (a + np.pi) % (2 * np.pi) - np.pi


def load_manifest():
    m = json.load(open(os.path.join(SC, "manifest.json")))
    for e in m["scenarios"]:
        h = hashlib.sha256(open(os.path.join(SC, e["file"]), "rb").read()).hexdigest()
        if h != e["sha256"]:
            sys.exit(f"!! {e['file']} was modified - the 20 scenarios must never change.")
    return m["scenarios"]


def run_scenario(algo_cls, entry):
    d = np.genfromtxt(os.path.join(SC, entry["file"]), delimiter=",", names=True)
    algo = algo_cls(entry["sigma_uwb"])
    rows = []
    t0 = time.perf_counter()
    for i in range(len(d)):
        algo.step((d["odoA_dx"][i], d["odoA_dy"][i], d["odoA_dth"][i]), (d["odoB_dx"][i], d["odoB_dy"][i], d["odoB_dth"][i]), d["uwb_meas"][i])
        ex, ey, eyaw = algo.pose()
        c, s = np.cos(d["A_yaw"][i]), np.sin(d["A_yaw"][i])
        dx, dy = d["B_x"][i] - d["A_x"][i], d["B_y"][i] - d["A_y"][i]
        tx, ty, tyaw = c * dx + s * dy, -s * dx + c * dy, wrap(d["B_yaw"][i] - d["A_yaw"][i])
        P = algo.all_poses(); oracle = float(np.min(np.hypot(P[:, 0] - tx, P[:, 1] - ty)))
        info = algo.info()
        rows.append((d["t"][i], tx, ty, tyaw, ex, ey, eyaw, np.hypot(tx - ex, ty - ey), abs(wrap(tyaw - eyaw)), np.hypot(dx, dy),
                     info.get("particles", 0), oracle, info.get("fim_cond", np.nan), info.get("fim_sigma_t", np.nan),
                     info.get("removed_fim", 0), info.get("gate", 0)))
    runtime = time.perf_counter() - t0
    cols = ["t", "true_x", "true_y", "true_yaw", "est_x", "est_y", "est_yaw", "pos_err", "head_err", "dist", "particles", "oracle_err",
            "fim_cond", "fim_sigma_t", "removed_by_fim_cum", "gate_open"]
    return pd.DataFrame(rows, columns=cols), runtime


def converge_time(t, err, thr=1.0, hold=5.0):
    need = int(hold / (t[1] - t[0])); run = 0
    for i, ok in enumerate(err < thr):
        run = run + 1 if ok else 0
        if run >= need:
            return float(t[i - need + 1])
    return float("nan")


def verdict_of(entry, steady_median):
    if entry["variant"] in AMBIGUOUS:
        return "AMBIGUOUS"
    return "GOOD" if steady_median <= GOOD else ("FAIR" if steady_median <= FAIR else "POOR")


def metrics(key, entry, R, runtime, n_start=256):
    t, e = R["t"].to_numpy(), R["pos_err"].to_numpy(); st = t >= STEADY_FROM
    m = dict(scenario=entry["name"], family=entry["family"], variant=entry["variant"], uwb_noise_m=entry["sigma_uwb"],
             mean_dist_m=R["dist"].mean(), mean_err_m=e.mean(), median_err_m=np.median(e), rmse_m=np.sqrt((e ** 2).mean()),
             p90_err_m=np.percentile(e, 90), max_err_m=e.max(), steady_mean_err_m=e[st].mean(), steady_median_err_m=np.median(e[st]),
             steady_p90_err_m=np.percentile(e[st], 90), mean_head_err_deg=np.degrees(R["head_err"]).mean(),
             steady_head_err_deg=np.degrees(R["head_err"][st]).mean(), converge_s=converge_time(t, e))
    for L in LIMITS:
        m[f"acc_below_{int(L * 100)}cm_pct"] = 100 * np.mean(e < L)
        m[f"steady_acc_below_{int(L * 100)}cm_pct"] = 100 * np.mean(e[st] < L)
    p = R["particles"].to_numpy()
    m.update(start_particles=int(p[0]), final_particles=int(p[-1]), avg_particles=float(p.mean()),
             pct_eliminated_final=100 * (1 - p[-1] / n_start), pct_eliminated_avg=100 * (1 - p.mean() / n_start),
             removed_by_fim=int(R["removed_by_fim_cum"].iloc[-1]),
             removed_by_weight=int(n_start - p[-1]) - int(R["removed_by_fim_cum"].iloc[-1]),
             gate_open_pct=100 * R["gate_open"].mean(), best_surviving_particle_err_m=R["oracle_err"].mean(),
             est_teensy_ms_per_step=(TEENSY_US_PER_PARTICLE * p.mean() + (TEENSY_FIM_US if key == "C" else 0)) / 1000.0,
             python_runtime_s=runtime)
    m["est_teensy_load_pct_at_10Hz"] = 100 * m["est_teensy_ms_per_step"] * 1000.0 / TEENSY_PERIOD_US
    m["verdict"] = verdict_of(entry, m["steady_median_err_m"])
    return m


def statement(m):
    amb = "  (ambiguous by geometry: any method fails here)" if m["verdict"] == "AMBIGUOUS" else ""
    return (f"{m['scenario'][:3]}  {m['family']}/{m['variant']}  (UWB noise {m['uwb_noise_m']:.2f} m, mean A-B distance {m['mean_dist_m']:.1f} m)\n"
            f"     verdict {m['verdict']}{amb}\n"
            f"     error: mean {m['mean_err_m']:.2f} m, median {m['median_err_m']:.2f} m, 90% of the time below {m['p90_err_m']:.2f} m, worst {m['max_err_m']:.1f} m\n"
            f"     steady (after 20 s): mean {m['steady_mean_err_m']:.2f} m, median {m['steady_median_err_m']:.2f} m\n"
            f"     accuracy (share of time with error below 10 cm / 50 cm / 1 m): {m['acc_below_10cm_pct']:.0f}% / {m['acc_below_50cm_pct']:.0f}% / {m['acc_below_100cm_pct']:.0f}%\n"
            f"     heading error: mean {m['mean_head_err_deg']:.1f} deg | first time the error stayed below 1 m for 5 s: "
            + (f"{m['converge_s']:.1f} s" if np.isfinite(m['converge_s']) else "never") + "\n"
            f"     particles: start {m['start_particles']}, end {m['final_particles']} (average {m['avg_particles']:.0f}); removed by weight {m['removed_by_weight']}, by FIM {m['removed_by_fim']}\n")


def overall(df, pooled):
    o = {}
    mean_cols = ["mean_err_m", "median_err_m", "rmse_m", "p90_err_m", "steady_mean_err_m", "steady_median_err_m", "mean_head_err_deg",
                 "acc_below_10cm_pct", "acc_below_50cm_pct", "acc_below_100cm_pct", "steady_acc_below_10cm_pct", "steady_acc_below_50cm_pct",
                 "steady_acc_below_100cm_pct", "avg_particles", "final_particles", "pct_eliminated_avg", "pct_eliminated_final", "removed_by_weight",
                 "removed_by_fim", "best_surviving_particle_err_m", "est_teensy_ms_per_step", "est_teensy_load_pct_at_10Hz", "python_runtime_s"]
    for c in mean_cols:
        o["avg_" + c] = float(df[c].mean())
    solv = df[df.verdict != "AMBIGUOUS"]
    o["avg_mean_err_m_without_2_ambiguous"] = float(solv.mean_err_m.mean())
    o["avg_steady_median_err_m_without_2_ambiguous"] = float(solv.steady_median_err_m.mean())
    o["median_of_scenario_mean_err_m"] = float(df.mean_err_m.median())
    for q in (10, 25, 50, 75, 90):
        o[f"pooled_err_p{q}_m"] = float(np.percentile(pooled, q))
    for L in LIMITS:
        o[f"pooled_acc_below_{int(L * 100)}cm_pct"] = float(100 * np.mean(pooled < L))
    for v in ("GOOD", "FAIR", "POOR", "AMBIGUOUS"):
        o[f"n_{v.lower()}"] = int((df.verdict == v).sum())
    o["worst_scenario_mean_err_m"] = float(df.mean_err_m.max())
    o["worst_scenario"] = df.loc[df.mean_err_m.idxmax(), "scenario"]
    return o


def overall_text(o, key):
    t = (f"OVERALL (average over the 20 scenarios, 10 Hz, 120 s each)\n"
         f"  mean error                       : {o['avg_mean_err_m']:.2f} m   (without the 2 ambiguous scenarios: {o['avg_mean_err_m_without_2_ambiguous']:.2f} m)\n"
         f"  median error (typical)           : {o['avg_median_err_m']:.2f} m\n"
         f"  steady error after 20 s          : mean {o['avg_steady_mean_err_m']:.2f} m, median {o['avg_steady_median_err_m']:.2f} m\n"
         f"  all time steps together          : 25% of the time below {o['pooled_err_p25_m']:.2f} m, 50% below {o['pooled_err_p50_m']:.2f} m, "
         f"75% below {o['pooled_err_p75_m']:.2f} m, 90% below {o['pooled_err_p90_m']:.2f} m\n"
         f"  ACCURACY (share of time with error below 10 cm / 50 cm / 1 m): {o['pooled_acc_below_10cm_pct']:.0f}% / {o['pooled_acc_below_50cm_pct']:.0f}% / {o['pooled_acc_below_100cm_pct']:.0f}%\n"
         f"  heading error                    : {o['avg_mean_head_err_deg']:.1f} deg on average\n"
         f"  verdicts                         : {o['n_good']} GOOD, {o['n_fair']} FAIR, {o['n_poor']} POOR, {o['n_ambiguous']} AMBIGUOUS (S09, S10)\n"
         f"  worst scenario                   : {o['worst_scenario']} ({o['worst_scenario_mean_err_m']:.1f} m mean error)\n"
         f"OTHER DATA\n"
         f"  particles alive (average over time): {o['avg_avg_particles']:.0f} of 256   -> {o['avg_pct_eliminated_avg']:.0f}% eliminated on average, {o['avg_pct_eliminated_final']:.0f}% at the end ({o['avg_final_particles']:.0f} left)\n"
         f"  removed by weight / by FIM (per scenario): {o['avg_removed_by_weight']:.0f} / {o['avg_removed_by_fim']:.0f}\n"
         f"  best particle still alive (does the truth survive?): {o['avg_best_surviving_particle_err_m']:.2f} m average distance to the truth\n"
         f"  estimated Teensy 4.1 work: {o['avg_est_teensy_ms_per_step']:.2f} ms per step = {o['avg_est_teensy_load_pct_at_10Hz']:.1f}% of the 100 ms available at 10 Hz (scaled from the measured 2.10 ms at 256 particles)\n"
         f"  python run time on this PC: {o['avg_python_runtime_s']:.1f} s per scenario (not a Teensy number)\n")
    return t


# ------------------------------------------------------------------ figures
COL = {"GOOD": "#2e7d32", "FAIR": "#f9a825", "POOR": "#c62828", "AMBIGUOUS": "#6a1b9a"}


def fig_scenario(key, entry, R, m, path):
    fig = plt.figure(figsize=(16, 9)); gs = fig.add_gridspec(2, 2)
    t = R["t"]
    a = fig.add_subplot(gs[0, 0])
    a.plot(R["true_x"], R["true_y"], color="#2e7d32", lw=2, label="true B (in A's frame)"); a.plot(R["est_x"], R["est_y"], color="#d32f2f", lw=1, ls="--", label="estimated B")
    a.plot(0, 0, "ks", ms=9, label="A"); a.plot(R["true_x"].iloc[0], R["true_y"].iloc[0], "go"); a.plot(R["true_x"].iloc[-1], R["true_y"].iloc[-1], "g^")
    a.set_aspect("equal", adjustable="datalim"); a.grid(alpha=0.3); a.legend(fontsize=8); a.set_title("Where B is, seen from A (dot = start, triangle = end)")
    a = fig.add_subplot(gs[0, 1])
    a.semilogy(t, np.maximum(R["pos_err"], 1e-3), color="#ef6c00", lw=1, label="position error")
    for L, c in zip(LIMITS, ("#1565c0", "#00897b", "#6d4c41")):
        a.axhline(L, color=c, ls=":", lw=1.2, label=f"{int(L * 100)} cm" if L < 1 else "1 m")
    a.axvline(STEADY_FROM, color="k", ls="--", lw=0.8); a.set_ylabel("error [m] (log)"); a.legend(fontsize=8, ncol=4); a.grid(alpha=0.3, which="both")
    a.set_title(f"Position error  |  median {m['median_err_m']:.2f} m, steady median {m['steady_median_err_m']:.2f} m")
    a = fig.add_subplot(gs[1, 0])
    if key == "C":
        a.fill_between(t, 0, 256, where=R["gate_open"] > 0, color="#c8e6c9", step="post", label="FIM gate open (elimination allowed)")
    a.plot(t, R["particles"], color="#00838f", lw=2, label="particles alive"); a.set_ylim(0, 270); a.set_ylabel("particles"); a.set_xlabel("time [s]"); a.grid(alpha=0.3)
    b = a.twinx(); b.semilogy(t, np.maximum(R["oracle_err"], 1e-2), color="#2e7d32", lw=1, label="best surviving particle (error)"); b.set_ylabel("m (log)")
    a.legend(loc="center left", fontsize=8); b.legend(loc="upper right", fontsize=8); a.set_title(f"Particles: start 256, end {m['final_particles']}  (average {m['avg_particles']:.0f})")
    a = fig.add_subplot(gs[1, 1])
    a.plot(t, np.degrees(R["head_err"]), color="#8e24aa", lw=1, label="heading error [deg]"); a.set_ylabel("deg"); a.set_xlabel("time [s]"); a.grid(alpha=0.3)
    b = a.twinx(); b.plot(t, R["dist"], color="#455a64", lw=1.5, label="distance A-B [m]"); b.set_ylabel("m")
    a.legend(loc="upper left", fontsize=8); b.legend(loc="upper right", fontsize=8); a.set_title("Heading error and distance between the robots")
    fig.suptitle(f"{DESCRIPTION[key][0]}   |   {entry['name']}   |   UWB noise {entry['sigma_uwb']:.2f} m   |   verdict: {m['verdict']}", fontsize=13, fontweight="bold", color=COL[m["verdict"]])
    fig.tight_layout(rect=[0, 0, 1, 0.96]); fig.savefig(path, dpi=90); plt.close(fig)


def fig_overall(key, df, per_step, o, outdir):
    ids = [s[:3] for s in df.scenario]; x = np.arange(len(df)); cols = [COL[v] for v in df.verdict]
    fig, ax = plt.subplots(2, 2, figsize=(18, 10))
    a = ax[0, 0]; a.bar(x - 0.2, df.mean_err_m, 0.4, color=cols, alpha=0.55, label="mean error"); a.bar(x + 0.2, df.steady_median_err_m, 0.4, color=cols, label="steady median (after 20 s)")
    a.set_xticks(x); a.set_xticklabels(ids, rotation=60); a.set_ylabel("error [m]"); a.grid(alpha=0.3, axis="y"); a.legend()
    a.set_title(f"Error per scenario (colour = verdict: green GOOD, yellow FAIR, red POOR, purple AMBIGUOUS)")
    a = ax[0, 1]; w = 0.27
    for k, (c, lab) in enumerate((("acc_below_10cm_pct", "below 10 cm"), ("acc_below_50cm_pct", "below 50 cm"), ("acc_below_100cm_pct", "below 1 m"))):
        a.bar(x + (k - 1) * w, df[c], w, label=lab)
    a.set_xticks(x); a.set_xticklabels(ids, rotation=60); a.set_ylabel("share of time [%]"); a.set_ylim(0, 105); a.grid(alpha=0.3, axis="y"); a.legend(); a.set_title("Accuracy per scenario")
    a = ax[1, 0]; pooled = np.sort(np.concatenate([d["pos_err"].to_numpy() for d in per_step])); a.semilogx(np.maximum(pooled, 1e-3), np.arange(1, len(pooled) + 1) / len(pooled) * 100, lw=2)
    for L in LIMITS: a.axvline(L, color="gray", ls=":")
    a.set_xlabel("position error [m] (log)"); a.set_ylabel("share of time with error below this [%]"); a.grid(alpha=0.3, which="both"); a.set_title("Error distribution, all 20 scenarios together")
    a = ax[1, 1]; P = np.array([d["particles"].to_numpy() for d in per_step]); t = per_step[0]["t"].to_numpy()
    a.fill_between(t, P.min(0), P.max(0), color="#80deea", alpha=0.5, label="min..max over the 20 scenarios"); a.plot(t, P.mean(0), color="#00838f", lw=2, label="average"); a.set_ylim(0, 270)
    a.set_xlabel("time [s]"); a.set_ylabel("particles alive"); a.grid(alpha=0.3); a.legend(); a.set_title("Particles alive over time")
    fig.suptitle(f"{DESCRIPTION[key][0]}  -  OVERALL: mean error {o['avg_mean_err_m']:.2f} m, median {o['avg_median_err_m']:.2f} m, accuracy <50 cm: {o['pooled_acc_below_50cm_pct']:.0f}%, particles {o['avg_avg_particles']:.0f}",
                 fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95]); fig.savefig(os.path.join(outdir, "figures", "overall_dashboard.png"), dpi=90); plt.close(fig)


def run_experiment(key, folder):
    out = os.path.join(folder, "results"); os.makedirs(os.path.join(out, "per_step"), exist_ok=True); os.makedirs(os.path.join(out, "figures"), exist_ok=True)
    cls = U.ALGOS[key]; entries = load_manifest()
    print(f"\n=== {DESCRIPTION[key][0]} ===\n{DESCRIPTION[key][1]}\n")
    rows, per_step, texts = [], [], []
    for e in entries:
        R, rt = run_scenario(cls, e)
        m = metrics(key, e, R, rt); rows.append(m); per_step.append(R)
        R.round(5).to_csv(os.path.join(out, "per_step", e["name"] + ".csv"), index=False)
        fig_scenario(key, e, R, m, os.path.join(out, "figures", e["name"] + ".png"))
        texts.append(statement(m))
        print(f"{e['name']:34s} {m['verdict']:9s} mean {m['mean_err_m']:5.2f} m | steady median {m['steady_median_err_m']:5.2f} m | <50cm {m['acc_below_50cm_pct']:3.0f}% | particles end {m['final_particles']:3d} (avg {m['avg_particles']:3.0f})", flush=True)
    df = pd.DataFrame(rows); df.round(4).to_csv(os.path.join(out, "per_scenario_summary.csv"), index=False)
    pooled = np.concatenate([d["pos_err"].to_numpy() for d in per_step]); o = overall(df, pooled)
    pd.DataFrame([o]).round(4).to_csv(os.path.join(out, "overall_summary.csv"), index=False)
    head = (f"{DESCRIPTION[key][0]}\n{'=' * 70}\n{DESCRIPTION[key][1]}\n\nSetting: 20 fixed scenarios, both robots moving, 10 Hz, 120 s each, UWB noise 0.10-0.25 m, odometry drift "
            f"0.003 m / 0.002 m / 0.002 rad per step, 256 particles at the start.\nError = distance between true and estimated position of B in A's frame.\n"
            f"Accuracy = share of time steps with the error below 10 cm / 50 cm / 1 m.  Verdict: GOOD steady median <= 0.30 m, FAIR <= 1.00 m, POOR above.\n\n")
    open(os.path.join(out, "summary.txt"), "w").write(head + "STATEMENT FOR EACH OF THE 20 CASES\n" + "-" * 70 + "\n" + "\n".join(texts) + "\n" + "-" * 70 + "\n" + overall_text(o, key))
    fig_overall(key, df, per_step, o, out)
    print("\n" + overall_text(o, key)); print("results written to", out)
    return df, o
