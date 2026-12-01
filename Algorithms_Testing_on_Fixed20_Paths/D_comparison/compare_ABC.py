"""
compare_ABC.py -- compares the three experiments A (all 256), B (elimination by weight), C (elimination by FIM).
Run the three experiments first (python run_A.py / run_B.py / run_C.py, or python ../run_all.py), then:   python compare_ABC.py
Writes into  D_comparison/results/ : tables (csv, md, txt), pictures, and  final_comparison.md / .txt  (the final statement).
"""
import os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
OUT = os.path.join(HERE, "results"); os.makedirs(OUT, exist_ok=True)
FOLDERS = {"A": "A_all_256_particles", "B": "B_weight_elimination", "C": "C_fim_elimination"}
NAMES = {"A": "A  all 256 particles", "B": "B  elimination by weight", "C": "C  elimination by FIM"}
COL = {"A": "#1565c0", "B": "#2e7d32", "C": "#ef6c00"}
TEENSY_MS_256 = 2.098

per, over, steps = {}, {}, {}
for k, f in FOLDERS.items():
    r = os.path.join(ROOT, f, "results")
    if not os.path.exists(os.path.join(r, "per_scenario_summary.csv")):
        sys.exit(f"Run experiment {k} first (python {f}/run_{k}.py).")
    per[k] = pd.read_csv(os.path.join(r, "per_scenario_summary.csv")); over[k] = pd.read_csv(os.path.join(r, "overall_summary.csv")).iloc[0]
    steps[k] = [pd.read_csv(os.path.join(r, "per_step", s + ".csv")) for s in per[k].scenario]
ids = [s[:3] for s in per["A"].scenario]; x = np.arange(20)

# ---------------------------------------------------------------- tables
rows = []
for i, s in enumerate(per["A"].scenario):
    row = {"scenario": s, "family": per["A"].family[i], "uwb_noise_m": per["A"].uwb_noise_m[i]}
    for k in "ABC":
        p = per[k].iloc[i]
        row.update({f"{k}_mean_err_m": p.mean_err_m, f"{k}_steady_median_err_m": p.steady_median_err_m, f"{k}_acc_below_50cm_pct": p.acc_below_50cm_pct,
                    f"{k}_verdict": p.verdict, f"{k}_particles_end": p.final_particles})
    for k in "BC":
        row[f"{k}_change_vs_A_pct"] = 100 * (row[f"{k}_mean_err_m"] - row["A_mean_err_m"]) / row["A_mean_err_m"]
    rows.append(row)
C = pd.DataFrame(rows); C.round(3).to_csv(os.path.join(OUT, "comparison_per_case.csv"), index=False)

metrics = [("mean error [m]", "avg_mean_err_m"), ("mean error without the 2 ambiguous scenarios [m]", "avg_mean_err_m_without_2_ambiguous"),
           ("typical (median) error [m]", "avg_median_err_m"), ("steady mean error after 20 s [m]", "avg_steady_mean_err_m"),
           ("steady median error after 20 s, without the 2 ambiguous scenarios [m]", "avg_steady_median_err_m_without_2_ambiguous"),
           ("90% of the time the error is below [m]", "pooled_err_p90_m"), ("accuracy: time with error < 10 cm [%]", "pooled_acc_below_10cm_pct"),
           ("accuracy: time with error < 50 cm [%]", "pooled_acc_below_50cm_pct"), ("accuracy: time with error < 1 m [%]", "pooled_acc_below_100cm_pct"),
           ("heading error [deg]", "avg_mean_head_err_deg"), ("scenarios GOOD", "n_good"), ("scenarios FAIR", "n_fair"), ("scenarios POOR", "n_poor"),
           ("particles alive, average over time", "avg_avg_particles"), ("particles at the end", "avg_final_particles"),
           ("eliminated on average [%]", "avg_pct_eliminated_avg"), ("removed by weight (per scenario)", "avg_removed_by_weight"),
           ("removed by FIM (per scenario)", "avg_removed_by_fim"), ("best surviving particle, distance to truth [m]", "avg_best_surviving_particle_err_m"),
           ("estimated Teensy work per step [ms]", "avg_est_teensy_ms_per_step"), ("estimated Teensy load at 10 Hz [%]", "avg_est_teensy_load_pct_at_10Hz")]
O = pd.DataFrame({"metric": [m[0] for m in metrics], **{k: [float(over[k][m[1]]) for m in metrics] for k in "ABC"}})
O.round(3).to_csv(os.path.join(OUT, "comparison_overall.csv"), index=False)


def winloss(k, col, tol=5.0):
    ch = 100 * (C[f"{k}_{col}"] - C[f"A_{col}"]) / C[f"A_{col}"].where(C[f"A_{col}"] > 1e-9)
    return int((ch < -tol).sum()), int((ch > tol).sum()), int((ch.abs() <= tol).sum())


wl = {k: {"mean": winloss(k, "mean_err_m"), "steady": winloss(k, "steady_median_err_m")} for k in "BC"}

# markdown / text tables
def md_table(df, floatfmt="{:.2f}"):
    cols = list(df.columns); out = ["| " + " | ".join(cols) + " |", "|" + "|".join(["---"] * len(cols)) + "|"]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(floatfmt.format(v) if isinstance(v, (float, np.floating)) else str(v) for v in r) + " |")
    return "\n".join(out)

case_md = C[["scenario", "A_mean_err_m", "B_mean_err_m", "C_mean_err_m", "A_steady_median_err_m", "B_steady_median_err_m", "C_steady_median_err_m",
             "A_acc_below_50cm_pct", "B_acc_below_50cm_pct", "C_acc_below_50cm_pct", "B_particles_end", "C_particles_end"]].copy()
case_md["scenario"] = case_md.scenario.str[:28]
case_md.columns = ["scenario", "mean A", "mean B", "mean C", "steady med A", "steady med B", "steady med C", "acc<50cm A", "acc<50cm B", "acc<50cm C", "particles end B", "particles end C"]
over_md = O.copy(); over_md.columns = ["metric", "A all 256", "B by weight", "C by FIM"]

# ---------------------------------------------------------------- figures
fig, ax = plt.subplots(2, 1, figsize=(18, 10))
w = 0.27
for j, (col, ttl) in enumerate((("mean_err_m", "Mean error per scenario [m]"), ("steady_median_err_m", "Typical error after 20 s (steady median) per scenario [m]"))):
    for n, k in enumerate("ABC"):
        ax[j].bar(x + (n - 1) * w, per[k][col], w, color=COL[k], label=NAMES[k])
    ax[j].set_xticks(x); ax[j].set_xticklabels(ids); ax[j].set_title(ttl); ax[j].grid(alpha=0.3, axis="y"); ax[j].legend()
    ax[j].annotate("S09 and S10 are ambiguous by geometry", (8.5, ax[j].get_ylim()[1] * 0.85), ha="center", color="#6a1b9a")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "per_case_errors.png"), dpi=90); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(18, 6)); lim = [("pooled_acc_below_10cm_pct", "below 10 cm"), ("pooled_acc_below_50cm_pct", "below 50 cm"), ("pooled_acc_below_100cm_pct", "below 1 m")]
for n, k in enumerate("ABC"):
    ax[0].bar(np.arange(3) + (n - 1) * w, [float(over[k][c]) for c, _ in lim], w, color=COL[k], label=NAMES[k])
    for q, (c, _) in enumerate(lim):
        ax[0].text(q + (n - 1) * w, float(over[k][c]) + 1, f"{float(over[k][c]):.0f}", ha="center", fontsize=9)
ax[0].set_xticks(range(3)); ax[0].set_xticklabels([l for _, l in lim]); ax[0].set_ylabel("share of the time [%]"); ax[0].set_ylim(0, 100); ax[0].legend(); ax[0].grid(alpha=0.3, axis="y")
ax[0].set_title("ACCURACY: share of the time the error is below the limit (all 20 scenarios together)")
for n, k in enumerate("ABC"):
    ax[1].bar(x + (n - 1) * w, per[k].acc_below_50cm_pct, w, color=COL[k], label=NAMES[k])
ax[1].set_xticks(x); ax[1].set_xticklabels(ids); ax[1].set_ylabel("%"); ax[1].set_title("Accuracy per scenario: share of the time with error below 50 cm"); ax[1].grid(alpha=0.3, axis="y"); ax[1].legend()
fig.tight_layout(); fig.savefig(os.path.join(OUT, "accuracy_comparison.png"), dpi=90); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(18, 6))
for j, only_steady in enumerate((False, True)):
    for k in "ABC":
        e = np.sort(np.concatenate([(d.pos_err[d.t >= 20] if only_steady else d.pos_err).to_numpy() for d in steps[k]]))
        ax[j].semilogx(np.maximum(e, 1e-3), np.arange(1, len(e) + 1) / len(e) * 100, color=COL[k], lw=2, label=NAMES[k])
    for L in (0.1, 0.5, 1.0): ax[j].axvline(L, color="gray", ls=":")
    ax[j].set_xlabel("position error [m] (log scale)"); ax[j].set_ylabel("share of the time with error below this [%]"); ax[j].grid(alpha=0.3, which="both"); ax[j].legend()
    ax[j].set_title("Error distribution, whole run" if not only_steady else "Error distribution after 20 s")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "error_distribution.png"), dpi=90); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(18, 6)); t = steps["A"][0].t.to_numpy()
for k in "ABC":
    P = np.array([d.particles.to_numpy() for d in steps[k]]); ax[0].plot(t, P.mean(0), color=COL[k], lw=2.5, label=NAMES[k]); ax[0].fill_between(t, P.min(0), P.max(0), color=COL[k], alpha=0.12)
ax[0].set_xlabel("time [s]"); ax[0].set_ylabel("particles alive (average, band = min..max of the 20 scenarios)"); ax[0].grid(alpha=0.3); ax[0].legend(); ax[0].set_title("Particles alive over time")
load = [float(over[k].avg_est_teensy_load_pct_at_10Hz) for k in "ABC"]
b = ax[1].bar([NAMES[k] for k in "ABC"], load, color=[COL[k] for k in "ABC"])
for r_, v in zip(b, load): ax[1].text(r_.get_x() + r_.get_width() / 2, v + 0.05, f"{v:.2f}%", ha="center")
ax[1].set_ylabel("% of the 100 ms available at 10 Hz"); ax[1].set_title("Estimated Teensy 4.1 load (scaled from the measured 2.10 ms at 256 particles)"); ax[1].grid(alpha=0.3, axis="y")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "particles_and_teensy_load.png"), dpi=90); plt.close(fig)

fig, ax = plt.subplots(figsize=(9, 6))
for k in "ABC":
    xs, ys = float(over[k].avg_avg_particles), float(over[k].avg_mean_err_m)
    ax.scatter(xs, ys, s=250, color=COL[k]); ax.annotate(NAMES[k], (xs, ys), textcoords="offset points", xytext=(10, 8))
ax.set_xlabel("particles alive (average)  = work for the Teensy"); ax.set_ylabel("mean error [m]  (lower is better)"); ax.grid(alpha=0.3); ax.set_title("Error versus work: left-and-down is best")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "error_vs_work.png"), dpi=90); plt.close(fig)

fig, ax = plt.subplots(figsize=(14, 7)); M = C[["B_change_vs_A_pct", "C_change_vs_A_pct"]].to_numpy().T
im = ax.imshow(np.clip(M, -100, 100), cmap="RdYlGn_r", vmin=-100, vmax=100, aspect="auto")
ax.set_xticks(range(20)); ax.set_xticklabels(ids); ax.set_yticks([0, 1]); ax.set_yticklabels(["B vs A", "C vs A"])
for i in range(2):
    for j in range(20): ax.text(j, i, f"{M[i, j]:+.0f}", ha="center", va="center", fontsize=8)
ax.set_title("Change of the mean error compared with A (green = B or C better, red = worse; values in %)"); fig.colorbar(im, ax=ax, label="% change (clipped at +-100)")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "change_vs_A_heatmap.png"), dpi=90); plt.close(fig)

# ---------------------------------------------------------------- final statement
a, b, c = over["A"], over["B"], over["C"]
def pc(new, old): return 100 * (new - old) / old
fin = f"""# FINAL COMPARISON: A (all 256) vs B (elimination by weight) vs C (elimination by FIM)

Setting for all three: the same 20 fixed scenarios, both robots moving, 10 Hz, 120 s each, UWB noise 0.10-0.25 m,
odometry drift 0.003 m / 0.002 m / 0.002 rad per step, 256 particles at the start. Error = distance between the true and the
estimated position of robot B in robot A's frame.

## 1. The numbers

{md_table(over_md)}

Per scenario (mean error and steady error in metres, accuracy in %):

{md_table(case_md)}

## 2. What each one did

**A - all 256 particles.** Nothing is ever thrown away. The right guess is always somewhere in the cloud (the best particle is on average
only {a.avg_best_surviving_particle_err_m:.2f} m from the truth), but the filter has to pick it by score and sometimes picks a wrong one.
Mean error {a.avg_mean_err_m:.2f} m, typical (median) error {a.avg_median_err_m:.2f} m. Accuracy: {a.pooled_acc_below_10cm_pct:.0f}% of the time below 10 cm,
{a.pooled_acc_below_50cm_pct:.0f}% below 50 cm, {a.pooled_acc_below_100cm_pct:.0f}% below 1 m. {int(a.n_good)} of 20 scenarios GOOD (steady median <= 30 cm).
Estimated Teensy 4.1 work: {a.avg_est_teensy_ms_per_step:.2f} ms per step = {a.avg_est_teensy_load_pct_at_10Hz:.1f}% of the 100 ms available at 10 Hz.

**B - elimination by weight.** After 5 s every particle whose score is far below the best is removed. On average {b.avg_pct_eliminated_avg:.0f}% of the particles are gone
({b.avg_avg_particles:.0f} alive on average, {b.avg_final_particles:.0f} at the end). The error stays about the same as A: mean {b.avg_mean_err_m:.2f} m
({pc(b.avg_mean_err_m, a.avg_mean_err_m):+.1f}% vs A), {b.pooled_acc_below_50cm_pct:.0f}% of the time below 50 cm. Better in {wl['B']['mean'][0]}, worse in {wl['B']['mean'][1]}, about the same in {wl['B']['mean'][2]} of the 20 scenarios.
Estimated Teensy work: {b.avg_est_teensy_ms_per_step:.2f} ms per step ({b.avg_est_teensy_load_pct_at_10Hz:.1f}% at 10 Hz). Risk: in a few scenarios the right particle is removed
(best surviving particle {b.avg_best_surviving_particle_err_m:.2f} m from the truth instead of {a.avg_best_surviving_particle_err_m:.2f} m); S11 and S12 got worse (S11 became POOR).

**C - elimination by FIM.** The FIM only allows elimination when both robots move, the FIM is well conditioned and the best guess has been stable for 5 s;
then it removes every particle outside the FIM confidence region of the best guess. It removed particles in about half of the scenarios (about 190 to 250 particles where it acted),
{c.avg_pct_eliminated_avg:.0f}% on average ({c.avg_avg_particles:.0f} alive on average). Mean error {c.avg_mean_err_m:.2f} m ({pc(c.avg_mean_err_m, a.avg_mean_err_m):+.1f}% vs A),
{c.pooled_acc_below_50cm_pct:.0f}% of the time below 50 cm. Better in {wl['C']['mean'][0]}, worse in {wl['C']['mean'][1]}, about the same in {wl['C']['mean'][2]} scenarios. Where it acted the error mostly did not change,
but in S19 it removed the right particle (1.4 m became 5.7 m). Estimated Teensy work: {c.avg_est_teensy_ms_per_step:.2f} ms per step ({c.avg_est_teensy_load_pct_at_10Hz:.1f}% at 10 Hz).

## 3. Which one is best?

| Question | Answer |
|---|---|
| Lowest error | **A** (mean {a.avg_mean_err_m:.2f} m), then B ({b.avg_mean_err_m:.2f} m), then C ({c.avg_mean_err_m:.2f} m). A and B are within {abs(pc(b.avg_mean_err_m, a.avg_mean_err_m)):.0f}% of each other, which is inside the noise of 20 scenarios |
| Highest accuracy (share of time below 50 cm) | **A** {a.pooled_acc_below_50cm_pct:.0f}%, B {b.pooled_acc_below_50cm_pct:.0f}%, C {c.pooled_acc_below_50cm_pct:.0f}% |
| Least work for the Teensy | **B** ({b.avg_avg_particles:.0f} particles, {b.avg_est_teensy_ms_per_step:.2f} ms), then C ({c.avg_avg_particles:.0f}, {c.avg_est_teensy_ms_per_step:.2f} ms), then A (256, {a.avg_est_teensy_ms_per_step:.2f} ms) |
| Safest (never throws away the right answer) | **A** |
| Case 1: least probable error | **A** |
| Case 2: low error AND low processing power on the Teensy | **B** |
| Does the FIM version beat the weight version? | No. C removes fewer particles and has a higher error than B; the FIM is more useful as a monitor than as the eliminator in our setting |

## 4. Honest limits
- Everything is simulation with white noise; no hardware data yet.
- The 20 scenarios include 2 ambiguous ones (S09 mirror, S10 parallel) where no method can find the right pose with one answer; they raise every average equally.
- The Teensy figures are estimates scaled from the measured 256-particle time (2.10 ms at fast trig), not measurements of B and C on the board.
- C's settings (every 100th sample, stable 5 s, drift allowance 0.3 m) were tuned on these 20 scenarios; a different setting removes more particles but loses accuracy (see the earlier trade-off table in the README).
"""
open(os.path.join(OUT, "final_comparison.md"), "w").write(fin)
open(os.path.join(OUT, "final_comparison.txt"), "w").write(fin.replace("**", "").replace("| ---", "|---"))
print(fin)
