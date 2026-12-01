# Finding one robot from another using only UWB distance and odometry (2D)

This repo is my work on a simple-sounding problem: two robots drive around, and each one wants to know where the other is and which way it is facing. They don't share positions. All they exchange is how far each one drove and turned in every step (odometry), and once every step there is one UWB distance measurement between them. No GPS, no cameras, no anchors.

I started from the particle filter in the UPF_RPE code and the paper by Yuri sir. (2024), cut it down to 2D, and then tested it properly: the same 20 fixed test cases every time, so that when I change the algorithm I can tell whether it got better or worse. The second paper I used is Nguyen & Xie (2023), mainly for the Fisher information matrix (FIM), because I was asked to see whether the FIM can be used to throw away particles to give better results.

Everything here is simulation. Nothing has run on the real robots yet.

## The idea in plain words

The filter keeps 256 guesses (particles) of "where is robot B, seen from robot A, and which way is it facing". At the start it doesn't know, so the guesses cover every direction and every heading. Each step, every guess is moved using both robots' odometry and then checked against the measured distance. Guesses that explain the distances well get a higher score. The best-scoring guess is the answer.

Three versions are compared:

* **A, all 256 particles.** Nothing is ever removed.
* **B, elimination by weight.** After 5 seconds, any guess whose score is far below the best one is removed for good.
* **C, elimination by FIM.** The FIM says how sure we can be about the pose. When it is safe (both robots are moving, the FIM is well behaved, and the best guess has been stable for 5 seconds), every guess outside the FIM's confidence region around the best guess is removed.

## What is in here

| Folder | What it is |
|---|---|
| `scenarios/` | The 20 fixed test cases (circles, figure-eights, straight lines, stop-and-go, patrols), with a picture of all of them. Please don't change these files, the runners check them. |
| `A_all_256_particles/` | Experiment A: `run_A.py` and its results |
| `B_weight_elimination/` | Experiment B: `run_B.py` and its results |
| `C_fim_elimination/` | Experiment C: `run_C.py` and its results |
| `D_comparison/` | `compare_ABC.py`, which puts A, B and C side by side, plus the final comparison |
| `common/` | The code the experiments share: the filters (`upf_core.py`) and the runner that makes the results and pictures (`experiment.py`) |

The results are already in the repo, so you can look at the pictures without running anything.

## Running it

You need Python 3 with numpy, pandas and matplotlib. From inside each experiment folder:

```
python run_A.py
python run_B.py
python run_C.py
```

and then, from `D_comparison`:

```
python compare_ABC.py
```

(`run_all.py` in the root does all four in a row, it takes a minute or two.)

Each experiment writes a `results/` folder with a text summary (a short statement for every one of the 20 cases plus overall numbers), tables, a picture for every case and an overall dashboard.

## The test setup

Both robots move for 120 seconds at 10 Hz. UWB noise is between 0.10 and 0.25 m (four levels). The odometry drift is 0.003 m forward, 0.002 m sideways and 0.002 rad of turn per step, for each robot, which adds up to about 4 degrees of heading error after 120 seconds. The robots start between 2 and 24 metres apart.

When I say "error" I mean the distance between the true and the estimated position of B in A's frame. "Accuracy" is the share of the time the error is below 10 cm, 50 cm or 1 m.

## What I found

Averages over the 20 cases:

| | A, all 256 | B, by weight | C, by FIM |
|---|---|---|---|
| Mean error | 2.00 m | 2.07 m | 2.20 m |
| Time with error below 50 cm | 56% | 54% | 52% |
| Particles alive (average) | 256 | 29 | 186 |
| Estimated Teensy 4.1 work per step | 2.1 ms | 0.24 ms | 1.6 ms |

A few things worth saying out loud:

* In 16 of the 20 cases all three versions give the same error. Removing particles mostly doesn't change the answer.
* Weight elimination gets rid of about 89% of the particles on average for a small loss. FIM elimination removes less and loses a bit more. In case S19 it threw away the right guess and the error went from 1.4 m to 5.7 m, because the FIM region is drawn around the best-scoring guess, and if that guess is wrong the right one ends up outside it.
* Used directly as written in the paper, with every sample counted as independent, the FIM region was only a few centimetres wide and it deleted almost everything. Using every 100th sample and adding an allowance for odometry drift fixed most of that.
* After the first 20 seconds, the typical error in 12 of the 20 cases is between 9 and 30 cm. The average is much higher because of the start-up phase and two cases that nobody can solve: S09 (both robots on straight lines, so there are two mirror solutions) and S10 (parallel motion). The paper describes both.
* The FIM is more useful as a monitor than as the thing that decides which particle to remove: it tells you when the pose can't be determined and how uncertain it is.

## Things to keep in mind

* It is all simulation with noise I chose (white Gaussian). Real UWB has outliers and real odometry drifts in a less friendly way.
* The settings of version C were tuned on these same 20 cases.
* The Teensy numbers for B and C are estimates scaled from the measured time of the 256-particle filter (2.1 ms per step on a Teensy 4.1). The 256-particle filter itself was timed on real Teensy 4.1 and ESP32-S3 boards.
* In the simulation the UWB distance and both odometry streams arrive at exactly the same moment. On hardware they won't.

## Credits

* Yuri Durodié sir, B. Convens, G. Liu, T. Decoster, A. Munteanu, B. Vanderborght, "Where are You? Unscented Particle Filter for Single Range Relative Pose Estimation in Unobservable Motion Using UWB and VIO", IEEE RA-L, 2024. Original code: https://github.com/y2d2/UPF_RPE
* T. H. Nguyen and L. Xie, "Relative Transformation Estimation Based on Fusion of Odometry and UWB Ranging Data", IEEE T-RO, 2023.

The code in this repo is my own adaptation. Check the licence of the original repository before reusing its code.