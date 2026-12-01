"""
upf_core.py  --  the three estimators compared in this folder (everything the experiments need, nothing else)
================================================================================================================
Problem: two robots, both moving. They share ONLY their odometry increments (body frame) and one UWB distance.
The filter keeps many "guesses" (particles) of where robot B is relative to robot A and which way B faces.
Each particle is a small Kalman filter (UKF); every particle has a log-score (weight) that grows when its guess
explains the measured distances well.

  A  UPFAllParticles       256 particles from start to end, nothing eliminated.
  B  UPFWeightElimination  same, but after 5 s every particle whose score is more than 20 nats below the best is removed.
  C  UPFFimElimination     same, but the FIM (Fisher information, Nguyen & Xie 2023) decides who is removed:
                           a particle is removed when it lies OUTSIDE the FIM confidence region of the best guess.
                           (details in the class docstring)
All three use: 16 x 16 = 256 start particles (16 bearings x 16 headings), 10 Hz, odometry noise per step
0.003 m (x), 0.002 m (y), 0.002 rad (yaw), UWB noise of the scenario (0.10 .. 0.25 m).
"""
import math
import numpy as np
from types import SimpleNamespace

SIG = (0.003, 0.002, 0.002)       # odometry noise per step (kept unchanged on purpose)


def wrap(a):
    return (a + np.pi) % (2 * np.pi) - np.pi


# ---------------- the particle-UKF core used so far (relative pose of B in A's frame) ----------------
class RelPoseUPF:
    """State per particle = pose of B expressed in A's CURRENT body frame [x, y, yaw]."""
    def __init__(self, n_bearing=24, n_heading=24, uwb_std=0.01, alpha=1.0, beta=2.0, kappa=-1.0):
        self.nb, self.nh, self.uwb_std = n_bearing, n_heading, uwb_std
        self.N = n_bearing*n_heading; self.n=3
        lam = alpha**2*(self.n+kappa)-self.n; self.c=self.n+lam
        self.Wm=np.r_[lam/self.c, np.full(2*self.n,0.5/self.c)]; self.Wc=self.Wm.copy(); self.Wc[0]+=1-alpha**2+beta
        self.initialised=False
    def _init(self, d0):
        d0=max(d0,0.05); nb,nh=self.nb,self.nh
        phi=np.repeat(2*np.pi*np.arange(nb)/nb, nh); th=np.tile(2*np.pi*np.arange(nh)/nh, nb)
        self.X=np.stack([d0*np.cos(phi), d0*np.sin(phi), wrap(th)],1)
        sr=max(0.02,self.uwb_std); st=d0*0.5*(2*np.pi/nb); sy=0.5*(2*np.pi/nh)
        P=np.zeros((self.N,3,3)); c,s=np.cos(phi),np.sin(phi)
        # radial/tangential covariance rotated to the particle's bearing
        P[:,0,0]=c*c*sr**2+s*s*st**2; P[:,1,1]=s*s*sr**2+c*c*st**2; P[:,0,1]=P[:,1,0]=c*s*(sr**2-st**2); P[:,2,2]=sy**2
        self.P=P; self.logw=np.full(self.N,-np.log(self.N)); self.initialised=True
    def _sigma(self):
        L=np.linalg.cholesky(0.5*(self.P+self.P.transpose(0,2,1))*self.c+1e-12*np.eye(3))
        S=np.empty((self.N,7,3)); S[:,0]=self.X
        for i in range(3): S[:,1+2*i]=self.X+L[:,:,i]; S[:,2+2*i]=self.X-L[:,:,i]
        return S
    def _predict(self, oi, oj, si, sj):
        (dxi,dyi,dti),(dxj,dyj,dtj)=oi,oj
        S=self._sigma(); th=S[...,2]; c,s=np.cos(th),np.sin(th)
        qx=S[...,0]+c*dxj-s*dyj-dxi; qy=S[...,1]+s*dxj+c*dyj-dyi
        ci,sn=math.cos(dti),math.sin(dti)
        Sp=np.stack([ci*qx+sn*qy, -sn*qx+ci*qy, wrap(th+dtj-dti)],-1)
        mx=(self.Wm*Sp[...,0]).sum(1); my=(self.Wm*Sp[...,1]).sum(1)
        mth=np.arctan2((self.Wm*np.sin(Sp[...,2])).sum(1),(self.Wm*np.cos(Sp[...,2])).sum(1))
        M=np.stack([mx,my,mth],1); D=Sp-M[:,None,:]; D[...,2]=wrap(D[...,2])
        P=np.einsum('k,nki,nkj->nij',self.Wc,D,D)
        # ---- odometry noise of BOTH agents ----
        psi=mth-dti; cj,sj_=np.cos(psi),np.sin(psi)
        Rj=np.zeros((self.N,2,2)); Rj[:,0,0]=cj;Rj[:,0,1]=-sj_;Rj[:,1,0]=sj_;Rj[:,1,1]=cj
        Ri=np.array([[ci,sn],[-sn,ci]])
        Qj=Rj@np.diag([sj[0]**2,sj[1]**2])@Rj.transpose(0,2,1)
        Qi=Ri@np.diag([si[0]**2,si[1]**2])@Ri.T
        P[:,:2,:2]+=Qj+Qi
        P[:,2,2]+=sj[2]**2+si[2]**2
        # A's heading noise swings the whole relative position (the "rotational drift" effect, ~ |p|*sigma)
        g=np.stack([my, -mx, -np.ones(self.N)],1)
        P+=si[2]**2*g[:,:,None]*g[:,None,:]
        self.X=M; self.P=0.5*(P+P.transpose(0,2,1))
    def _update(self,d,sd):
        S=self._sigma(); Z=np.maximum(np.hypot(S[...,0],S[...,1]),1e-5); zm=(self.Wm*Z).sum(1)
        zd=Z-zm[:,None]; xd=S-self.X[:,None,:]; xd[...,2]=wrap(xd[...,2])
        Sinn=(self.Wc*zd**2).sum(1)+sd**2; Pxz=np.einsum('k,nki,nk->ni',self.Wc,xd,zd)
        K=Pxz/Sinn[:,None]; r=d-zm
        self.X=self.X+K*r[:,None]; self.X[:,2]=wrap(self.X[:,2])
        self.P=self.P-K[:,:,None]*Sinn[:,None,None]*K[:,None,:]; self.P=0.5*(self.P+self.P.transpose(0,2,1))
        self.last_ll=-0.5*r**2/Sinn-0.5*np.log(2*np.pi*Sinn)      # per-step evidence of every particle (used by selection rules)
        self.logw+=self.last_ll
        self.logw-=self.logw.max(); self.logw-=np.log(np.exp(self.logw).sum())
    def step(self,oi,oj,si,sj,d,sd):
        if not self.initialised: self._init(d)
        self._predict(oi,oj,si,sj); self._update(d,sd)
    def get_estimated_pose(self):
        if not self.initialised: return 0.0, 0.0, 0.0
        x, y, th = self.X[int(np.argmax(self.logw))]
        return float(x), float(y), float(th)
    def plot_particles(self, min_w=1e-4):
        # only hypotheses that still carry weight (keeps the map readable and fast)
        w = np.exp(self.logw)
        idx = np.nonzero(w > min_w)[0]
        return [SimpleNamespace(state=list(self.X[i]), weight=float(w[i])) for i in idx]
    def n_modes(self,thr=0.05): return int((np.exp(self.logw)>thr).sum())


class BaselineUPF:
    """16x16 = 256 particles (bearing x heading grid), cumulative log-weights, best-particle output."""
    N_BEARING, N_HEADING = 16, 16

    def __init__(self, uwb_std):
        self.sd = uwb_std
        self.f = RelPoseUPF(self.N_BEARING, self.N_HEADING, uwb_std=uwb_std)

    def step(self, odoA, odoB, uwb):
        self.f.step(tuple(odoA), tuple(odoB), SIG, SIG, uwb, self.sd)

    def pose(self):
        return self.f.get_estimated_pose()

    def info(self):
        return {"modes": self.f.n_modes(), "particles": self.f.N}

    def all_poses(self):
        """poses of all particles still alive (N,3); lets the runner measure whether the truth survived"""
        return self.f.X


class PrunedUPF(BaselineUPF):
    """After `warmup_s` seconds, permanently remove every particle whose log-weight is more than
    `thr` nats below the best one (always keeps at least `min_keep`). No cloning, no weight floor."""
    WARMUP_S, THR, MIN_KEEP, DT = 5.0, 20.0, 8, 0.1

    def __init__(self, uwb_std):
        super().__init__(uwb_std)
        self.k = 0

    def step(self, odoA, odoB, uwb):
        super().step(odoA, odoB, uwb)
        self.k += 1
        if self.k * self.DT < self.WARMUP_S:
            return
        f = self.f
        keep = f.logw >= f.logw.max() - self.THR
        if keep.sum() < self.MIN_KEEP:
            keep = np.zeros(f.N, bool); keep[np.argsort(-f.logw)[:self.MIN_KEEP]] = True
        if keep.sum() < f.N:
            f.X, f.P, f.logw = f.X[keep], f.P[keep], f.logw[keep]
            f.N = int(keep.sum())
            f.logw = f.logw - np.log(np.exp(f.logw).sum())      # renormalise


# ---------------- FIM tools (2-D Fisher information of the initial transformation Theta=[tx,ty,theta], Nguyen & Xie 2023) ----------------
def _compose(a, b):
    c, s = np.cos(a[2]), np.sin(a[2])
    return np.array([a[0] + c * b[0] - s * b[1], a[1] + s * b[0] + c * b[1], a[2] + b[2]])


def _inverse(a):
    c, s = np.cos(a[2]), np.sin(a[2])
    return np.array([-(c * a[0] + s * a[1]), -(-s * a[0] + c * a[1]), -a[2]])


def fim_matrix(theta, phi, o, sigma):
    """F = sum G_i^T G_i / sigma^2 for range measurements d_i = |t + R(th) o_i - phi_i|  (phi = A track, o = B track)."""
    tx, ty, th = theta
    c, s = np.cos(th), np.sin(th)
    gx = tx + o[:, 0] * c - o[:, 1] * s - phi[:, 0]
    gy = ty + o[:, 0] * s + o[:, 1] * c - phi[:, 1]
    d = np.maximum(np.hypot(gx, gy), 1e-9)
    G = np.stack([gx / d, gy / d, (gx * (-o[:, 0] * s - o[:, 1] * c) + gy * (o[:, 0] * c - o[:, 1] * s)) / d], 1)
    return G.T @ G / sigma ** 2


class FIMFirstUPF(BaselineUPF):
    """Particles are eliminated by the FIM, NOT by their weights.
    Every step (after WARMUP_S):
      1. Gate (paper, Sec. V-D1): do nothing unless (a) both robots have moved enough
         (std of their last MOVE_N positions > MOVE_THR) and (b) the FIM is not singular (cond(F) < KAPPA_THR).
         While the gate is closed ALL hypotheses are kept (multiple solutions may exist).
      2. FIM at the best hypothesis Theta_best:  F = sum G^T G / sigma_eff^2,  sigma_eff^2 = sigma_uwb^2 + DRIFT_SIGMA^2
         (the paper ignores odometry drift; we add a drift allowance).
      3. Every particle i is turned into its initial transformation Theta_i; its Mahalanobis distance to the best one,
         M_i = dTheta^T F dTheta, is compared with the chi-square limit CHI2 (the FIM confidence region, paper eq. 51).
         Particles OUTSIDE the region are eliminated.
      Optional WEIGHT_GAP: additionally eliminate particles whose weight is that many nats below the best (off by default)."""
    WARMUP_S, DT = 5.0, 0.1
    CHI2 = 14.2                 # 99.7 % region for 3 parameters
    KAPPA_THR = 1e5
    MOVE_THR, MOVE_N = 0.05, 100
    DRIFT_SIGMA = 0.30
    WINDOW_S = 50.0
    MIN_KEEP = 8
    WEIGHT_GAP = None
    RESET_S = None
    USE_GATE = True
    SUBSAMPLE = 1               # use every k-th measurement in the FIM (UWB/odometry errors are correlated in time,
                                # so 500 samples are NOT 500 independent measurements)
    STABLE_N = 0                # gate also requires the best hypothesis to have been stable for this many steps

    def __init__(self, uwb_std):
        super().__init__(uwb_std)
        self.k = 0
        self.pa = np.zeros(3); self.pb = np.zeros(3); self.phi, self.o = [], []
        self.fim_cond = float("nan"); self.fim_sigma_t = float("nan")
        self.rem_fim = 0; self.rem_w = 0; self.gate = 0
        self.best_hist = []

    def _thetas(self, X):
        """initial transformation Theta_i = pa * rel_i * inv(pb) for every particle (vectorised)"""
        ca, sa = np.cos(self.pa[2]), np.sin(self.pa[2])
        x1 = self.pa[0] + ca * X[:, 0] - sa * X[:, 1]; y1 = self.pa[1] + sa * X[:, 0] + ca * X[:, 1]; t1 = self.pa[2] + X[:, 2]
        ib = _inverse(self.pb)
        x = x1 + np.cos(t1) * ib[0] - np.sin(t1) * ib[1]; y = y1 + np.sin(t1) * ib[0] + np.cos(t1) * ib[1]
        return np.stack([x, y, t1 + ib[2]], 1)

    def _moving(self):
        if len(self.phi) < self.MOVE_N:
            return False
        a = np.array(self.phi[-self.MOVE_N:]); b = np.array(self.o[-self.MOVE_N:])
        return bool(a.std(axis=0).max() > self.MOVE_THR and b.std(axis=0).max() > self.MOVE_THR)

    def step(self, odoA, odoB, uwb):
        super().step(odoA, odoB, uwb)
        self.k += 1
        self.pa = _compose(self.pa, np.asarray(odoA, float)); self.pb = _compose(self.pb, np.asarray(odoB, float))
        self.phi.append(self.pa[:2].copy()); self.o.append(self.pb[:2].copy())
        f = self.f
        self.gate = 0
        if self.RESET_S is not None and abs(self.k * self.DT - self.RESET_S) < 1e-6:
            f.logw = np.full(f.N, -np.log(f.N))
        if self.k * self.DT < self.WARMUP_S:
            return
        n = int(self.WINDOW_S / self.DT)
        phi = np.array(self.phi[-n:])[::-1][::self.SUBSAMPLE]; o = np.array(self.o[-n:])[::-1][::self.SUBSAMPLE]
        TH = self._thetas(f.X); b = int(np.argmax(f.logw))
        self.best_hist.append(f.X[b, :2].copy())
        sig = np.sqrt(self.sd ** 2 + self.DRIFT_SIGMA ** 2)
        F = fim_matrix(TH[b], phi, o, sig)
        w = np.linalg.eigvalsh(F); self.fim_cond = float(w[-1] / max(w[0], 1e-12))
        C = np.linalg.pinv(F + 1e-9 * np.eye(3)); self.fim_sigma_t = float(np.sqrt(C[0, 0] + C[1, 1]))
        stable = True
        if self.STABLE_N and len(self.best_hist) > self.STABLE_N:
            h = np.array(self.best_hist[-self.STABLE_N:]); stable = bool(np.ptp(h, axis=0).max() < 1.0)
        elif self.STABLE_N:
            stable = False
        if self.USE_GATE and not (self._moving() and self.fim_cond < self.KAPPA_THR and stable):
            return                                              # gate closed: keep every hypothesis
        self.gate = 1
        dTh = TH - TH[b]; dTh[:, 2] = (dTh[:, 2] + np.pi) % (2 * np.pi) - np.pi
        M = np.einsum("ni,ij,nj->n", dTh, F, dTh)
        out_fim = M > self.CHI2
        out_w = (f.logw.max() - f.logw > self.WEIGHT_GAP) if self.WEIGHT_GAP is not None else np.zeros(f.N, bool)
        keep = ~(out_fim | out_w)
        if keep.sum() < self.MIN_KEEP:
            keep = np.zeros(f.N, bool); keep[np.argsort(M)[:self.MIN_KEEP]] = True
        if keep.sum() < f.N:
            self.rem_fim += int((out_fim & ~keep).sum()); self.rem_w += int((out_w & ~out_fim & ~keep).sum())
            f.X, f.P, f.logw = f.X[keep], f.P[keep], f.logw[keep]
            f.N = int(keep.sum()); f.logw = f.logw - np.log(np.exp(f.logw).sum())

    def info(self):
        d = super().info()
        d.update(fim_cond=self.fim_cond, fim_sigma_t=self.fim_sigma_t, removed_fim=self.rem_fim, removed_weight=self.rem_w, gate=self.gate)
        return d


# =====================================================================================================
# The three public algorithms
# =====================================================================================================
class UPFAllParticles(BaselineUPF):
    """A: 256 particles, no elimination."""
    NAME = "A_all_256_particles"


class UPFWeightElimination(PrunedUPF):
    """B: elimination by weight (score). WARMUP_S=5 s, THR=20 nats, never fewer than 8 particles."""
    NAME = "B_weight_elimination"


class UPFFimElimination(FIMFirstUPF):
    """C: elimination by the FIM (paper tools), settings chosen as the best compromise in our tests:
         gate   : both robots moved (std of last 100 positions > 0.05 m), cond(F) < 1e5 and the best guess has been
                  stable (moved less than 1 m) for 5 s; while the gate is closed NOTHING is eliminated
         FIM    : F = sum G^T G / sigma_eff^2 at the best guess, from every 100th sample of the last 50 s
                  (UWB/odometry errors are correlated in time, so 500 samples are not 500 independent measurements),
                  sigma_eff^2 = sigma_uwb^2 + 0.30^2  (drift allowance; the paper ignores odometry drift)
         remove : every particle whose Mahalanobis distance dTheta^T F dTheta to the best guess exceeds 14.2
                  (99.7 % confidence region of the 3 parameters)
         never fewer than 8 particles, nothing eliminated in the first 5 s."""
    NAME = "C_fim_elimination"
    SUBSAMPLE, STABLE_N = 100, 50


ALGOS = {"A": UPFAllParticles, "B": UPFWeightElimination, "C": UPFFimElimination}
