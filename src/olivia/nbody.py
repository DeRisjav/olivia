import numpy as np
from .constants import AU_PER_DAY_MS

G_ORV = 4 * np.pi ** 2 / 365.25 ** 2


def _rebound():
    try:
        import rebound
    except ImportError as err:
        raise ImportError("N-body fitting needs REBOUND: pip install rebound") from err
    return rebound


def jacobi_vectors(ps, t0):
    order = np.argsort(ps.per_d)
    r = np.zeros((ps.n, 3)); v = np.zeros((ps.n, 3))
    for i in range(ps.n):
        e = ps.e[i]
        E, sE, cE = ps.solve(i, np.array([t0]))
        sE, cE = float(sE[0]), float(cE[0])
        sq = np.sqrt(1 - e * e)
        X, Y = cE - e, sq * sE
        n = 2 * np.pi / ps.per_d[i]
        Ed = n / (1 - e * cE)
        dX, dY = -sE * Ed, sq * cE * Ed
        sw, cw = ps.sinw[i], ps.cosw[i]
        si = np.sin(ps.inc[i])
        C, H = sw * si, cw * si
        a = ps.sau[i]
        P = np.array([ps.B[i], ps.A[i], -C]); Q = np.array([ps.G[i], ps.F[i], -H])
        r[i] = a * (X * P + Y * Q)
        v[i] = a * (dX * P + dY * Q)
    return order, r, v


def barycentric_state(ps, t0):
    order, rj, vj = jacobi_vectors(ps, t0)
    m = [ps.mpri]
    x = [np.zeros(3)]; u = [np.zeros(3)]
    R = np.zeros(3); V = np.zeros(3); M = ps.mpri
    for i in order:
        mk = ps.msec[i]
        xk = R + rj[i]; uk = V + vj[i]
        R = (M * R + mk * xk) / (M + mk); V = (M * V + mk * uk) / (M + mk); M += mk
        m.append(mk); x.append(xk); u.append(uk)
    x = np.array(x) - R; u = np.array(u) - V
    return order, np.array(m), x, u


def _iset(sim, name, field, value):
    holder = getattr(sim, 'ri_' + name, None)
    if holder is None:
        holder = sim.integrator
    setattr(holder, field, value)


class NBody:

    def __init__(self, ps, t0, integrator='ias15', epsilon=1e-9, dt_frac=0.01, unbound_check=True):
        self.ps, self.t0 = ps, float(t0)
        self.integrator, self.epsilon, self.dt_frac = integrator, epsilon, dt_frac
        self.unbound_check = unbound_check
        self.order, self.m, self.x0, self.v0 = barycentric_state(ps, self.t0)
        self.stable = True

    def _sim(self):
        rb = _rebound()
        sim = rb.Simulation()
        sim.G = G_ORV
        for mk, xk, uk in zip(self.m, self.x0, self.v0):
            sim.add(m=mk, x=xk[0], y=xk[1], z=xk[2], vx=uk[0], vy=uk[1], vz=uk[2])
        sim.t = self.t0
        if self.integrator == 'whfast':
            sim.integrator = 'whfast'
            sim.dt = self.dt_frac * float(np.min(self.ps.per_d))
            _iset(sim, 'whfast', 'safe_mode', 0)
        else:
            sim.integrator = 'ias15'
            _iset(sim, 'ias15', 'epsilon', self.epsilon)
        return sim

    def _run(self, times, extra=None):
        times = np.asarray(times, float)
        n = len(times)
        out = np.empty((n, 3))
        for sgn in (1, -1):
            sel = np.where((times >= self.t0) if sgn > 0 else (times < self.t0))[0]
            if not len(sel):
                continue
            sel = sel[np.argsort(sgn * times[sel])]
            sim = self._sim()
            if sgn < 0:
                sim.dt = -abs(sim.dt) if self.integrator == 'whfast' else -1e-3
            star = sim.particles[0]
            last = None
            for j in sel:
                tj = times[j]
                if last is None or tj != last:
                    sim.integrate(tj, exact_finish_time=1)
                    last = tj
                out[j] = (star.x, star.y, star.vz)
                if extra is not None:
                    extra(sim, j)
            if self.unbound_check and not self._bound(sim):
                self.stable = False
        return out

    def _bound(self, sim):
        try:
            orbs = sim.orbits()
        except Exception:
            return False
        amax = 50 * float(np.max(self.ps.sau))
        return all(o.e < 1 and 0 < o.a < amax for o in orbs)

    def evolve(self, times):
        st = self._run(times)
        return st[:, 0], st[:, 1], st[:, 2] * AU_PER_DAY_MS

    def elements(self, times, dt_frac=None, max_distance=None):
        rb = _rebound()
        times = np.asarray(times, float)
        N = len(self.m) - 1
        keys = ('P', 'a', 'e', 'inc', 'Omega', 'omega', 'lam', 'pomega')
        res = {k: np.full((len(times), N), np.nan) for k in keys}
        sim = self._sim()
        if dt_frac is not None:
            sim.integrator = 'whfast'
            sim.dt = dt_frac * float(np.min(self.ps.per_d))
        sim.exit_max_distance = max_distance or 20 * float(np.max(self.ps.sau)) + 5
        for j, tj in enumerate(times):
            try:
                sim.integrate(tj, exact_finish_time=0)
                orbs = sim.orbits()
            except (rb.Escape, rb.Encounter, Exception):
                self.stable = False
                break
            if any(o.e >= 1 for o in orbs):
                self.stable = False
                break
            for k, o in enumerate(orbs):
                res['P'][j, k] = o.P; res['a'][j, k] = o.a; res['e'][j, k] = o.e
                res['inc'][j, k] = o.inc; res['Omega'][j, k] = o.Omega; res['omega'][j, k] = o.omega
                res['lam'][j, k] = o.l; res['pomega'][j, k] = o.pomega
        return res

    def megno(self, t_span, dt_frac=0.02):
        rb = _rebound()
        sim = rb.Simulation()
        sim.G = G_ORV
        for mk, xk, uk in zip(self.m, self.x0, self.v0):
            sim.add(m=mk, x=xk[0], y=xk[1], z=xk[2], vx=uk[0], vy=uk[1], vz=uk[2])
        sim.integrator = 'whfast'
        sim.dt = dt_frac * float(np.min(self.ps.per_d))
        sim.init_megno()
        sim.exit_max_distance = 100 * float(np.max(self.ps.sau))
        try:
            sim.integrate(t_span, exact_finish_time=0)
            return float(sim.megno())
        except Exception:
            return np.inf


def resonant_angles(el, p, q, inner=0, outer=1):
    lo, li = el['lam'][:, outer], el['lam'][:, inner]
    out = []
    for k in (inner, outer):
        phi = (p + q) * lo - p * li - q * el['pomega'][:, k]
        out.append((phi + np.pi) % (2 * np.pi) - np.pi)
    return out
