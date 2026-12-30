"""Reference simulator for the Droop chemostat with binary (on/off) dilution.

Scaled units (same as the manuscript / Simulink model):
  x  biomass          [1e9 um^3 L^-1]
  q  cell quota       [1e-9 umol um^-3]
  S  substrate        [umol L^-1]
  t  time             [day]
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, fsolve

P = dict(mumax=2.0, rho=9.3, KQ=1.8, Ks=0.105, KsI=150.0, KiI=2000.0, Sin=100.0)
I_OPT = np.sqrt(P['KsI'] * P['KiI'])


def muI(I, p=P):
    return I / (I + p['KsI'] + I**2 / p['KiI'])


def mu(q, I, p=P):
    return p['mumax'] * (1.0 - p['KQ'] / q) * muI(I, p)


def rho(S, p=P):
    return p['rho'] * S / (S + p['Ks'])


def rhs(t, z, D, I, p=P):
    x, q, S = z
    m = mu(q, I, p)
    r = rho(S, p)
    return [m * x - D * x, r - m * q, D * (p['Sin'] - S) - r * x]


def jac(t, z, D, I, p=P):
    x, q, S = z
    m = mu(q, I, p)
    dmdq = p['mumax'] * muI(I, p) * p['KQ'] / q**2
    drdS = p['rho'] * p['Ks'] / (S + p['Ks'])**2
    r = rho(S, p)
    return np.array([[m - D, dmdq * x, 0.0],
                     [0.0, -dmdq * q - m, drdS],
                     [-r, 0.0, -D - drdS * x]])


def steady_state(D, I=I_OPT, p=P):
    """Non-trivial equilibrium for constant dilution D (requires D < mu_max*muI)."""
    # D = mu(q) -> q
    q = p['KQ'] / (1.0 - D / (p['mumax'] * muI(I, p)))
    # rho(S) = D q -> S
    r = D * q
    S = r * p['Ks'] / (p['rho'] - r)
    x = D * (p['Sin'] - S) / r
    return np.array([x, q, S])


def optimal_point(I=I_OPT, p=P):
    """Maximise productivity D*x over D at steady state."""
    Ds = np.linspace(0.01, p['mumax'] * muI(I, p) * 0.999, 20000)
    def feasible_prod(D):
        x, q, S = steady_state(D, I, p)
        return D * x if (0 < S < p['Sin'] and x > 0) else -np.inf
    prod = np.array([feasible_prod(D) for D in Ds])
    i = np.argmax(prod)
    D = Ds[i]
    return D, steady_state(D, I, p)


# ---------------------------------------------------------------- open loop
def pulse_period_map(z0, T, Dmax, Dbar, I=I_OPT, p=P, dense=False):
    """Integrate one feeding period: pump ON (Dmax) for tau_on, then OFF.
    tau_on = Dbar*T/Dmax so that the mean dilution is Dbar."""
    ton = Dbar * T / Dmax
    kw = dict(method='Radau', rtol=1e-10, atol=1e-12)
    s1 = solve_ivp(rhs, (0, ton), z0, args=(Dmax, I, p), jac=jac, dense_output=dense, **kw)
    s2 = solve_ivp(rhs, (ton, T), s1.y[:, -1], args=(0.0, I, p), jac=jac, dense_output=dense, **kw)
    if dense:
        return s2.y[:, -1], (s1, s2)
    return s2.y[:, -1]


def periodic_orbit(T, Dmax, Dbar, I=I_OPT, p=P, z_guess=None):
    """Find the T-periodic orbit by Newton shooting on the period map (log coords)."""
    if z_guess is None:
        z_guess = steady_state(Dbar, I, p)
    # relax a few periods towards the orbit, then Newton shooting in scaled coords
    z = np.array(z_guess, float)
    for _ in range(int(min(200, max(5, 3.0 / T)))):
        z = pulse_period_map(z, T, Dmax, Dbar, I, p)
    sc = np.abs(z) + 1e-6
    F = lambda u: (pulse_period_map(u * sc, T, Dmax, Dbar, I, p) - u * sc) / sc
    u = fsolve(F, z / sc, xtol=1e-12)
    z0 = u * sc
    zT, (s1, s2) = pulse_period_map(z0, T, Dmax, Dbar, I, p, dense=True)
    return z0, (s1, s2), np.max(np.abs((zT - z0) / sc))


def orbit_stats(T, Dmax, Dbar, I=I_OPT, p=P, npts=4000, z_guess=None):
    z0, (s1, s2), err = periodic_orbit(T, Dmax, Dbar, I, p, z_guess)
    ton = s1.t[-1]
    # integrate each constant-D segment separately (no quadrature across the jump)
    t1 = np.linspace(0, ton, npts); t2 = np.linspace(ton, T, npts)
    Z1, Z2 = s1.sol(t1), s2.sol(t2)
    I1 = lambda f: np.trapezoid(f, t1); I2 = lambda f: np.trapezoid(f, t2)
    mean = lambda k: (I1(Z1[k]) + I2(Z2[k])) / T
    mu1, mu2 = mu(Z1[1], I, p), mu(Z2[1], I, p)
    t = np.concatenate([t1, t2]); Z = np.concatenate([Z1, Z2], axis=1)
    out = dict(T=T, Dmax=Dmax, Dbar=Dbar, err=err,
               x_mean=mean(0), q_mean=mean(1), S_mean=mean(2),
               x_pp=np.ptp(Z[0]), q_pp=np.ptp(Z[1]), S_pp=np.ptp(Z[2]),
               mu_pp=np.ptp(np.concatenate([mu1, mu2])),
               prod=Dmax * I1(Z1[0]) / T,
               mu_mean=(I1(mu1) + I2(mu2)) / T)
    return out, t, Z


# ---------------------------------------------------------------- Monod control model
# Same operating point (D*, x*, S*) but growth depends directly on S (no storage).
def monod_params(Dstar, zstar, I=I_OPT, p=P):
    x, q, S = zstar
    mum = p['mumax'] * muI(I, p)                 # same maximal growth rate
    K = S * (mum / Dstar - 1.0)                  # mu(S*) = D*
    Y = x / (p['Sin'] - S)                       # same x* at D*
    return dict(mum=mum, K=K, Y=Y, Sin=p['Sin'])


def rhs_monod(t, z, D, m):
    x, S = z
    g = m['mum'] * S / (S + m['K'])
    return [g * x - D * x, D * (m['Sin'] - S) - g * x / m['Y']]


def jac_monod(t, z, D, m):
    x, S = z
    g = m['mum'] * S / (S + m['K']); dg = m['mum'] * m['K'] / (S + m['K'])**2
    return np.array([[g - D, dg * x], [-g / m['Y'], -D - dg * x / m['Y']]])


def monod_orbit_stats(T, Dmax, Dbar, m, npts=4000):
    ton = Dbar * T / Dmax
    kw = dict(method='Radau', rtol=1e-10, atol=1e-12)
    def pmap(z, dense=False):
        s1 = solve_ivp(rhs_monod, (0, ton), z, args=(Dmax, m), jac=jac_monod, dense_output=dense, **kw)
        s2 = solve_ivp(rhs_monod, (ton, T), s1.y[:, -1], args=(0.0, m), jac=jac_monod, dense_output=dense, **kw)
        return (s2.y[:, -1], s1, s2) if dense else s2.y[:, -1]
    xs = m['Y'] * (m['Sin'] - m['K'] * Dbar / (m['mum'] - Dbar))
    z = np.array([xs, m['K'] * Dbar / (m['mum'] - Dbar)])
    for _ in range(int(min(200, max(5, 3.0 / T)))):
        z = pmap(z)
    sc = np.abs(z) + 1e-6
    u = fsolve(lambda u: (pmap(u * sc) - u * sc) / sc, z / sc, xtol=1e-12)
    z0 = u * sc
    zT, s1, s2 = pmap(z0, dense=True)
    t1 = np.linspace(0, ton, npts); t2 = np.linspace(ton, T, npts)
    Z1, Z2 = s1.sol(t1), s2.sol(t2)
    g = lambda S: m['mum'] * S / (S + m['K'])
    G = np.concatenate([g(Z1[1]), g(Z2[1])]); Z = np.concatenate([Z1, Z2], axis=1)
    return dict(T=T, x_mean=(np.trapezoid(Z1[0], t1) + np.trapezoid(Z2[0], t2)) / T,
                S_mean=(np.trapezoid(Z1[1], t1) + np.trapezoid(Z2[1], t2)) / T,
                x_pp=np.ptp(Z[0]), S_pp=np.ptp(Z[1]), mu_pp=np.ptp(G),
                prod=Dmax * np.trapezoid(Z1[0], t1) / T,
                err=np.max(np.abs((zT - z0) / sc)))
