"""Figura 3 del manuscrito: retrato de fase del modelo de Droop bajo control conmutado,
proyectado en el plano (q, x).

- Debajo de S (x < x*) actúa el campo f (bomba apagada, u = 0)     -> verde (como en las Figs. 1 y 2)
- Encima de S (x > x*) actúa el campo f + g (bomba encendida, u = 1) -> azul
- Banda de intermediacia 0 < mu(q, I_opt) < D_max (gris claro), entre q = K_Q (mu = 0, línea punteada) y
  mu = D_max (línea discontinua); a la derecha f+g ya no reduce la biomasa, a la izquierda no hay crecimiento.
- Trayectorias en lazo cerrado (modelo completo x-q-S) que alcanzan S y deslizan hacia (q*, x*).
Las flechas se evalúan en el sustrato del punto de operación, S = S*, y solo en una franja a cada
lado de S, donde ese valor es representativo. En el modelo, g = (-x, 0, S_in - S): la bomba no actúa
sobre la ecuación de q, así que f y f+g difieren solo en la componente de biomasa.

Uso:  python fig_droop_phase_portrait.py  [ruta_salida.pdf]
Requiere numpy, scipy, matplotlib y una instalación de LaTeX (tipografía Palatino, como el paper).
"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import droop as d

OUT = sys.argv[1] if len(sys.argv) > 1 else 'droop_phase_portrait.pdf'
DMAX = 1.0                                   # = mu_max/2: actuador con la falla del 50 % (escenario B)
P, I = d.P, d.I_OPT
Dst, (xs, qs, Ss) = d.optimal_point()
MUBAR = P['mumax'] * d.muI(I)
QMAX = P['KQ'] / (1.0 - DMAX / MUBAR)        # mu(q) = D_max

C_OFF, C_ON, C_S, C_TR, C_BAND = '#2e7d32', '#1f5fbf', '#b3261e', '#333333', '#e9ecf1'

plt.rcParams.update({
    'text.usetex': True,
    'text.latex.preamble': r'\usepackage{mathpazo}\usepackage{amsmath}',
    'font.family': 'serif', 'font.size': 10, 'axes.labelsize': 10,
    'xtick.labelsize': 9, 'ytick.labelsize': 9, 'legend.fontsize': 9,
    'axes.linewidth': 0.8, 'xtick.direction': 'out', 'ytick.direction': 'out',
})

# ---------------------------------------------------------------- campos en S = S*
def field(q, x, D):
    m = d.mu(q, I)
    return m * x - D * x, d.rho(Ss) - m * q          # (dx/dt, dq/dt)

QLIM, XLIM = (1.5, 9.0), (2.0, 42.0)
qg = np.linspace(2.1, 8.7, 10)
pts_off = [(qv, xs - 6.0) + tuple(field(qv, xs - 6.0, 0.0)[::-1]) for qv in qg]
pts_on  = [(qv, xs + 6.0) + tuple(field(qv, xs + 6.0, DMAX)[::-1]) for qv in qg]

# ---------------------------------------------------------------- trayectorias en lazo cerrado
def closed_loop(z0, tf=40.0, tau=2e-4):
    """Conmutación muestreada sigma = x - x*: bomba ON si sigma > 0 (intervalo tau)."""
    z = np.array(z0, float); out = [z.copy()]; t = 0.0
    kw = dict(method='LSODA', rtol=1e-7, atol=1e-9)
    while t < tf:
        D = DMAX if z[0] > xs else 0.0
        h = tau if abs(z[0] - xs) < 0.5 else 0.02       # paso fino cerca de S
        s = solve_ivp(d.rhs, (t, t + h), z, args=(D, I), **kw)
        z = s.y[:, -1]; t += h; out.append(z.copy())
        if abs(z[0] - xs) < 0.05 and abs(z[1] - qs) < 0.02:
            break
    return np.array(out)

trajs = [closed_loop([3.0, 5.0, 60.0]), closed_loop([39.0, 2.3, 0.03])]   # (x0, q0, S0)

# ---------------------------------------------------------------- figura
fig, ax = plt.subplots(figsize=(5.4, 4.3))
ax.axvspan(P['KQ'], QMAX, color=C_BAND, zorder=0, lw=0)
ax.axvline(QMAX, color='#8a8f99', lw=0.9, ls=(0, (4, 3)), zorder=1)
ax.text(QMAX + 0.08, 41.6, r'$\mu = D_{\max}$', fontsize=9, color='#5a5f69', va='top', ha='left')
# borde izquierdo de la banda: q = K_Q, donde mu = 0 (a su izquierda las células no crecen)
ax.axvline(P['KQ'], color='#8a8f99', lw=0.9, ls=(0, (1.2, 2)), zorder=1)
ax.text(P['KQ'] + 0.08, 2.5, r'$\mu = 0$' + '\n' + r'($q = K_Q$)', fontsize=9, color='#5a5f69',
        va='bottom', ha='left', linespacing=1.1)

ax.set_xlim(*QLIM); ax.set_ylim(*XLIM)
fig.subplots_adjust(left=0.12, right=0.98, top=0.98, bottom=0.30)
bb = ax.get_position(); W, H = bb.width * fig.get_figwidth(), bb.height * fig.get_figheight()   # pulgadas
rq, rx, L = QLIM[1] - QLIM[0], XLIM[1] - XLIM[0], 0.22                                          # flecha de 0.22 in
def unit(arr):
    a = np.array(arr); us, vs = a[:, 2] / rq * W, a[:, 3] / rx * H; n = np.hypot(us, vs)
    return a[:, 0], a[:, 1], us / n * L * rq / W, vs / n * L * rx / H
kw = dict(angles='xy', scale_units='xy', scale=1, width=0.0040, headwidth=3.8, headlength=4.4,
          headaxislength=4.0, pivot='middle', zorder=3)
ax.quiver(*unit(pts_off), color=C_OFF, **kw)
ax.quiver(*unit(pts_on), color=C_ON, **kw)

ax.axhline(xs, color=C_S, lw=1.6, zorder=4)
ax.text(8.98, xs + 0.8, r'$\mathbf{S}: x = x^*$', color=C_S, ha='right', va='bottom', fontsize=10)

for k, T in enumerate(trajs):
    ax.plot(T[:, 1], T[:, 0], color=C_TR, lw=1.3, zorder=5)
    cut = int(np.argmax(np.abs(T[:, 0] - xs) < 0.3))          # llegada a S (antes del deslizamiento)
    R = T[:cut]
    sq, sx = R[:, 1] / (QLIM[1] - QLIM[0]), R[:, 0] / (XLIM[1] - XLIM[0])
    arc = np.concatenate([[0], np.cumsum(np.hypot(np.diff(sq), np.diff(sx)))])
    for frac in ((0.25, 0.7) if k == 0 else (0.5,)):
        i = int(np.searchsorted(arc, frac * arc[-1])); j = min(i + 5, len(R) - 1)
        ax.annotate('', xy=(R[j, 1], R[j, 0]), xytext=(R[i, 1], R[i, 0]),
                    arrowprops=dict(arrowstyle='-|>', color=C_TR, lw=1.2, mutation_scale=11), zorder=5)
    if k == 0:                                                   # sentido del deslizamiento sobre S
        q0 = T[cut, 1]
        ax.annotate('', xy=(q0 + 0.55 * (qs - q0), xs), xytext=(q0 + 0.25 * (qs - q0), xs),
                    arrowprops=dict(arrowstyle='-|>', color=C_TR, lw=1.2, mutation_scale=11), zorder=6)
    ax.plot(T[0, 1], T[0, 0], 'o', ms=4.5, mfc='white', mec=C_TR, mew=1.1, zorder=6)

ax.plot(qs, xs, 'o', ms=6.5, color='black', zorder=7)
ax.annotate(r'$(q^*, x^*)$', xy=(qs, xs), xytext=(qs + 1.15, xs - 3.6), fontsize=10,
            ha='center', arrowprops=dict(arrowstyle='-', color='black', lw=0.7, shrinkA=1, shrinkB=4), zorder=7)

ax.set_xlim(*QLIM); ax.set_ylim(*XLIM)
ax.set_xlabel(r'intracellular quota $q$ \ [$10^{-9}\,\mu\mathrm{mol}\,\mu\mathrm{m}^{-3}$]')
ax.set_ylabel(r'biomass $x$ \ [$10^{9}\,\mu\mathrm{m}^{3}\,\mathrm{L}^{-1}$]')
for sp in ('top', 'right'):
    ax.spines[sp].set_visible(False)

handles = [
    Line2D([], [], color=C_OFF, marker=r'$\rightarrow$', ms=11, lw=0, label=r'$f$ \ (pump off, $u=0$), below $\mathbf{S}$, at $S=S^*$'),
    Line2D([], [], color=C_ON, marker=r'$\rightarrow$', ms=11, lw=0, label=r'$f+g$ \ (pump on, $u=1$), above $\mathbf{S}$, at $S=S^*$'),
    Line2D([], [], color=C_S, lw=1.6, label=r'sliding surface $\mathbf{S}$'),
    Line2D([], [], color=C_TR, lw=1.3, marker='o', mfc='white', ms=4, label='closed-loop trajectories'),
    Patch(facecolor=C_BAND, edgecolor='none', label=r'intermediacy band $0<\mu(q,I_{\mathrm{opt}})<D_{\max}$'),
    Line2D([], [], color='black', marker='o', lw=0, ms=6, label=r'equilibrium $(q^*, x^*)$'),
]
fig.legend(handles=handles, loc='lower center', ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.0),
           columnspacing=1.4, handletextpad=0.5)
fig.subplots_adjust(left=0.12, right=0.98, top=0.98, bottom=0.30)
fig.savefig(OUT)
print('ok', OUT, '| q* = %.3f, x* = %.2f, q_max = %.2f, puntos de trayectoria:' % (qs, xs, QMAX), [len(T) for T in trajs])
for T in trajs:
    print('  inicio (q, x) = (%.2f, %.1f) -> final (%.3f, %.2f)' % (T[0, 1], T[0, 0], T[-1, 1], T[-1, 0]))
