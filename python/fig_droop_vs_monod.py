"""Figura del manuscrito (Sección 5.2): Droop frente a Monod bajo alimentación por pulsos.

Une las antiguas figuras del ciclo de alimentación y del escalado con el periodo en una sola,
de tres paneles, con el estilo de figures_paper.py (Palatino vía LaTeX; Droop violeta, Monod naranja):
  (a) dos ciclos de alimentación (T = 0.1 día, D_max = 20 día^-1, dilución media D*): tasa de
      crecimiento relativa a D*, con los pulsos de la bomba sombreados;
  (b) oscilación pico a pico de la tasa de crecimiento frente al periodo T;
  (c) pérdida de productividad respecto de la alimentación continua frente a T.
Análisis de referencia con luz constante en I_opt.

Entradas (junto a este archivo): droop.py y sweep.json (de sweep.py).
Uso:  python fig_droop_vs_monod.py [carpeta_salida]   -> fig_droop_vs_monod.pdf
"""
import sys, json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import droop as d

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
C_DROOP, C_MONOD = '#6a4ce2', '#e0611d'
C_PUMP = '#1f5fbf'
INK2, GRID = '#6b6b6b', '#e8e8e8'
plt.rcParams.update({
    'text.usetex': True,
    'text.latex.preamble': r'\usepackage{mathpazo}\usepackage{amsmath}',
    'font.family': 'serif', 'font.size': 10, 'axes.labelsize': 10, 'legend.fontsize': 9,
    'xtick.labelsize': 9, 'ytick.labelsize': 9, 'axes.linewidth': 0.8,
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6,
    'lines.linewidth': 1.6, 'legend.frameon': False,
})
D, z = d.optimal_point()
m = d.monod_params(D, z)


def panel(ax, s):
    ax.set_title(r'\textbf{(%s)}' % s, loc='left', fontsize=10, pad=4)


# ------------------------------------------------------------ (a) dos ciclos de alimentación
T, Dmax = 0.1, 20.0
o, t, Z = d.orbit_stats(T, Dmax, D)                      # órbita periódica de Droop
om = d.monod_orbit_stats(T, Dmax, D, m)                  # y de Monod (mismo estado estacionario)
ton = D*T/Dmax                                           # duración de cada pulso
kw = dict(method='Radau', rtol=1e-10, atol=1e-12)
zz = np.array([om['x_mean'], om['S_mean']])
for _ in range(300):                                     # converger a la órbita de Monod
    s1 = solve_ivp(d.rhs_monod, (0, ton), zz, args=(Dmax, m), jac=d.jac_monod, **kw)
    s2 = solve_ivp(d.rhs_monod, (ton, T), s1.y[:, -1], args=(0.0, m), jac=d.jac_monod, **kw)
    zz = s2.y[:, -1]
s1 = solve_ivp(d.rhs_monod, (0, ton), zz, args=(Dmax, m), jac=d.jac_monod, dense_output=True, **kw)
s2 = solve_ivp(d.rhs_monod, (ton, T), s1.y[:, -1], args=(0.0, m), jac=d.jac_monod, dense_output=True, **kw)
t1 = np.linspace(0, ton, 2000); t2 = np.linspace(ton, T, 4000)
tm = np.concatenate([t1, t2]); Zm = np.concatenate([s1.sol(t1), s2.sol(t2)], axis=1)
mu_d = d.mu(Z[1], d.I_OPT)
mu_m = m['mum']*Zm[1]/(Zm[1] + m['K'])
mn = 24*60
tt = np.concatenate([t, t + T]); ttm = np.concatenate([tm, tm + T])
pp_d, pp_m = 100*np.ptp(mu_d)/D, 100*np.ptp(mu_m)/D

fig = plt.figure(figsize=(7.0, 4.4))                    # alto limitado para que el float quepa en una página
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.0], left=0.09, right=0.98, top=0.95, bottom=0.19,
                      hspace=0.62, wspace=0.32)
axA = fig.add_subplot(gs[0, :]); axB = fig.add_subplot(gs[1, 0]); axC = fig.add_subplot(gs[1, 1])
for k in range(2):                                       # pulsos de la bomba, sombreados
    axA.axvspan(k*T*mn, (k*T + ton)*mn, color=C_PUMP, alpha=0.18, lw=0)
axA.plot(tt*mn, np.tile(mu_d, 2)/D, color=C_DROOP)
axA.plot(ttm*mn, np.tile(mu_m, 2)/D, color=C_MONOD, ls=(0, (5, 2.5)))
axA.axhline(1, color=INK2, lw=0.8, ls=(0, (1.5, 2)))
axA.set_xlim(0, 2*T*mn); axA.set_ylim(-0.1, 2.35)
axA.set_ylabel(r'$\mu(t)/D^*$')
axA.set_xlabel(r'time \ [min] \ (two feeding cycles, $T = 0.1$ day)')
axA.text(226, 1.14, r'Droop: %.1f\,\%%' % pp_d, color=C_DROOP, fontsize=9)
axA.text(14, 2.07, r'Monod: %.0f\,\%%' % pp_m, color=C_MONOD, fontsize=9)
panel(axA, 'a')

# ------------------------------------------------------------ (b, c) escalado con el periodo
R = json.load(open(HERE / 'sweep.json'))
Ts = np.array([r['T'] for r in R])
series = [(axB, 'droop_mu_rel', 'monod_mu_rel', r'growth-rate swing \ $\Delta\mu/D^*$ \ [\%]', 'b'),
          (axC, 'droop_pen', 'monod_pen', r'productivity loss \ [\%]', 'c')]
vals = {}
for ax, kd, km, yl, lab in series:
    yd = 100*np.array([r[kd] for r in R]); ym = 100*np.array([r[km] for r in R])
    vals[kd], vals[km] = yd, ym
    ax.loglog(Ts, yd, 'o-', color=C_DROOP, ms=4)
    ax.loglog(Ts, ym, 's', ls=(0, (5, 2.5)), color=C_MONOD, ms=4)
    i = np.argmin(abs(Ts - 0.1))
    Tg = Ts[Ts >= 0.009]                                 # guía de pendiente 1 (desplazada) donde Droop es ∝ T;
    g = yd[i]*Tg/Ts[i]*0.35                              # por debajo de 0.01 día el polo del sustrato la curva
    ax.loglog(Tg, g, color=INK2, lw=0.9, ls=(0, (1.5, 2)))
    ax.text(Tg[1], g[1]*0.42, r'$\propto T$', color=INK2, fontsize=9)
    ax.axvline(0.1, color=INK2, lw=0.6, ls=(0, (1.5, 2)))
    off, ha = ((-7, 6), 'right') if lab == 'b' else ((9, -13), 'left')   # lejos de la guía punteada
    ax.annotate(r'%.1f\,\%%' % yd[i], xy=(Ts[i], yd[i]), xytext=off, textcoords='offset points',
                ha=ha, fontsize=9, color=C_DROOP)
    ax.annotate(r'%.0f\,\%%' % ym[i] if ym[i] > 10 else r'%.1f\,\%%' % ym[i], xy=(Ts[i], ym[i]),
                xytext=(-5, 6), textcoords='offset points', ha='right', fontsize=9, color=C_MONOD)
    ax.set_xlabel(r'pulse period $T$ \ [day]'); ax.set_ylabel(yl)
    panel(ax, lab)

h = [Line2D([], [], color=C_DROOP, marker='o', ms=4, label='Droop (storage)'),
     Line2D([], [], color=C_MONOD, marker='s', ms=4, ls=(0, (5, 2.5)), label='Monod (no storage)'),
     Patch(facecolor=C_PUMP, alpha=0.18, edgecolor='none', label='pump on'),
     Line2D([], [], color=INK2, lw=0.9, ls=(0, (1.5, 2)), label=r'slope 1 ($\propto T$)')]
fig.legend(handles=h, loc='lower center', ncol=4, bbox_to_anchor=(0.53, 0.0), columnspacing=1.4)
fig.savefig(OUT / 'fig_droop_vs_monod.pdf')
plt.close(fig)

# ------------------------------------------------------------ cifras que cita el texto
iT = {Tv: int(np.argmin(abs(Ts - Tv))) for Tv in (0.01, 0.1, 1.0)}
print('pulso: %.2f min | (a) oscilación de mu: Droop %.1f %%, Monod %.0f %%' % (ton*mn, pp_d, pp_m))
for Tv, i in iT.items():
    print('T = %-5g día: oscilación Droop %.2f %%, Monod %.0f %% | pérdida de productividad Droop %.2f %%, Monod %.2f %%'
          % (Ts[i], vals['droop_mu_rel'][i], vals['monod_mu_rel'][i], vals['droop_pen'][i], vals['monod_pen'][i]))
