"""Figura 4 del manuscrito: región de existencia del régimen deslizante en el plano (q, I_in).

- Mapa de color: tasa específica de crecimiento mu(q, I_in) del modelo de Droop, solo en el dominio
  físico q >= K_Q (mu >= 0).
- El régimen deslizante existe donde se cumple la condición de intermediacia 0 < mu < D_max.
  Se raya únicamente la zona donde falla (mu >= D_max), delimitada por el contorno rojo mu = D_max.
- Línea punteada: I_opt = sqrt(K_sI K_iI). Punto: operación óptima (q*, I_opt).
D_max = 1 day^-1 (= mu_max/2), el mismo valor de la Figura 3 (actuador con la falla del 50 %).

Uso:  python fig_droop_existence_region.py  [ruta_salida.pdf]
Requiere numpy, scipy, matplotlib y LaTeX (tipografía Palatino, como el paper).
"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import droop as d

OUT = sys.argv[1] if len(sys.argv) > 1 else 'droop_existence_region.pdf'
DMAX = 1.0
P, IOPT = d.P, d.I_OPT
Dst, (xs, qs, Ss) = d.optimal_point()
C_S, C_PT = '#b3261e', '#000000'

plt.rcParams.update({
    'text.usetex': True,
    'text.latex.preamble': r'\usepackage{mathpazo}\usepackage{amsmath}',
    'font.family': 'serif', 'font.size': 10, 'axes.labelsize': 10,
    'xtick.labelsize': 9, 'ytick.labelsize': 9, 'legend.fontsize': 9,
    'axes.linewidth': 0.8, 'hatch.linewidth': 0.6,
})

q = np.linspace(P['KQ'], 12.0, 500)
I = np.linspace(0.0, 2200.0, 500)
Q, II = np.meshgrid(q, I)
MU = d.mu(Q, II)
mumax_eff = P['mumax'] * d.muI(IOPT)

fig, ax = plt.subplots(figsize=(5.4, 4.3))
pc = ax.pcolormesh(Q, II, MU, cmap='YlGn', vmin=0.0, vmax=mumax_eff, shading='auto', rasterized=True)

# isolíneas finas de mu
cs = ax.contour(Q, II, MU, levels=[0.25, 0.5, 0.75], colors='#4d5a4d', linewidths=0.5, alpha=0.8)
ax.clabel(cs, fmt=lambda v: r'$%.2f$' % v, fontsize=8, inline=True, inline_spacing=3,
          manual=[(2.33, 1400), (3.28, 1400), (5.59, 1400)])

# zona sin deslizamiento (mu >= D_max): rayado + contorno rojo
ax.contourf(Q, II, MU, levels=[DMAX, 10.0], colors='none', hatches=['////'])
for coll in ax.collections[-1:]:
    try:
        coll.set_edgecolor('#7a1f19'); coll.set_linewidth(0.0)
    except Exception:
        pass
ax.contour(Q, II, MU, levels=[DMAX], colors=C_S, linewidths=1.6)

# I_opt y punto de operación
ax.axhline(IOPT, color='#333333', lw=0.9, ls=(0, (1.5, 2)))
ax.plot(qs, IOPT, 'o', color=C_PT, ms=6, zorder=5)
ax.annotate(r'$(q^*, I_{\mathrm{opt}})$', xy=(qs, IOPT), xytext=(qs + 0.9, IOPT + 330), fontsize=10,
            ha='center', arrowprops=dict(arrowstyle='-', color='black', lw=0.7, shrinkA=1, shrinkB=4))
ax.text(1.95, IOPT + 35, r'$I_{\mathrm{opt}}$', ha='left', va='bottom', fontsize=10, color='#333333')

ax.set_xlim(P['KQ'], 12.0); ax.set_ylim(0, 2200)
ax.set_xlabel(r'intracellular quota $q$ \ [$10^{-9}\,\mu\mathrm{mol}\,\mu\mathrm{m}^{-3}$]')
ax.set_ylabel(r'incident light $I_{\mathrm{in}}$ \ [$\mu\mathrm{mol}\,\mathrm{m}^{-2}\,\mathrm{s}^{-1}$]')
ax.set_xticks([2, 4, 6, 8, 10, 12])

cb = fig.colorbar(pc, ax=ax, pad=0.02, fraction=0.05)
cb.set_label(r'specific growth rate $\mu(q, I_{\mathrm{in}})$ \ [day$^{-1}$]')
cb.ax.axhline(DMAX, color=C_S, lw=1.6)

handles = [
    Patch(facecolor='white', edgecolor='#7a1f19', hatch='////', lw=0.0,
          label=r'no sliding regime: $\mu \geq D_{\max}$'),
    Line2D([], [], color=C_S, lw=1.6, label=r'boundary $\mu = D_{\max}$'),
    Line2D([], [], color='#4d5a4d', lw=0.5, label=r'isolines of $\mu$ [day$^{-1}$]'),
    Line2D([], [], color='#333333', lw=0.9, ls=(0, (1.5, 2)), label=r'optimal light $I_{\mathrm{opt}}$'),
    Line2D([], [], color=C_PT, marker='o', lw=0, ms=6, label=r'operating point $(q^*, I_{\mathrm{opt}})$'),
]
fig.legend(handles=handles, loc='lower center', ncol=2, frameon=False, bbox_to_anchor=(0.47, 0.0),
           columnspacing=1.4, handletextpad=0.6)
fig.subplots_adjust(left=0.13, right=0.93, top=0.98, bottom=0.30)
fig.savefig(OUT, dpi=300)
print('ok', OUT, '| mu_max*mu_I(I_opt) = %.3f, q* = %.3f, mu(q*,I_opt) = %.3f' % (mumax_eff, qs, d.mu(qs, IOPT)))
