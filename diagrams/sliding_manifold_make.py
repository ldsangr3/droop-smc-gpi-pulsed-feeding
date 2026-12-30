"""Genera Figure 1 (sliding_manifold.svg): superficie de deslizamiento S, plano tangente T_x S,
campos f (bomba apagada) y f+g (bomba encendida) y velocidad de deslizamiento f + g u_eq.
Geometría 3D real proyectada en axonometría; el plano es exactamente tangente en x."""
import numpy as np, sys

# ---------------- proyección ----------------
AZ, EL = np.radians(-32), np.radians(24)
def P(p, s=62.0, ox=300.0, oy=215.0):
    X, Y, Z = p
    x1 = X*np.cos(AZ) - Y*np.sin(AZ)
    y1 = X*np.sin(AZ) + Y*np.cos(AZ)
    sx = x1
    sy = -(Z*np.cos(EL) - y1*np.sin(EL))
    return ox + s*sx, oy + s*sy

# superficie S: Z = h(X,Y) (silla suave); x0 en el origen, plano tangente Z = 0
h = lambda X, Y: 0.075*X**2 - 0.10*Y**2
XR, YR = (-3.0, 3.0), (-1.9, 1.9)

def path(pts, close=False):
    d = 'M ' + ' L '.join(f'{x:.2f},{y:.2f}' for x, y in pts)
    return d + (' Z' if close else '')

def edge(X0, X1, Y0, Y1, n=60):
    t = np.linspace(0, 1, n)
    Xs, Ys = X0 + (X1-X0)*t, Y0 + (Y1-Y0)*t
    return [P((a, b, h(a, b))) for a, b in zip(Xs, Ys)]

(xa, xb), (ya, yb) = XR, YR
outline = edge(xa, xb, ya, ya) + edge(xb, xb, ya, yb)[1:] + edge(xb, xa, yb, yb)[1:] + edge(xa, xa, yb, ya)[1:]
mesh = []
for Y in np.linspace(ya, yb, 7)[1:-1]:
    mesh.append(path(edge(xa, xb, Y, Y)))
for X in np.linspace(xa, xb, 9)[1:-1]:
    mesh.append(path(edge(X, X, ya, yb)))

# plano tangente en x0 (Z=0)
x0 = np.array([0.0, 0.0, 0.0])
TP = [P((-1.65, -1.15, 0)), P((1.65, -1.15, 0)), P((1.65, 1.15, 0)), P((-1.65, 1.15, 0))]

# campos vectoriales en x0 (elegidos para u_eq = c1/(c1+c2) = 0.4)
f   = np.array([0.95, -0.55, 1.00])   # bomba apagada: crecimiento, sigma aumenta
fg  = np.array([0.35,  0.85, -1.50])  # bomba encendida: dilución, sigma disminuye
ueq = f[2]/(f[2]-fg[2])
feq = (1-ueq)*f + ueq*fg               # tangente a S
assert abs(feq[2]) < 1e-12

# trayectoria: fase de alcance (debajo de S, bomba apagada) + chattering a lo largo de S
traj_reach = [(-2.9+1.4*t, 0.15*(1-t), h(-2.9+1.4*t, 0.15*(1-t)) - 1.4*(1-t)**1.5) for t in np.linspace(0, 1, 40)]
zig = []
for k, t in enumerate(np.linspace(0, 1, 17)):
    X, Y = -1.5 + 1.38*t, 0.0
    a = 0.0 if k == 0 else (0.075 if k % 2 else -0.075)
    zig.append((X, Y, h(X, Y) + a))

C_ON, C_OFF, C_EQ, C_S, C_TP = '#1f5fbf', '#2e7d32', '#b3261e', '#3a3a3a', '#7a7a7a'
FONT = "font-family:'Latin Modern Roman','LM Roman 10','CMU Serif',serif"

def arrow(a, b, color, w=2.0, mid=None, dash=None, id_=''):
    (x1, y1), (x2, y2) = P(a), P(b)
    st = f'stroke:{color};stroke-width:{w};fill:none;stroke-linecap:round'
    if dash: st += f';stroke-dasharray:{dash}'
    return f'<path id="{id_}" d="M {x1:.2f},{y1:.2f} L {x2:.2f},{y2:.2f}" style="{st}" marker-end="url(#ah_{mid})"/>'

def T(x, y, s, size=17, color='#000', anchor='start', extra=''):
    return f'<text x="{x:.1f}" y="{y:.1f}" style="{FONT};font-size:{size}px;fill:{color};text-anchor:{anchor}{extra}">{s}</text>'

MFONT = "font-family:'Latin Modern Math','Cambria Math','STIX Two Math',serif"
def _it(ch):
    if ch == 'h': return 'ℎ'
    if 'a' <= ch <= 'z': return chr(0x1D44E + ord(ch) - 97)
    if 'A' <= ch <= 'Z': return chr(0x1D434 + ord(ch) - 65)
    return {'s': ch}.get(ch, ch)
def _bf(ch):
    if 'a' <= ch <= 'z': return chr(0x1D41A + ord(ch) - 97)
    if 'A' <= ch <= 'Z': return chr(0x1D400 + ord(ch) - 65)
    return ch
def M(s):
    """mini-markup: letras -> itálica matemática; *x -> negrita; '~' -> espacio fino; '%' -> sigma."""
    o, i = [], 0
    while i < len(s):
        c = s[i]
        if c == '*': o.append(_bf(s[i+1])); i += 2; continue
        if c == '%': o.append('\U0001D70E')
        elif c == '~': o.append(' ')
        elif c == '>': o.append(' &gt; ')
        elif c == '<': o.append(' &lt; ')
        elif c == '+': o.append(' + ')
        elif c == '=': o.append(' = ')
        elif c.isalpha(): o.append(_it(c))
        else: o.append(c)
        i += 1
    return f'<tspan style="{MFONT}">' + ''.join(o) + '</tspan>'
def SUB(s, dy=5, size='70%'):
    return f'<tspan dy="{dy}" style="{MFONT};font-size:{size}">{s}</tspan><tspan dy="{-dy}" style="font-size:40%"> </tspan>'
def SUP(s, dy=-8, size='70%'):
    return f'<tspan dy="{dy}" style="{MFONT};font-size:{size}">{s}</tspan>'

out = []
out.append(f'''<?xml version="1.0" encoding="UTF-8" standalone="no"?>
<!-- Figure 1 - Sliding surface, tangent plane and Filippov construction. Generado por make_fig1.py -->
<svg xmlns="http://www.w3.org/2000/svg" width="600" height="420" viewBox="0 0 600 420" version="1.1">
<defs>''')
for nm, c in [('on', C_ON), ('off', C_OFF), ('eq', C_EQ), ('tr', '#555')]:
    out.append(f'<marker id="ah_{nm}" viewBox="0 0 10 10" refX="8.6" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse" markerUnits="userSpaceOnUse"><path d="M 0,0.6 L 10,5 L 0,9.4 L 2.6,5 Z" style="fill:{c};stroke:none"/></marker>')
out.append('</defs>')
out.append('<rect width="600" height="420" style="fill:#ffffff"/>')

# --- capa inferior: lo que está debajo de S (sigma < 0) ---
out.append('<g id="below-S">')
tail_f = x0 - 1.25*f
out.append(arrow(tail_f, x0 - 0.06*f, C_OFF, 2.4, 'off', id_='vec-f'))
out.append(f'<path id="reaching" d="{path([P(p) for p in traj_reach])}" style="stroke:#555;stroke-width:1.2;fill:none"/>')
out.append('</g>')

# --- superficie S translúcida ---
out.append('<g id="surface-S">')
out.append(f'<path d="{path(outline, True)}" style="fill:#e3e9f2;fill-opacity:0.78;stroke:none"/>')
for d in mesh:
    out.append(f'<path d="{d}" style="stroke:#9aa7b8;stroke-width:0.6;fill:none;stroke-opacity:0.8"/>')
out.append(f'<path d="{path(outline, True)}" style="fill:none;stroke:{C_S};stroke-width:1.6;stroke-linejoin:round"/>')
out.append('</g>')

# --- plano tangente ---
out.append('<g id="tangent-plane">')
out.append(f'<path d="{path(TP, True)}" style="fill:#ffffff;fill-opacity:0.35;stroke:{C_TP};stroke-width:1.2;stroke-dasharray:6,3"/>')
out.append('</g>')

# --- capa superior: sigma > 0, deslizamiento ---
out.append('<g id="above-S">')
out.append(f'<path id="sliding" d="{path([P(p) for p in zig])}" style="stroke:#555;stroke-width:1.1;fill:none;stroke-linejoin:round"/>')
tail_fg = x0 - 1.05*fg
out.append(arrow(tail_fg, x0 - 0.05*fg, C_ON, 2.4, 'on', id_='vec-fg'))
out.append(arrow(x0, 1.55*feq, C_EQ, 2.8, 'eq', id_='vec-feq'))
px, py = P(x0)
out.append(f'<circle cx="{px:.2f}" cy="{py:.2f}" r="3.4" style="fill:#000"/>')
out.append('</g>')

# --- etiquetas ---
out.append('<g id="labels">')
out.append(T(30, 40, M('ℝ') + SUP(_it('n')), 22))
# regiones
out.append(T(575, 34, M('%(*x)>0'), 18, '#000', 'end'))
out.append(T(575, 56, M('u=1') + '  (pump ON)', 16, C_ON, 'end'))
out.append(T(25, 380, M('%(*x)<0'), 18))
out.append(T(25, 402, M('u=0') + '  (pump OFF)', 16, C_OFF))
# vectores
tx, ty = P(tail_fg)
out.append(T(tx+8, ty-8, M('f(*x)+g(*x)'), 18, C_ON))
tx, ty = P(tail_f)
out.append(T(tx+12, ty+14, M('f(*x)'), 18, C_OFF))
ex, ey = P(1.55*feq)
out.append(T(ex-4, ey-12, M('f(*x)+g(*x)~u') + SUB('eq'), 18, C_EQ, extra=';paint-order:stroke;stroke:#ffffff;stroke-width:4.5px;stroke-linejoin:round;stroke-opacity:0.9'))
# punto, plano y superficie
out.append(T(px+4, py+24, M('*x'), 18, '#000', 'middle', extra=';paint-order:stroke;stroke:#ffffff;stroke-width:4.5px;stroke-linejoin:round;stroke-opacity:0.9'))
tpx, tpy = TP[0]
out.append(f'<path id="leader-TxS" d="M {tpx-8:.1f},{tpy-12:.1f} L {tpx-1:.1f},{tpy-2:.1f}" style="stroke:#555;stroke-width:0.9;fill:none"/>')
out.append(T(tpx-4, tpy-16, M('T') + SUB(_bf('x')) + M('*S'), 18, '#555', 'end', extra=';paint-order:stroke;stroke:#ffffff;stroke-width:4.5px;stroke-linejoin:round;stroke-opacity:0.9'))
sx_, sy_ = P((xb, ya*0.15, h(xb, ya*0.15)))
out.append(T(sx_+12, sy_+6, M('*S'), 20, C_S))
out.append('</g>')
out.append('</svg>')
open(sys.argv[1] if len(sys.argv) > 1 else 'sliding_manifold.svg', 'w', encoding='utf-8').write('\n'.join(out))
print('u_eq =', round(ueq, 3), ' feq =', feq.round(3))
