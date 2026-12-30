"""Genera el diagrama de bloques SMC-GPI (Fig_1.svg), coherente con las Ecs. (15)-(18) del manuscrito:
observador GPI con entradas D(t) y x(t)+n(t), salida xi_hat (x_hat queda interno); ley compuesta
u_c = xdot* - xi_hat - K_c sign(e), e = (x + n) - x* (biomasa MEDIDA, como en la Sección 4 y en el Simulink);
modulador Delta-Sigma + bomba on/off; PBR con perturbaciones."""
import sys
W, H = 950, 330
FONT = "font-family:'Latin Modern Roman','LM Roman 10','CMU Serif',serif"
MFONT = "font-family:'Latin Modern Math','Cambria Math','STIX Two Math',serif"

def _it(ch):
    if ch == 'h': return 'ℎ'
    if 'a' <= ch <= 'z': return chr(0x1D44E + ord(ch) - 97)
    if 'A' <= ch <= 'Z': return chr(0x1D434 + ord(ch) - 65)
    return ch
def _bf(ch):
    if 'a' <= ch <= 'z': return chr(0x1D41A + ord(ch) - 97)
    if 'A' <= ch <= 'Z': return chr(0x1D400 + ord(ch) - 65)
    return ch
XIHAT = None
GREEK = {'%': '\U0001D70E', '&': '\U0001D709', '@': '\U0001D714', '$': 'Δ', '#': 'Σ'}  # sigma, xi, omega, Delta, Sigma
def M(s):
    """mini-markup: letras -> itálica matemática; '^' sombrero; "'" punto; '*' superíndice ∗; '~' espacio fino;
    '[...]' texto en redonda (p. ej. operadores)."""
    parts, run, i = [], [], 0
    def flush():
        if run: parts.append(f'<tspan style="{MFONT}">' + ''.join(run) + '</tspan>'); run.clear()
    while i < len(s):
        c = s[i]
        if c == '[':
            j = s.index(']', i); flush(); parts.append(f'<tspan style="{FONT};font-style:normal">{s[i+1:j]}</tspan>'); i = j + 1; continue
        if c == '*':
            flush(); parts.append(f'<tspan dy="-7" style="{MFONT};font-size:72%">\u2217</tspan><tspan dy="7" style="font-size:30%"> </tspan>')
        elif c == '^':
            if run and run[-1] == GREEK['&']:
                flush(); parts.append(f'<tspan dx="-7.2" dy="-1.5" style="{MFONT}">\u02c6</tspan><tspan dx="1.5" dy="1.5" style="font-size:30%"> </tspan>')
            else: run.append('\u0302')
        elif c == "'": run.append('\u0307')
        elif c == '~': run.append('\u2009')
        elif c in GREEK: run.append(GREEK[c])
        elif c == '-': run.append(' \u2212 ')
        elif c == '+': run.append(' + ')
        elif c == '=': run.append(' = ')
        elif c.isalpha(): run.append(_it(c))
        else: run.append(c)
        i += 1
    flush()
    return ''.join(parts)
def SUB(s, dy=5, size='70%', math=False):
    fam = MFONT if math else FONT
    return f'<tspan dy="{dy}" style="{fam};font-size:{size}">{s}</tspan><tspan dy="{-dy}" style="font-size:40%"> </tspan>'
def T(x, y, s, size=18, color='#000', anchor='middle', extra=''):
    return f'<text xml:space="preserve" x="{x:.1f}" y="{y:.1f}" style="{FONT};font-size:{size}px;fill:{color};text-anchor:{anchor}{extra}">{s}</text>'

# paleta (coherente con Figura 1)
C_CTRL, F_CTRL = '#c2610f', '#fdf0e1'
C_ACT,  F_ACT  = '#1f5fbf', '#e4eefc'
C_BIO,  F_BIO  = '#2e7d32', '#e6f3e7'
C_OBS,  F_OBS  = '#6a3d8f', '#f1eaf7'
C_EQ = '#b3261e'
WIRE = '#222'

o = [f'''<?xml version="1.0" encoding="UTF-8" standalone="no"?>
<!-- Figure: SMC-GPI block diagram. Generado por make_fig_block.py -->
<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" version="1.1">
<defs>''']
for nm, c in [('k', WIRE), ('r', C_EQ)]:
    o.append(f'<marker id="a_{nm}" viewBox="0 0 10 10" refX="9.2" refY="5" markerWidth="9" markerHeight="9" orient="auto" markerUnits="userSpaceOnUse"><path d="M 0,0.8 L 10,5 L 0,9.2 L 2.4,5 Z" style="fill:{c}"/></marker>')
o.append('</defs>')
o.append(f'<rect width="{W}" height="{H}" style="fill:#fff"/>')

def wire(pts, color=WIRE, arrow=True, w=1.5, id_=''):
    d = 'M ' + ' L '.join(f'{x},{y}' for x, y in pts)
    mk = f' marker-end="url(#a_{"r" if color == C_EQ else "k"})"' if arrow else ''
    return f'<path id="{id_}" d="{d}" style="fill:none;stroke:{color};stroke-width:{w};stroke-linejoin:round"{mk}/>'
def block(x0, y0, x1, y1, stroke, fill, lines, sizes=None, id_=''):
    s = [f'<g id="{id_}"><rect x="{x0}" y="{y0}" width="{x1-x0}" height="{y1-y0}" rx="7" style="fill:{fill};stroke:{stroke};stroke-width:1.6"/>']
    n = len(lines); cy = (y0 + y1)/2; sizes = sizes or [18]*n
    for k, (ln, sz) in enumerate(zip(lines, sizes)):
        s.append(T((x0+x1)/2, cy + (k - (n-1)/2)*21 + 6, ln, sz))
    s.append('</g>'); return '\n'.join(s)
def summ(cx, cy, r=13, id_=''):
    return (f'<g id="{id_}"><circle cx="{cx}" cy="{cy}" r="{r}" style="fill:#fff;stroke:{WIRE};stroke-width:1.5"/>'
            f'<path d="M {cx-r*0.7},{cy} L {cx+r*0.7},{cy} M {cx},{cy-r*0.7} L {cx},{cy+r*0.7}" style="stroke:{WIRE};stroke-width:1"/></g>')
def sign(x, y, s, size=16):
    return T(x, y, s, size, '#000', 'middle')
def dot(x, y):
    return f'<circle cx="{x}" cy="{y}" r="3.2" style="fill:{WIRE}"/>'
def group(x0, y0, x1, y1, color, label, lx, ly, anchor='start'):
    return (f'<rect x="{x0}" y="{y0}" width="{x1-x0}" height="{y1-y0}" rx="10" style="fill:none;stroke:{color};stroke-width:1.1;stroke-dasharray:6,4;stroke-opacity:0.85"/>'
            + T(lx, ly, label, 15, color, anchor, ';font-style:italic'))

Y = 135           # línea principal
r = 13
S1, S2, S3 = 175, 352, 862

# --- grupos (fondo) ---
o.append(group(143, 90, 384, 182, C_CTRL, 'Sliding mode controller', 263, 200, 'middle'))
o.append(group(400, 90, 640, 182, C_ACT, 'Binary actuation', 520, 200, 'middle'))

# --- bloques ---
o.append(block(14, 105, 120, 165, '#555', '#f4f4f4', ['Optimal', 'reference'], [17, 17], 'ref'))
o.append(block(222, 107, 318, 163, C_CTRL, F_CTRL, [M('K') + SUB('c', math=False) + M('~[sign](\u00b7)')], [18], 'switch'))
o.append(block(412, 105, 512, 165, C_ACT, F_ACT, [M('$#'), 'modulator'], [18, 16], 'deltasigma'))
o.append(block(540, 105, 628, 165, C_ACT, F_ACT, ['On/off', 'pump'], [17, 17], 'pump'))
o.append(block(682, 103, 800, 167, C_BIO, F_BIO, ['Photobioreactor', '(Droop model)'], [16, 15], 'pbr'))
o.append(block(560, 232, 790, 300, C_OBS, F_OBS, ['GPI observer', 'bandwidth ' + M('@') + SUB('o', math=False)], [18, 15], 'gpi'))

# --- sumadores ---
for cx, nm in [(S1, 's1'), (S2, 's2'), (S3, 's3')]:
    o.append(summ(cx, Y, r, nm))

# --- cableado principal ---
o.append(wire([(120, Y), (S1-r, Y)], id_='w-xref'))
o.append(sign(S1-r-7, Y+18, '−'))
o.append(T(142, Y-9, M('x*'), 17))
o.append(wire([(S1+r, Y), (222, Y)], id_='w-e'))
o.append(T(200, Y-9, M('e'), 17))
o.append(wire([(318, Y), (S2-r, Y)], id_='w-sw'))
o.append(sign(S2-r-7, Y+18, '−'))
o.append(wire([(S2+r, Y), (412, Y)], id_='w-uc'))
o.append(T(386, Y-9, M('u') + SUB('c', math=False), 17))
o.append(wire([(512, Y), (540, Y)], id_='w-u'))
o.append(wire([(628, Y), (682, Y)], id_='w-D'))
o.append(T(658, Y-9, M('D'), 17))
o.append(wire([(800, Y), (S3-r, Y)], id_='w-x'))
o.append(T(831, Y-9, M('x'), 17))
o.append(wire([(S3+r, Y), (944, Y)], id_='w-y'))

# referencia derivada (ruta superior, parte de u_eq)
o.append(wire([(67, 105), (67, 52), (S2, 52), (S2, Y-r)], C_EQ, id_='w-xdot'))
o.append(T(210, 45, M("x'*") , 17, C_EQ))
o.append(sign(S2-10, Y-r-5, '+'))

# perturbaciones y ruido
o.append(wire([(741, 52), (741, 103)], id_='w-dist'))
o.append(T(741, 24, M('I') + SUB('in', math=False) + ', ' + M('S') + SUB('in', math=False) + ', uncertainties,', 15))
o.append(T(741, 42, 'faults', 15))
o.append(wire([(S3, 70), (S3, Y-r)], id_='w-noise'))
o.append(T(S3, 62, M('n'), 17))
o.append(sign(S3+11, Y-r-5, '+'))
o.append(sign(S3-r-7, Y+18, '+'))

# --- observador ---
o.append(dot(658, Y))
o.append(wire([(658, Y), (658, 232)], id_='w-Dobs'))
o.append(dot(905, Y))
o.append(wire([(905, Y), (905, 266), (790, 266)], id_='w-yobs'))
# la medición también va al comparador: e = (x + n) - x*
o.append(dot(905, 266))
o.append(wire([(905, 266), (905, 316), (S1, 316), (S1, Y+r)], id_='w-ymeas'))
o.append(T(470, 309, M('x+n'), 16))
o.append(T(924, Y-9, M('x+n'), 16))
# salidas del observador
o.append(wire([(560, 250), (S2, 250), (S2, Y+r)], C_EQ, id_='w-xihat'))
o.append(T(470, 243, M('&^'), 18, C_EQ))
o.append(sign(S2+11, Y+r+15, '−'))
o.append(sign(S1+11, Y+r+15, '+'))
# etiqueta del control equivalente estimado
o.append(T(362, 222, M('u^') + SUB('eq', math=False) + M('=x\'*-&^'), 16, C_EQ, 'start'))

o.append('</svg>')
open(sys.argv[1] if len(sys.argv) > 1 else 'Fig_1.svg', 'w', encoding='utf-8').write('\n'.join(o))
print('ok')
