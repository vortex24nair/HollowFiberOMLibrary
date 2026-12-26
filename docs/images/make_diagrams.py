"""Regenerate the README diagrams (SVG). Original drawings for this library, no third-party artwork.
python3 make_diagrams.py   ->  module_anatomy.svg, fiber_transport.svg, flow_patterns.svg,
                               bundle_cross_section.svg, library_structure.svg"""
import math, os, random
HERE = os.path.dirname(os.path.abspath(__file__))
FONT = "font-family='Helvetica, Arial, sans-serif'"
INK, SEC, MUTED = '#191919', '#555555', '#8a8a8a'
LUMEN, SHELL, HEAT = '#257de0', '#f47230', '#ec4647'
FIB, FIB_EDGE, POT = '#f2b84b', '#b07d1e', '#ead9ae'


def svg(w, h, body, title):
    return (f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {w} {h}' width='{w}' height='{h}' {FONT}>"
            f"<title>{title}</title>"
            "<defs>"
            "<marker id='aL' viewBox='0 0 10 10' refX='8' refY='5' markerWidth='12' markerHeight='12' markerUnits='userSpaceOnUse' orient='auto-start-reverse'>"
            f"<path d='M0,0 L10,5 L0,10 z' fill='{LUMEN}'/></marker>"
            "<marker id='aS' viewBox='0 0 10 10' refX='8' refY='5' markerWidth='12' markerHeight='12' markerUnits='userSpaceOnUse' orient='auto-start-reverse'>"
            f"<path d='M0,0 L10,5 L0,10 z' fill='{SHELL}'/></marker>"
            "<marker id='aH' viewBox='0 0 10 10' refX='8' refY='5' markerWidth='11' markerHeight='11' markerUnits='userSpaceOnUse' orient='auto-start-reverse'>"
            f"<path d='M0,0 L10,5 L0,10 z' fill='{HEAT}'/></marker>"
            "<marker id='aK' viewBox='0 0 10 10' refX='8' refY='5' markerWidth='9' markerHeight='9' markerUnits='userSpaceOnUse' orient='auto-start-reverse'>"
            f"<path d='M0,0 L10,5 L0,10 z' fill='{SEC}'/></marker>"
            "<marker id='dim' viewBox='0 0 10 10' refX='9' refY='5' markerWidth='9' markerHeight='9' markerUnits='userSpaceOnUse' orient='auto-start-reverse'>"
            f"<path d='M0,1 L9,5 L0,9' fill='none' stroke='{SEC}' stroke-width='1.4'/></marker>"
            "<linearGradient id='shellG' x1='0' y1='0' x2='0' y2='1'>"
            "<stop offset='0' stop-color='#c9d3dc'/><stop offset='0.35' stop-color='#f4f7fa'/><stop offset='1' stop-color='#b9c5d0'/></linearGradient>"
            "<linearGradient id='capG' x1='0' y1='0' x2='0' y2='1'>"
            "<stop offset='0' stop-color='#8d98a3'/><stop offset='0.4' stop-color='#c4ccd4'/><stop offset='1' stop-color='#7d8893'/></linearGradient>"
            "<pattern id='pores' width='7' height='7' patternUnits='userSpaceOnUse'>"
            "<rect width='7' height='7' fill='#d9d9d9'/><circle cx='2' cy='2' r='1.3' fill='#ffffff'/><circle cx='5.5' cy='5.2' r='1' fill='#ffffff'/></pattern>"
            "<pattern id='hatch' width='8' height='8' patternUnits='userSpaceOnUse' patternTransform='rotate(45)'>"
            "<rect width='8' height='8' fill='#eeeeee'/><line x1='0' y1='0' x2='0' y2='8' stroke='#bdbdbd' stroke-width='2'/></pattern>"
            "</defs>"
            f"<rect x='0' y='0' width='{w}' height='{h}' rx='14' fill='#ffffff'/>{body}</svg>")


def text(x, y, s, size=13, color=INK, anchor='start', weight='normal', style='normal', halo=False):
    h = " stroke='#ffffff' stroke-width='4' stroke-linejoin='round' paint-order='stroke'" if halo else ''
    return (f"<text x='{x}' y='{y}' font-size='{size}' fill='{color}' text-anchor='{anchor}' font-weight='{weight}' "
            f"font-style='{style}'{h}>{s}</text>")


def line(x1, y1, x2, y2, color=SEC, w=1.2, dash=None, marker=None, marker_start=None):
    d = f" stroke-dasharray='{dash}'" if dash else ''
    m = f" marker-end='url(#{marker})'" if marker else ''
    ms = f" marker-start='url(#{marker_start})'" if marker_start else ''
    return f"<line x1='{x1}' y1='{y1}' x2='{x2}' y2='{y2}' stroke='{color}' stroke-width='{w}'{d}{m}{ms}/>"


def path(d, color, w=2.5, marker=None, fill='none', dash=None, opacity=1):
    m = f" marker-end='url(#{marker})'" if marker else ''
    ds = f" stroke-dasharray='{dash}'" if dash else ''
    return f"<path d='{d}' fill='{fill}' stroke='{color}' stroke-width='{w}' stroke-linecap='round'{m}{ds} opacity='{opacity}'/>"


def label(x, y, s, tx, ty, anchor='start', size=13):
    """Text at (tx, ty) with a leader line to the point (x, y)."""
    return line(tx + (0 if anchor == 'start' else 0), ty - 4, x, y, SEC, 1) + f"<circle cx='{x}' cy='{y}' r='2.2' fill='{SEC}'/>" + \
        text(tx, ty, s, size, INK, anchor)


def module(x0, x1, yc, h, nfib=7, ports='counter', zones=True, cap=55):
    """Side view of a module: headers, tube sheets, shell, fibers, shell ports."""
    y0, y1 = yc - h / 2, yc + h / 2
    s = []
    s.append(f"<rect x='{x0 - cap}' y='{y0 + 12}' width='{cap + 20}' height='{h - 24}' rx='22' fill='url(#capG)' stroke='#5f6a74'/>")
    s.append(f"<rect x='{x1 - 20}' y='{y0 + 12}' width='{cap + 20}' height='{h - 24}' rx='22' fill='url(#capG)' stroke='#5f6a74'/>")
    s.append(f"<rect x='{x0}' y='{y0}' width='{x1 - x0}' height='{h}' rx='14' fill='url(#shellG)' stroke='#5f6a74' stroke-width='1.5'/>")
    tw = 34
    s.append(f"<rect x='{x0}' y='{y0}' width='{tw}' height='{h}' fill='{POT}' stroke='#9c8a5a'/>")
    s.append(f"<rect x='{x1 - tw}' y='{y0}' width='{tw}' height='{h}' fill='{POT}' stroke='#9c8a5a'/>")
    gap = h / (nfib + 1)
    for i in range(nfib):
        y = y0 + gap * (i + 1)
        s.append(f"<rect x='{x0}' y='{y - 4.5}' width='{x1 - x0}' height='9' rx='4.5' fill='{FIB}' stroke='{FIB_EDGE}' stroke-width='0.8'/>")
        s.append(line(x0 + 2, y, x1 - 2, y, '#fff2cf', 3))
    return '\n'.join(s), y0, y1, gap


# ----------------------------------------------------------------------------------------- 1. anatomy
def anatomy():
    W, H = 1000, 540
    b = [text(28, 40, 'Anatomy of a hollow fiber module', 21, INK, weight='bold'),
         text(28, 64, 'Thousands of thin porous or dense tubes (fibers) are potted at both ends inside a shell. '
              'One stream flows inside the fibers, the other outside.', 13, SEC)]
    x0, x1, yc, h = 230, 790, 255, 150
    m, y0, y1, gap = module(x0, x1, yc, h)
    b.append(m)
    # end zones (translucent overlay)
    for zx in (x0 + 34, x1 - 34 - 92):
        b.append(f"<rect x='{zx}' y='{y0}' width='92' height='{h}' fill='{SHELL}' opacity='0.16'/>")
    # shell ports: inlet top right, outlet bottom left (counter-current to the lumen stream)
    b.append(f"<rect x='{x1 - 95}' y='{y0 - 38}' width='30' height='38' fill='url(#capG)' stroke='#5f6a74'/>")
    b.append(f"<rect x='{x0 + 65}' y='{y1}' width='30' height='38' fill='url(#capG)' stroke='#5f6a74'/>")
    # lumen nozzles
    b.append(f"<rect x='{x0 - 95}' y='{yc - 13}' width='42' height='26' fill='url(#capG)' stroke='#5f6a74'/>")
    b.append(f"<rect x='{x1 + 53}' y='{yc - 13}' width='42' height='26' fill='url(#capG)' stroke='#5f6a74'/>")
    # lumen arrows
    b.append(line(x0 - 175, yc, x0 - 100, yc, LUMEN, 4, marker='aL'))
    b.append(line(x1 + 100, yc, x1 + 175, yc, LUMEN, 4, marker='aL'))
    b.append(text(x0 - 178, yc - 18, 'Lumen inlet', 13, LUMEN, weight='bold'))
    b.append(text(x1 + 175, yc - 18, 'Lumen outlet', 13, LUMEN, 'end', weight='bold'))
    # shell flow: in at the top right, across the fibers in the end zone, along them in the core, out at the bottom left
    px = x1 - 80
    b.append(line(px, y0 - 95, px, y0 - 42, SHELL, 4, marker='aS'))
    b.append(text(px + 14, y0 - 78, 'Shell inlet', 13, SHELL, weight='bold'))
    for k, d in enumerate((0.5, 1.5, 2.5)):
        yy = y0 + gap * (2 * k + 1.5)
        b.append(path(f"M{px},{y0 + 6} C{px},{yy - 10} {px - 10},{yy} {px - 60 - 12 * k},{yy}", SHELL, 2.2, 'aS'))
    for yy in (y0 + gap * 1.5, y0 + gap * 3.5, y0 + gap * 5.5, y0 + gap * 7.5 - 2):
        b.append(line(x1 - 160, yy, x0 + 170, yy, SHELL, 2.2, dash='10 7', marker='aS'))
    ox = x0 + 80
    for k in range(3):
        yy = y0 + gap * (2 * k + 1.5)
        b.append(path(f"M{ox + 60 + 12 * k},{yy} C{ox + 10},{yy} {ox},{yy + 10} {ox},{y1 - 4}", SHELL, 2.2))
    b.append(line(ox, y1 + 2, ox, y1 + 62, SHELL, 4, marker='aS'))
    b.append(text(ox + 14, y1 + 58, 'Shell outlet', 13, SHELL, weight='bold'))
    # labels
    b.append(label(500, y0, 'Shell (housing)', 470, y0 - 30))
    b.append(label(x0 + 17, y0 + 6, 'Tube sheet (potting)', x0 - 120, y0 - 40, 'start'))
    b.append(label(x0 - 30, y1 - 22, 'Header (end cap)', x0 - 205, y1 + 35))
    b.append(label(520, y0 + gap * 6, 'Hollow fibers: lumen (bore) inside, shell side outside', 360, y1 + 86))
    # end-zone brackets
    zl0, zl1 = x0 + 34, x0 + 126
    zr0, zr1 = x1 - 126, x1 - 34
    b.append(line(zr0, y1 + 14, zr1, y1 + 14, SHELL, 1.4, marker='dim', marker_start='dim'))
    b.append(text((zr0 + zr1) / 2, y1 + 34, 'cross-flow end zone', 12, INK, 'middle'))
    b.append(text((zr0 + zr1) / 2, y1 + 50, '(about ½ d_sh at each port)', 12, SEC, 'middle'))
    b.append(line(zl0, y0 - 10, zl1, y0 - 10, SHELL, 1.4, marker='dim', marker_start='dim'))
    b.append(text((zl0 + zl1) / 2 + 8, y0 - 18, 'end zone', 12, INK, 'start'))
    # dimension L
    b.append(line(x0 + 34, y1 + 130, x1 - 34, y1 + 130, SEC, 1.2, marker='dim', marker_start='dim'))
    b.append(line(x0 + 34, y1 + 2, x0 + 34, y1 + 138, MUTED, 0.8, '3 3'))
    b.append(line(x1 - 34, y1 + 2, x1 - 34, y1 + 138, MUTED, 0.8, '3 3'))
    b.append(f"<rect x='{(x0 + x1) / 2 - 85}' y='{y1 + 119}' width='170' height='22' fill='#ffffff'/>")
    b.append(text((x0 + x1) / 2, y1 + 135, 'L = active fiber length', 13, INK, 'middle'))
    # legend
    lx, ly = 28, H - 26
    b.append(line(lx, ly - 4, lx + 40, ly - 4, LUMEN, 4, marker='aL'))
    b.append(text(lx + 50, ly, 'lumen stream (feed or permeate: feedInLumen)', 12, SEC))
    b.append(line(lx + 360, ly - 4, lx + 400, ly - 4, SHELL, 3, marker='aS'))
    b.append(text(lx + 410, ly, 'shell stream (shown counter-current; co-current also possible)', 12, SEC))
    return svg(W, H, '\n'.join(b), 'Anatomy of a hollow fiber module')


# ----------------------------------------------------------------------------------------- 2. transport
def transport():
    W, H = 1050, 540
    b = [text(28, 40, 'What happens across one fiber wall', 21, INK, weight='bold'),
         text(28, 64, 'Every segment of every module solves this local problem: two boundary layers (films) in series '
              'with the membrane. The films cause polarization.', 13, SEC)]
    panels = [('Gas separation, vacuum dehumidification', 'partial pressure of the fast gas', 'gas'),
              ('Membrane distillation (DCMD)', 'temperature', 'md'),
              ('Reverse osmosis', 'salt concentration', 'ro')]
    pw, px0, top, bot = 320, 30, 110, 330
    for k, (title, qty, kind) in enumerate(panels):
        X = px0 + k * (pw + 25)
        b.append(text(X, top - 18, title, 14, INK, weight='bold'))
        # bands: feed bulk | feed film | membrane | permeate film | permeate bulk
        xs = [X, X + 95, X + 130, X + 185, X + 220, X + pw]
        b.append(f"<rect x='{xs[0]}' y='{top}' width='{xs[1] - xs[0]}' height='{bot - top}' fill='#eef5fd'/>")
        b.append(f"<rect x='{xs[1]}' y='{top}' width='{xs[2] - xs[1]}' height='{bot - top}' fill='#d9e9fb'/>")
        mfill = "url(#pores)" if kind == 'md' else "url(#hatch)"
        b.append(f"<rect x='{xs[2]}' y='{top}' width='{xs[3] - xs[2]}' height='{bot - top}' fill='{mfill}' stroke='#9a9a9a'/>")
        b.append(f"<rect x='{xs[3]}' y='{top}' width='{xs[4] - xs[3]}' height='{bot - top}' fill='#fde3d3'/>")
        b.append(f"<rect x='{xs[4]}' y='{top}' width='{xs[5] - xs[4]}' height='{bot - top}' fill='#fff1e8'/>")
        for i, s in enumerate(['feed bulk', 'film', 'membrane', 'film', 'permeate bulk']):
            b.append(text((xs[i] + xs[i + 1]) / 2, bot + 18, s, 11, SEC, 'middle'))
        b.append(text(X, top + 16, qty, 11, SEC, style='italic'))
        # profiles (y in panel coordinates, high = top)
        def Y(f):
            return bot - 15 - f * (bot - top - 45)
        if kind == 'gas':
            pts = [(xs[0], .92), (xs[1], .92), (xs[2], .80), (xs[3], .22), (xs[4], .14), (xs[5], .14)]
            ann = [(xs[0] + 6, .92, 'f_feed'), (xs[2] + 3, .80, 'f_m,feed'), (xs[4] + 4, .14, 'f_perm')]
            flux = ('N_i', LUMEN, 'aL')
        elif kind == 'md':
            pts = [(xs[0], .92), (xs[1], .92), (xs[2], .70), (xs[3], .36), (xs[4], .14), (xs[5], .14)]
            ann = [(xs[0] + 6, .92, 'T_f'), (xs[2] + 4, .72, 'T_fm'), (xs[3] + 4, .38, 'T_pm'), (xs[4] + 8, .14, 'T_p')]
            flux = ('J (vapour)', LUMEN, 'aL')
        else:
            pts = [(xs[0], .45), (xs[1], .45), (xs[2], .88), (xs[3], .08), (xs[4], .06), (xs[5], .06)]
            ann = [(xs[0] + 6, .45, 'c_b'), (xs[2] - 36, .88, 'c_m'), (xs[4] + 8, .06, 'c_p')]
            flux = ('J_w (water)', LUMEN, 'aL')
        d = 'M' + ' L'.join(f"{x},{Y(f)}" for x, f in pts)
        col = HEAT if kind == 'md' else INK
        b.append(path(d, col, 2.6))
        for x, f, s in ann:
            b.append(text(x, Y(f) - 7, s, 12, col, weight='bold', halo=True))
        # flux arrows in a strip below the panel
        ya = bot + 42
        b.append(line(xs[0] + 20, ya, xs[5] - 20, ya, flux[1], 3.5, marker=flux[2]))
        b.append(text((xs[2] + xs[3]) / 2, ya - 8, flux[0], 12, LUMEN, 'middle', 'bold', halo=True))
        if kind == 'md':
            b.append(line(xs[0] + 20, ya + 20, xs[5] - 20, ya + 20, HEAT, 2, dash='6 4', marker='aH'))
            b.append(text(xs[5] - 16, ya + 24, 'q', 12, HEAT, weight='bold'))
        if kind == 'ro':
            yb = Y(.25)
            b.append(line(xs[2] - 4, yb, xs[1] + 4, yb, SEC, 1.6, marker='aK'))
            b.append(text(xs[1] - 4, yb + 18, 'salt back-diffusion', 10, SEC, halo=True))
        # what it means
        notes = {'gas': ['Driving force: fugacity (or partial-pressure)', 'difference. Resistances in series:',
                         '1/K = 1/Q + film(feed) + film(permeate)'],
                 'md': ['Hot feed evaporates at the pore mouth; vapour', 'crosses the air-filled pores; heat also leaks',
                        'by conduction. T_f − T_fm is temperature polarization.'],
                 'ro': ['Pressure pushes water through a dense layer;', 'rejected salt piles up at the wall (c_m > c_b):',
                        'concentration polarization raises osmotic pressure.']}[kind]
        for i, s in enumerate(notes):
            b.append(text(X, bot + 92 + 18 * i, s, 12, SEC))
    b.append(text(28, H - 22, 'The feed can be on either side of the wall: feedInLumen chooses which correlation '
                  'each film uses (lumen: Lévêque/Graetz/Gnielinski; shell: Costello/Prasad-Sirkar/Hylle/cross-flow).', 12, MUTED))
    return svg(W, H, '\n'.join(b), 'Transport across one fiber wall')


# ----------------------------------------------------------------------------------------- 3. flow patterns
def flow_patterns():
    W, H = 1000, 560
    b = [text(28, 40, 'Flow arrangements the library solves', 21, INK, weight='bold')]
    cells = [(30, 70), (520, 70), (30, 275), (520, 275)]
    pw = 450

    def tube(X, Y, w=340, h=70, nf=4):
        s = [f"<rect x='{X}' y='{Y}' width='{w}' height='{h}' rx='10' fill='url(#shellG)' stroke='#5f6a74'/>"]
        for i in range(nf):
            y = Y + h / (nf + 1) * (i + 1)
            s.append(f"<rect x='{X}' y='{y - 3.5}' width='{w}' height='7' rx='3.5' fill='{FIB}' stroke='{FIB_EDGE}' stroke-width='0.6'/>")
        return '\n'.join(s)
    # (a) counter-current
    X, Y = cells[0]
    b.append(text(X, Y + 8, '(a) Counter-current  (counterCurrent = true)', 14, INK, weight='bold'))
    b.append(tube(X + 50, Y + 40))
    b.append(line(X, Y + 75, X + 45, Y + 75, LUMEN, 3.5, marker='aL'))
    b.append(line(X + 395, Y + 75, X + 440, Y + 75, LUMEN, 3.5, marker='aL'))
    b.append(line(X + 330, Y + 58, X + 70, Y + 58, SHELL, 2.4, '9 6', 'aS'))
    b.append(line(X + 330, Y + 93, X + 70, Y + 93, SHELL, 2.4, '9 6', 'aS'))
    b.append(text(X, Y + 140, 'Largest driving force. A boundary-value problem: the permeate profile is', 12, SEC))
    b.append(text(X, Y + 157, 'solved as a fixed point (Newton/Broyden) for gas, by shooting for liquids.', 12, SEC))
    # (b) co-current
    X, Y = cells[1]
    b.append(text(X, Y + 8, '(b) Co-current  (counterCurrent = false)', 14, INK, weight='bold'))
    b.append(tube(X + 50, Y + 40))
    b.append(line(X, Y + 75, X + 45, Y + 75, LUMEN, 3.5, marker='aL'))
    b.append(line(X + 395, Y + 75, X + 440, Y + 75, LUMEN, 3.5, marker='aL'))
    b.append(line(X + 70, Y + 58, X + 330, Y + 58, SHELL, 2.4, '9 6', 'aS'))
    b.append(line(X + 70, Y + 93, X + 330, Y + 93, SHELL, 2.4, '9 6', 'aS'))
    b.append(text(X, Y + 140, 'Both streams march from the same end in a single pass.', 12, SEC))
    b.append(text(X, Y + 157, 'Gives the lowest separation for the same area.', 12, SEC))
    # (c) long module with end zones
    X, Y = cells[2]
    b.append(text(X, Y + 8, '(c) Long module with cross-flow end zones', 14, INK, weight='bold'))
    tx, ty, tw, th = X + 50, Y + 45, 340, 80
    for zx in (tx, tx + tw - 60):
        b.append(f"<rect x='{zx}' y='{ty}' width='60' height='{th}' fill='{SHELL}' opacity='0.12'/>")
    b.append(tube(tx, ty, tw, th, 5).replace("fill='url(#shellG)'", "fill='url(#shellG)' fill-opacity='0.6'"))
    for zx in (tx, tx + tw - 60):
        b.append(f"<rect x='{zx}' y='{ty}' width='60' height='{th}' fill='{SHELL}' opacity='0.12'/>")
    b.append(line(tx + tw - 30, ty - 40, tx + tw - 30, ty - 4, SHELL, 3.5, marker='aS'))
    for k in range(3):
        yy = ty + 12 + k * 26
        b.append(path(f"M{tx + tw - 30},{ty + 2} C{tx + tw - 30},{yy} {tx + tw - 40},{yy + 4} {tx + tw - 70},{yy + 4}", SHELL, 2))
    b.append(line(tx + tw - 75, ty + 40, tx + 75, ty + 40, SHELL, 2.4, '9 6', 'aS'))
    for k in range(3):
        yy = ty + 12 + k * 26
        b.append(path(f"M{tx + 70},{yy + 4} C{tx + 40},{yy + 4} {tx + 30},{yy} {tx + 30},{ty + th - 2}", SHELL, 2))
    b.append(line(tx + 30, ty + th, tx + 30, ty + th + 36, SHELL, 3.5, marker='aS'))
    b.append(line(X, ty + th / 2, tx - 5, ty + th / 2, LUMEN, 3.5, marker='aL'))
    b.append(line(tx + tw + 5, ty + th / 2, tx + tw + 50, ty + th / 2, LUMEN, 3.5, marker='aL'))
    b.append(text(tx + tw - 30, ty + th + 18, 'end zone', 11, SHELL, 'middle'))
    b.append(text(X, Y + 185, 'crossFlowEnds = true: near each port the shell fluid flows across the fibers.', 12, SEC))
    b.append(text(X, Y + 202, 'Those segments use a cross-flow correlation (Yang-Cussler by default) and', 12, SEC))
    b.append(text(X, Y + 219, 'cross-flow ε-NTU; the core stays axial.', 12, SEC))
    # (d) thin disk
    X, Y = cells[3]
    b.append(text(X, Y + 8, '(d) Thin disk, L ≤ d_sh: full 2-D cross flow', 14, INK, weight='bold'))
    gx, gy, gw, gh = X + 70, Y + 45, 300, 110
    b.append(f"<rect x='{gx}' y='{gy}' width='{gw}' height='{gh}' rx='8' fill='url(#shellG)' stroke='#5f6a74'/>")
    nfv = 11
    for i in range(nfv):
        xx = gx + gw / (nfv + 1) * (i + 1)
        b.append(f"<rect x='{xx - 3.5}' y='{gy}' width='7' height='{gh}' rx='3.5' fill='{FIB}' stroke='{FIB_EDGE}' stroke-width='0.6'/>")
    nx, nz = 6, 4
    for i in range(1, nx):
        xx = gx + gw / nx * i
        b.append(line(xx, gy, xx, gy + gh, '#5f6a74', 0.8, '3 3'))
    for j in range(1, nz):
        yy = gy + gh / nz * j
        b.append(line(gx, yy, gx + gw, yy, '#5f6a74', 0.8, '3 3'))
    for j in range(nz):
        yy = gy + gh / nz * (j + 0.5)
        b.append(line(gx + 10, yy, gx + gw - 10, yy, SHELL, 2, '9 6', 'aS'))
    b.append(line(gx - 50, gy + gh / 2, gx - 6, gy + gh / 2, SHELL, 3.5, marker='aS'))
    b.append(line(gx + gw + 6, gy + gh / 2, gx + gw + 50, gy + gh / 2, SHELL, 3.5, marker='aS'))
    b.append(line(gx + gw / (nfv + 1) * 3, gy - 30, gx + gw / (nfv + 1) * 3, gy - 4, LUMEN, 3, marker='aL'))
    b.append(line(gx + gw / (nfv + 1) * 3, gy + gh + 4, gx + gw / (nfv + 1) * 3, gy + gh + 30, LUMEN, 3, marker='aL'))
    b.append(text(gx + gw / (nfv + 1) * 3 + 10, gy - 14, 'lumen (along the fibers, z)', 11, LUMEN))
    b.append(text(gx + gw + 8, gy + gh / 2 - 10, 'shell', 11, SHELL))
    b.append(text(gx + gw + 8, gy + gh / 2 + 22, 'across, x', 11, SHELL))
    b.append(text(X, Y + 205, 'The two end zones meet, so there is no axial core. The bundle is split into', 12, SEC))
    b.append(text(X, Y + 222, 'nCross × n cells; both streams are one-way, so it solves in one sweep.', 12, SEC))
    b.append(text(X, Y + 239, 'Shell pressure drop: Ergun across the bed.', 12, SEC))
    return svg(W, H, '\n'.join(b), 'Flow arrangements')


# ----------------------------------------------------------------------------------------- 4. cross-section
def cross_section():
    W, H = 1150, 545
    b = [text(28, 40, 'Inside the bundle: packing, fibers and shell-side maldistribution', 21, INK, weight='bold')]
    cx, cy, R, r = 235, 292, 170, 8.5
    random.seed(7)
    pts = []
    target = 0.42 * R * R / (r * r)
    tries = 0
    while len(pts) < target and tries < 400000:
        tries += 1
        a = random.random() * 2 * math.pi
        rr = (R - r - 1) * math.sqrt(random.random())
        x, y = cx + rr * math.cos(a), cy + rr * math.sin(a)
        if all((x - px) ** 2 + (y - py) ** 2 >= (2 * r + 0.6) ** 2 for px, py in pts):
            pts.append((x, y))
    # local packing (fibers within 3.5 d_o) -> sequential amber ramp
    ramp = ['#fde9c2', '#f8cf7f', '#f2b84b', '#d99a22', '#a86f0c']
    loc = []
    for x, y in pts:
        n = sum(1 for px, py in pts if (x - px) ** 2 + (y - py) ** 2 < (7 * r) ** 2)
        loc.append(n)
    lo, hi = min(loc), max(loc)
    b.append(f"<circle cx='{cx}' cy='{cy}' r='{R + 6}' fill='url(#capG)' stroke='#5f6a74'/>")
    b.append(f"<circle cx='{cx}' cy='{cy}' r='{R}' fill='#eef3f7'/>")
    b.append(f"<circle cx='{cx}' cy='{cy}' r='{R - 2 * r}' fill='none' stroke='{SHELL}' stroke-width='1.2' stroke-dasharray='5 4'/>")
    for (x, y), n in zip(pts, loc):
        c = ramp[min(4, int((n - lo) / max(hi - lo, 1) * 4.999))]
        b.append(f"<circle cx='{x:.1f}' cy='{y:.1f}' r='{r}' fill='{c}' stroke='{FIB_EDGE}' stroke-width='0.6'/>")
        b.append(f"<circle cx='{x:.1f}' cy='{y:.1f}' r='{r * 0.55}' fill='#ffffff'/>")
    b.append(line(cx - R, cy + R + 22, cx + R, cy + R + 22, SEC, 1.2, marker='dim', marker_start='dim'))
    b.append(f"<rect x='{cx - 22}' y='{cy + R + 12}' width='44' height='20' fill='#ffffff'/>")
    b.append(text(cx, cy + R + 27, 'd_sh', 13, INK, 'middle'))
    b.append(text(28, 82, 'Random packing, Φ = n_f d_o² / d_sh² ≈ 0.42', 13, SEC))
    lx = 28
    for i, c in enumerate(ramp):
        b.append(f"<circle cx='{lx + 8 + 18 * i}' cy='{H - 30}' r='7' fill='{c}' stroke='{FIB_EDGE}' stroke-width='0.6'/>")
    b.append(text(lx + 102, H - 26, 'local packing: loose → dense', 12, SEC))
    b.append(label(cx - (R - r) * 0.5, cy - (R - r) * 0.866, 'wall annulus: fibers cannot sit closer than', cx - 60, 102))
    b.append(text(cx - 60, 118, 'd_o/2 to the wall, so it is a bypass channel', 13, INK))
    # fiber zoom
    fx, fy, fo, fi = 600, 280, 105, 70
    b.append(text(fx - 120, 82, 'One fiber (cross-section)', 15, INK, weight='bold'))
    b.append(f"<circle cx='{fx}' cy='{fy}' r='{fo}' fill='url(#pores)' stroke='#7a7a7a' stroke-width='1.5'/>")
    b.append(f"<circle cx='{fx}' cy='{fy}' r='{fi + 6}' fill='#b8b8b8' stroke='none'/>")
    b.append(f"<circle cx='{fx}' cy='{fy}' r='{fi}' fill='#f4f9ff' stroke='#6a6a6a' stroke-width='1.2'/>")
    b.append(text(fx, fy + 5, 'lumen (bore)', 13, LUMEN, 'middle', 'bold'))
    b.append(line(fx - fi, fy + 30, fx + fi, fy + 30, SEC, 1.1, marker='dim', marker_start='dim'))
    b.append(text(fx, fy + 48, 'd_i', 13, INK, 'middle'))
    b.append(line(fx - fo, fy + fo + 22, fx + fo, fy + fo + 22, SEC, 1.1, marker='dim', marker_start='dim'))
    b.append(text(fx, fy + fo + 40, 'd_o', 13, INK, 'middle'))
    b.append(label(fx + (fi + 3) * 0.7, fy - (fi + 3) * 0.7, 'dense selective skin', fx + 30, fy - fo - 22))
    b.append(label(fx + (fo - 14) * 0.87, fy + (fo - 14) * 0.5, 'porous support', fx + fo + 14, fy + 62))
    b.append(text(fx + fo + 12, fy - 4, 'shell side', 13, SHELL, weight='bold'))
    b.append(text(fx + fo + 12, fy + 13, '(outside)', 12, SHELL))
    # channel model
    X0, Y0 = 840, 120
    b.append(text(X0, 82, 'Calculated maldistribution (nChannels)', 15, INK, weight='bold'))
    chans = [('1: wall annulus', 0.21, 1.00), ('2: loose', 0.30, 0.62), ('3', 0.38, 0.36), ('4', 0.45, 0.22), ('5: dense', 0.55, 0.12)]
    for k, (name, phi, u) in enumerate(chans):
        y = Y0 + k * 62
        b.append(f"<rect x='{X0}' y='{y}' width='120' height='44' rx='5' fill='#eef3f7' stroke='#9aa6b1'/>")
        random.seed(k + 3)
        n = int(phi * 120 * 44 / (math.pi * 16) * 0.95)
        placed = []
        t = 0
        while len(placed) < n and t < 4000:
            t += 1
            x, yy = X0 + 5 + random.random() * 110, y + 5 + random.random() * 34
            if all((x - a) ** 2 + (yy - c) ** 2 >= 64.5 for a, c in placed):
                placed.append((x, yy))
        for x, yy in placed:
            b.append(f"<circle cx='{x:.1f}' cy='{yy:.1f}' r='4' fill='{FIB}' stroke='{FIB_EDGE}' stroke-width='0.5'/>")
        b.append(line(X0 + 132, y + 22, X0 + 132 + 130 * u, y + 22, SHELL, 3.5, marker='aS'))
        b.append(text(X0, y - 5, name + f'   Φ ≈ {phi:.2f}', 11, SEC))
    b.append(text(X0, Y0 + 5 * 62 + 8, 'Same pressure drop in every channel, so open', 12, SEC))
    b.append(text(X0, Y0 + 5 * 62 + 25, 'channels carry most of the flow (arrow length).', 12, SEC))
    b.append(text(X0, Y0 + 5 * 62 + 42, 'Each channel is solved as its own module;', 12, SEC))
    b.append(text(X0, Y0 + 5 * 62 + 59, 'outlets are mixed by mass and enthalpy.', 12, SEC))
    return svg(W, H, '\n'.join(b), 'Bundle cross-section and maldistribution')


# ----------------------------------------------------------------------------------------- 5. library structure
def structure():
    W, H = 1000, 520
    b = [text(28, 40, 'How the library is organized', 21, INK, weight='bold')]

    def box(x, y, w, h, title, lines, fill, edge):
        s = [f"<rect x='{x}' y='{y}' width='{w}' height='{h}' rx='10' fill='{fill}' stroke='{edge}' stroke-width='1.4'/>",
             text(x + 14, y + 24, title, 14, INK, weight='bold')]
        for i, t in enumerate(lines):
            s.append(text(x + 14, y + 46 + 18 * i, t, 12, SEC))
        return '\n'.join(s)
    b.append(box(28, 66, 944, 92, 'Your model: an OMEdit diagram or a few lines of Modelica',
                 ['Sources → module(s) → sinks, wired through ports that carry p, T and flows.',
                  'Examples: CO2/CH4 separation, seawater DCMD, thin-disk modules, RO maldistribution, the DMHP system.'],
                 '#f6f9fd', '#9fb7d3'))
    mods = [('GasModules', ['GasMembraneModule', 'GasSource, ClosedEnd, GasSink', 'any gas/vapour mixture']),
            ('LiquidModules', ['DCMDModule, ROModule', 'LiquidSource, LiquidSink', 'brine / seawater']),
            ('Components (v0.1)', ['Dryer, DM, RM, WVC, VP, HRV', 'dual-module humidity pump', 'after Oh et al. 2025'])]
    for i, (t, ls) in enumerate(mods):
        b.append(box(28 + i * 322, 190, 300, 112, t, ls, '#fff7ef', '#e8b48f'))
    libs = [('Media', ['Peng-Robinson mixtures, fugacity', 'IAPWS water fits, Pitzer NaCl', 'viscosity, conductivity, diffusivity']),
            ('Correlations', ['friction, lumen and shell Sh/Nu', 'cross-flow, entrance length', 'packing statistics, flow split']),
            ('Functions, Icons', ['DMHP helpers (psat, ε-NTU, ...)', 'component graphics', ''])]
    for i, (t, ls) in enumerate(libs):
        b.append(box(28 + i * 322, 334, 300, 112, t, ls, '#f4f4f4', '#bdbdbd'))
    for i in range(3):
        b.append(line(178 + i * 322, 160, 178 + i * 322, 186, SEC, 1.4, marker='aK'))
    b.append(line(178, 313, 822, 313, SEC, 1.2))
    for i in range(3):
        b.append(line(178 + i * 322, 304, 178 + i * 322, 313, SEC, 1.2))
        b.append(line(178 + i * 322, 313, 178 + i * 322, 330, SEC, 1.4, marker='aK'))
    b.append(f"<rect x='{500 - 120}' y='{303}' width='240' height='20' fill='#ffffff'/>")
    b.append(text(500, 318, 'all modules are built on', 12, SEC, 'middle'))
    b.append(text(28, 478, 'Inside each module: split into n segments → local transfer (films + membrane) → march, fixed point or 2-D sweep', 13, INK))
    b.append(text(28, 498, '→ outlets, plus checks: flow regime, correlation range, condensation, near-critical gas, balances, convergence.', 13, INK))
    return svg(W, H, '\n'.join(b), 'Library structure')


if __name__ == '__main__':
    for name, fn in [('module_anatomy', anatomy), ('fiber_transport', transport), ('flow_patterns', flow_patterns),
                     ('bundle_cross_section', cross_section), ('library_structure', structure)]:
        open(os.path.join(HERE, name + '.svg'), 'w').write(fn())
        print('wrote', name + '.svg')
