# Chapter 4, exercise 4: the beam with holes of chapter 3 (example 3, end load) as a thin plate in plane stress,
# sigma_zz = 0. Tresca, Rankine and von Mises from the in-plane principal stresses and the third one, 0. Prints where the
# maxima are and the stress tensors there, and writes the figure of the slide, chapter04_exercise4.svg (pasted into
# slides/chapter04.html).
#
#   docker run --rm --user "$(id -u):$(id -g)" -v "$PWD":/home/fenics/shared wolfla/fenics-notebook:2026-10-06 \
#       python3 chapter04_exercise4.py
from fenics import *
import numpy as np

set_log_level(LogLevel.WARNING)

# ---------------------------------------------------------------- the beam with holes of chapter 3
length, height = 5.0, 1.0
R, a = 0.3, 0.25     # hole radius, half-width of the square cut out

box  = RectangleMesh(Point(0.0, 0.0), Point(length, height), 100, 20, 'crossed')
keep = MeshFunction('size_t', box, 2, 1)
for c in cells(box):     # cut out a square around each hole
    x, y = c.midpoint().x(), c.midpoint().y()
    if 0.5 < x < 4.5 and max(abs(x - round(x)), abs(y - 0.5)) < a:
        keep[c] = 0
mesh = SubMesh(box, keep, 1)

for X in mesh.coordinates():     # map the squares onto circles
    if 0.5 < X[0] < 4.5:
        centre = np.array([round(X[0]), 0.5])
        d = X - centre
        s, r = abs(d).max(), np.hypot(*d)
        t = (s - a)/(0.5 - a)    # 0 on the hole, 1 on the cell edge
        X[:] = centre + d*((1 - t)*R/r + t*0.5/s)

# ---------------------------------------------------------------- material: plane stress, sigma_zz = 0
tol = 1e-3
E, nu = 1000.0, 0.3
G      = E/(2*(1 + nu))
lmbda_ = E*nu/(1 - nu**2)     # plane stress: sigma = lmbda_ tr(eps) I + 2 G eps for the 2 by 2 matrices

def epsilon(u):
    return sym(grad(u))

def psi(eps):
    return 0.5*lmbda_*tr(eps)**2 + G*inner(eps, eps)

def sigma(u):
    eps = variable(epsilon(u))
    return diff(psi(eps), eps)

def principal_stresses(u):
    # the eigenvalues of the 2 by 2 matrix, s_a >= s_b; the third principal stress is sigma_zz = 0
    s = sigma(u)
    mean = 0.5*(s[0, 0] + s[1, 1])
    root = sqrt(0.25*(s[0, 0] - s[1, 1])**2 + s[0, 1]**2)
    return mean + root, mean - root

def larger(a, b):
    return 0.5*(a + b + abs(a - b))

def smaller(a, b):
    return 0.5*(a + b - abs(a - b))

def rankine(u):
    s_a, s_b = principal_stresses(u)
    return larger(s_a, 0.0)                         # sigma_1: s_a or the 0 of sigma_zz

def tresca(u):
    s_a, s_b = principal_stresses(u)
    return larger(s_a, 0.0) - smaller(s_b, 0.0)     # sigma_1 - sigma_3 with 0 sorted in

def von_mises(u):
    s_a, s_b = principal_stresses(u)
    return sqrt(s_a**2 - s_a*s_b + s_b**2)

# ---------------------------------------------------------------- example 3 of chapter 3: clamped, end load
def left(x, on_boundary):
    return on_boundary and near(x[0], 0.0, tol)

def right(x, on_boundary):
    return on_boundary and near(x[0], length, tol)

V = VectorFunctionSpace(mesh, 'Lagrange', 2)     # quadratic elements as in chapter 4
W = FunctionSpace(mesh, 'Lagrange', 1)           # for point values (projection)
boundaries = MeshFunction('size_t', mesh, 1, 0)
AutoSubDomain(right).mark(boundaries, 1)
ds = Measure('ds', domain=mesh, subdomain_data=boundaries)

u  = Function(V)
v  = TestFunction(V)
Pi = psi(epsilon(u))*dx - dot(Constant((0.0, -0.5)), u)*ds(1)
solve(derivative(Pi, u, v) == 0, u, DirichletBC(V, Constant((0.0, 0.0)), left))

# ---------------------------------------------------------------- the maxima and the stress tensors there
X  = W.tabulate_dof_coordinates()
fields = {name: project(f(u), W) for name, f in (('Tresca', tresca), ('Rankine', rankine), ('von Mises', von_mises))}
for name, f in fields.items():
    values = f.vector().get_local()
    top = np.argsort(-values)[:4]
    print("%-9s max %.2f at %s" % (name, values[top[0]], ", ".join("(%.2f, %.2f) %.2f" % (X[i][0], X[i][1], values[i])
                                                               for i in top)))

components = [project(sigma(u)[0, 0], W), project(sigma(u)[1, 1], W), project(sigma(u)[0, 1], W)]
points = {'A': (0.0, height), 'B': (0.0, 0.0), 'over the first hole, top': (0.75, height),
          'over the first hole, bottom': (0.75, 0.0)}
print()
for name, p in points.items():
    sxx, syy, sxy = [c(*p) for c in components]
    print("%s %s: sigma_xx %.3f, sigma_yy %.3f, sigma_xy %.3f | FEniCS: Tresca %.2f, Rankine %.2f, von Mises %.2f"
          % (name, p, sxx, syy, sxy, fields['Tresca'](*p), fields['Rankine'](*p), fields['von Mises'](*p)))

# the solution, from the tensors rounded to one decimal as on the slide
print()
for name in ('A', 'B'):
    sxx, syy, sxy = [round(c(*points[name]), 1) for c in components]
    mean, root = 0.5*(sxx + syy), np.hypot(0.5*(sxx - syy), sxy)
    s_a, s_b = mean + root, mean - root
    s1, s2, s3 = sorted([s_a, s_b, 0.0], reverse=True)
    print("%s: sigma = [[%.1f, %.1f], [%.1f, %.1f]];  mean %.3f, root %.3f;  sigma_a, sigma_b = %.3f, %.3f;  "
          "sigma_1,2,3 = %.2f, %.2f, %.2f" % (name, sxx, sxy, sxy, syy, mean, root, s_a, s_b, s1, s2, s3))
    print("   Tresca %.2f, von Mises %.2f, Rankine %.2f"
          % (s1 - s3, np.sqrt(s_a**2 - s_a*s_b + s_b**2), s1))

# ---------------------------------------------------------------- the figure of the slide: Tresca above, Rankine below
vmax  = 20.0                                       # common colour scale 0 .. vmax, darker beyond (Rankine at A)
stops = ['#eef3fb', '#d3e0f2', '#b9cde9', '#9fbadf', '#86a7d5', '#6c94cb', '#5382c1', '#396fb6', '#1c5cab']
ramp  = np.array([[int(h[i:i + 2], 16) for i in (1, 3, 5)] for h in stops], dtype=float)
levels = 48

def colour(t):
    t = min(max(t, 0.0), 1.0)*(len(stops) - 1)
    i = min(int(t), len(stops) - 2)
    return '#%02x%02x%02x' % tuple(int(round(v)) for v in ramp[i] + (t - i)*(ramp[i + 1] - ramp[i]))

x0, scale = 92, 200                               # beam from x0 to x0 + 5 scale in SVG units
tops = {'Tresca': 40, 'Rankine': 292}             # top edge of each beam
nodes = mesh.coordinates()
tri   = mesh.cells()
v2d   = vertex_to_dof_map(W)

def panel(name, top):
    vals = fields[name].vector().get_local()[v2d]          # value at each mesh vertex
    P = np.column_stack((2*(x0 + scale*nodes[:, 0]), 2*(top + scale*(height - nodes[:, 1])))).round().astype(int)
    groups = {}
    for t in tri:
        q = int(np.clip(vals[t].mean()/vmax, 0.0, 1.0)*(levels - 1) + 0.5)
        (x1, y1), (x2, y2), (x3, y3) = P[t]
        groups.setdefault(q, []).append("M%d,%dl%d,%d %d,%dz" % (x1, y1, x2 - x1, y2 - y1, x3 - x2, y3 - y2))
    out = ['<g transform="scale(0.5)" stroke-width="1" stroke-linejoin="round">']
    for q in sorted(groups):
        c = colour(q/(levels - 1))
        out.append('<path d="%s" fill="%s" stroke="%s"/>' % ("".join(groups[q]), c, c))
    out.append('</g>')
    out.append('<rect x="%d" y="%d" width="%d" height="%d" fill="none" stroke="#1d2433" stroke-width="1.2"/>'
               % (x0, top, 5*scale, scale))
    for k in range(1, 5):
        out.append('<circle cx="%d" cy="%d" r="%d" fill="#fcfcfb" stroke="#1d2433" stroke-width="1.2"/>'
                   % (x0 + k*scale, top + scale//2, R*scale))
    # clamp and end load
    out.append('<rect x="%d" y="%d" width="16" height="%d" fill="url(#hatch-ex4)" stroke="none"/>'
               % (x0 - 17, top - 8, scale + 16))
    out.append('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#52514e" stroke-width="2"/>'
               % (x0 - 1, top - 8, x0 - 1, top + scale + 8))
    for y in (top + 50, top + 100, top + 150):
        xa = x0 + 5*scale + 18
        out.append('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#eb6834" stroke-width="2.2"/>'
                   '<path d="M%d,%d L%d,%.1f L%d,%.1f Z" fill="#eb6834"/>'
                   % (xa, y - 22, xa, y + 10, xa, y + 19, xa - 4.5, y + 10, xa + 4.5, y + 10))
    return out

svg = ['<svg viewBox="0 0 1140 572" role="img" aria-label="The cantilever with four holes under an end load, shaded by '
       'the Tresca stress (above) and the largest principal stress (below) on one colour scale. Both are largest at the '
       'clamped end: Rankine only at the upper corner A, Tresca at both corners A and B; the outer fibres over the first '
       'hole come next.">',
       '<defs><pattern id="hatch-ex4" width="10" height="10" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">'
       '<line x1="0" y1="0" x2="0" y2="10" stroke="#c3c2b7" stroke-width="2"/></pattern></defs>']
labels = {'Tresca': ('#eb6834', 'Tresca', 'T'), 'Rankine': ('#1a7a4c', 'Rankine', 'R')}
for name, top in tops.items():
    svg += panel(name, top)
    col, word, sub = labels[name]
    svg.append('<circle cx="%d" cy="%d" r="6" fill="%s"/><text x="%d" y="%d" font-size="20" fill="#1d2433">%s '
               '<tspan font-style="italic">σ</tspan><tspan font-size="72%%" dy="5">%s</tspan><tspan dy="-5"> </tspan>'
               '</text>' % (x0 + 6, top - 20, col, x0 + 20, top - 13, word, sub))
    # the maxima: A at the upper, B at the lower clamped corner
    marked = ('A', 'B') if name == 'Tresca' else ('A',)
    for lab in ('A', 'B'):
        y = top if lab == 'A' else top + scale
        if lab in marked:
            svg.append('<circle cx="%d" cy="%d" r="11" fill="none" stroke="#1d2433" stroke-width="2.4"/>' % (x0, y))
        svg.append('<text x="%d" y="%d" font-size="21" font-weight="600" fill="#1d2433" text-anchor="end">%s</text>'
                   % (x0 - 26, y + 7, lab))
# colour bar
cb_x, cb_y, cb_w = 760, 528, 300
svg.append('<defs><linearGradient id="ramp-ex4" x1="0" x2="1">%s</linearGradient></defs>'
           % "".join('<stop offset="%.2f" stop-color="%s"/>' % (i/(len(stops) - 1), c) for i, c in enumerate(stops)))
svg.append('<rect x="%d" y="%d" width="%d" height="10" fill="url(#ramp-ex4)" rx="3"/>' % (cb_x, cb_y, cb_w))
for v_ in (0, 5, 10, 15, 20):
    xt = cb_x + cb_w*v_/vmax
    svg.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#52514e" stroke-width="1"/>'
               '<text x="%.1f" y="%d" font-size="15" fill="#52514e" text-anchor="middle">%d</text>'
               % (xt, cb_y + 10, xt, cb_y + 15, xt, cb_y + 32, v_))
svg.append('<text x="%d" y="%d" font-size="16" fill="#52514e" text-anchor="end">stress</text>' % (cb_x - 14, cb_y + 10))
svg.append('<text x="%d" y="%d" font-size="16" fill="#52514e" text-anchor="start">ringed: the maximum of each '
           'stress</text>' % (x0, cb_y + 10))
svg.append('</svg>')
with open('chapter04_exercise4.svg', 'w') as f:
    f.write("\n".join(svg) + "\n")
print("\nwrote chapter04_exercise4.svg")
