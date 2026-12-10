# Chapter 4, exercise 2: the dam of exercise 1 at full scale, of plain concrete, with the lake full to the crest.
# Plane strain (a long dam), own weight and water pressure, fixed to the rock. Prints where the largest principal stress
# (Rankine) is and the stress tensor there, and writes the figure of the slide, chapter04_exercise2.svg (pasted into
# slides/chapter04.html). With an argument k > 1 the elements are k times smaller and only the numbers are printed.
#
#   docker run --rm --user "$(id -u):$(id -g)" -v "$PWD":/home/fenics/shared wolfla/fenics-notebook:2026-10-06 \
#       python3 chapter04_exercise2.py
from fenics import *
import numpy as np
import sys

set_log_level(LogLevel.WARNING)
refine = int(sys.argv[1]) if len(sys.argv) > 1 else 1

# ---------------------------------------------------------------- the dam: the shape of exercise 1, 200 m high
H, c, b = 200.0, 32.5, 157.5          # height, crest width, base width in m
E, nu   = 30e9, 0.2                   # plain concrete, in Pa
rho_c   = 2400.0                      # concrete, kg/m^3
rho_w   = 1000.0                      # water, kg/m^3
g       = 9.81

# the unit square mapped onto the trapezoid: upstream face x = 0, base y = 0, crest y = H
mesh = RectangleMesh(Point(0.0, 0.0), Point(1.0, 1.0), 64*refine, 80*refine, 'crossed')
X = mesh.coordinates()
xi, eta = X[:, 0].copy(), X[:, 1].copy()
X[:, 0] = xi*(b + (c - b)*eta)
X[:, 1] = H*eta

# ---------------------------------------------------------------- plane strain, sigma_zz = lambda tr(eps)
mu    = E/(2*(1 + nu))
lmbda = E*nu/((1 + nu)*(1 - 2*nu))

def epsilon(u):
    return sym(grad(u))

def sigma(u):
    return lmbda*tr(epsilon(u))*Identity(2) + 2*mu*epsilon(u)

def larger(a, b):
    return 0.5*(a + b + abs(a - b))

def rankine(u):
    # sigma_1: the larger in-plane principal stress or sigma_zz
    s = sigma(u)
    mean = 0.5*(s[0, 0] + s[1, 1])
    root = sqrt(0.25*(s[0, 0] - s[1, 1])**2 + s[0, 1]**2)
    return larger(mean + root, lmbda*tr(epsilon(u)))

# ---------------------------------------------------------------- the variational form of exercise 1, item 3
tol = 1e-6
boundaries = MeshFunction('size_t', mesh, 1, 0)
AutoSubDomain(lambda x, on_boundary: on_boundary and near(x[0], 0.0, tol)).mark(boundaries, 1)     # Gamma_W
ds = Measure('ds', domain=mesh, subdomain_data=boundaries)
rock = AutoSubDomain(lambda x, on_boundary: on_boundary and near(x[1], 0.0, tol))                   # Gamma_R

V = VectorFunctionSpace(mesh, 'Lagrange', 2)
W = FunctionSpace(mesh, 'Lagrange', 1)           # for point values (projection)
u, v = TrialFunction(V), TestFunction(V)
x = SpatialCoordinate(mesh)
n = FacetNormal(mesh)
f = Constant((0.0, -rho_c*g))                    # own weight
p = rho_w*g*(H - x[1])                           # water pressure at the depth H - y
a = inner(sigma(u), epsilon(v))*dx
L = dot(f, v)*dx - p*dot(n, v)*ds(1)
uh = Function(V)
solve(a == L, uh, DirichletBC(V, Constant((0.0, 0.0)), rock))

# ---------------------------------------------------------------- the maximum of sigma_1 and the tensor there, in MPa
MPa = 1e6
S1 = project(rankine(uh)/MPa, W)
s  = sigma(uh)
components = [project(q/MPa, W) for q in (s[0, 0], s[1, 1], s[0, 1], lmbda*tr(epsilon(uh)))]
Xd = W.tabulate_dof_coordinates()
values = S1.vector().get_local()
top = np.argsort(-values)[:5]
print("element size about %.2f m" % (b/(64*refine)))
print("water pressure at the foot: %.3f MPa" % (rho_w*g*H/MPa))
print("sigma_1: max %.2f MPa at %s" % (values[top[0]], ", ".join("(%.1f, %.1f) %.2f" % (Xd[i][0], Xd[i][1], values[i])
                                                                 for i in top)))
print("sigma_1 percentiles 1, 50, 99: %s" % np.round(np.percentile(values, [1, 50, 99]), 2))
A = tuple(Xd[top[0]])
points = {'A (the heel)': A, '10 m above the heel': (0.0, 10.0), '10 m from the heel, on the base': (10.0, 0.0),
          '10 m from the heel, inside': (10.0, 10.0), 'the toe': (b, 0.0)}
for name, P in points.items():
    sxx, syy, sxy, szz = [q(*P) for q in components]
    print("%-32s sigma_xx %6.2f, sigma_yy %6.2f, sigma_xy %6.2f, sigma_zz %6.2f | sigma_1 %6.2f"
          % (name, sxx, syy, sxy, szz, S1(*P)))

# the solution, from the tensor at A rounded to one decimal as on the slide
sxx, syy, sxy, szz = [round(q(*A), 1) for q in components]
mean, root = 0.5*(sxx + syy), np.hypot(0.5*(sxx - syy), sxy)
s1, s2, s3 = sorted([mean + root, mean - root, szz], reverse=True)
print("\nA: sigma = [[%.1f, %.1f, 0], [%.1f, %.1f, 0], [0, 0, %.1f]];  mean %.3f, root %.3f;  sigma_1,2,3 = %.2f, %.2f, %.2f"
      % (sxx, sxy, sxy, syy, szz, mean, root, s1, s2, s3))

if refine > 1:
    sys.exit()

# ---------------------------------------------------------------- the figure of the slide: sigma_1 on a diverging scale
# compression blue, tension orange, gray at 0; clipped at +- vmax
vmax  = 1.0
neg   = ['#efefef', '#cddcef', '#a9c4e8', '#80a8df', '#2a78d6', '#1c5cab']     # 0 .. -vmax
pos   = ['#efefef', '#f6d3c2', '#f3b08f', '#ef8d61', '#eb6834', '#b8461c']     # 0 .. +vmax
levels = 20                                                                   # per arm

def rgb(h):
    return np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)], dtype=float)

def colour(t):
    # t in [-1, 1]
    ramp = pos if t >= 0 else neg
    t = min(abs(t), 1.0)*(len(ramp) - 1)
    i = min(int(t), len(ramp) - 2)
    return '#%02x%02x%02x' % tuple(int(round(q)) for q in rgb(ramp[i]) + (t - i)*(rgb(ramp[i + 1]) - rgb(ramp[i])))

sc, x0, y0 = 2.0, 150, 450                        # px per m; the heel at (x0, y0)
def to_svg(px, py):
    return x0 + sc*px, y0 - sc*py

# a coarser picture mesh on the same trapezoid, coloured by sigma_1 of the solution
nxp, nyp = 56, 70
pic = []
for j in range(nyp):
    for i in range(nxp):
        q = [(i/nxp, j/nyp), ((i + 1)/nxp, j/nyp), ((i + 1)/nxp, (j + 1)/nyp), (i/nxp, (j + 1)/nyp)]
        q = [(s_*(b + (c - b)*t_), H*t_) for s_, t_ in q]
        pic += [(q[0], q[1], q[2]), (q[0], q[2], q[3])]
S1.set_allow_extrapolation(True)
groups = {}
for tri in pic:
    val = np.mean([S1(*P) for P in tri])
    k = int(round(np.clip(val/vmax, -1.0, 1.0)*levels))
    (x1, y1), (x2, y2), (x3, y3) = [tuple(int(round(2*z)) for z in to_svg(*P)) for P in tri]
    groups.setdefault(k, []).append("M%d,%dl%d,%d %d,%dz" % (x1, y1, x2 - x1, y2 - y1, x3 - x2, y3 - y2))

xc, yc = to_svg(c, H)
xb, yb = to_svg(b, 0.0)
svg = ['<svg viewBox="0 0 600 520" role="img" aria-label="Cross section of the concrete dam, 200 m high, with the lake '
       'on the left, shaded by the largest principal stress: blue for compression almost everywhere, orange for tension '
       'only in a small region at the heel A, where the upstream face meets the rock.">',
       '<defs><pattern id="hatch-ex2" width="10" height="10" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">'
       '<line x1="0" y1="0" x2="0" y2="10" stroke="#c3c2b7" stroke-width="2"/></pattern></defs>',
       # lake, rock bed
       '<rect x="20" y="%d" width="%d" height="%d" fill="#e3eef5"/>' % (y0 - sc*H, x0 - 20, sc*H),
       '<rect x="20" y="%d" width="520" height="26" fill="url(#hatch-ex2)"/>' % (y0 + 1),
       '<line x1="20" y1="%d" x2="540" y2="%d" stroke="#52514e" stroke-width="1.6"/>' % (y0 + 1, y0 + 1),
       '<g transform="scale(0.5)" stroke-width="1" stroke-linejoin="round">']
for k in sorted(groups):
    col = colour(k/levels)
    svg.append('<path d="%s" fill="%s" stroke="%s"/>' % ("".join(groups[k]), col, col))
svg.append('</g>')
svg.append('<polygon points="%d,%d %d,%d %.1f,%.1f %.1f,%.1f" fill="none" stroke="#1d2433" stroke-width="1.6"/>'
           % (x0, y0, x0, y0 - sc*H, xc, yc, xb, yb))
# labels: lake and its depth, crest and base widths
svg.append('<text x="85" y="200" font-size="20" fill="#52514e" text-anchor="middle">lake</text>')
svg.append('<line x1="40" y1="%d" x2="40" y2="%d" stroke="#52514e" stroke-width="1.4"/>'
           '<path d="M40,%d l-5,10 h10 z M40,%d l-5,-10 h10 z" fill="#52514e"/>'
           % (y0 - sc*H + 2, y0 - 2, y0 - sc*H + 2, y0 - 2))
svg.append('<text x="50" y="330" font-size="18" fill="#1d2433">200 m</text>')
svg.append('<text x="%.1f" y="%d" font-size="18" fill="#1d2433" text-anchor="middle">32.5 m</text>' % ((x0 + xc)/2, y0 - sc*H - 10))
svg.append('<text x="%.1f" y="%d" font-size="18" fill="#1d2433" text-anchor="middle">157.5 m</text>' % ((x0 + xb)/2, y0 + 50))
svg.append('<text x="%.1f" y="%d" font-size="16" fill="#52514e" text-anchor="middle">rock</text>' % (xb + 40, y0 + 50))
# the maximum: A at the heel
svg.append('<circle cx="%d" cy="%d" r="11" fill="none" stroke="#1d2433" stroke-width="2.4"/>' % (x0, y0))
svg.append('<text x="%d" y="%d" font-size="21" font-weight="600" fill="#1d2433" text-anchor="end">A</text>' % (x0 - 16, y0 - 12))
# colour bar, vertical
cb_x, cb_y, cb_h = 500, 80, 220
stops = list(reversed(neg))[:-1] + pos            # -vmax .. +vmax
svg.append('<defs><linearGradient id="ramp-ex2" x1="0" x2="0" y1="1" y2="0">%s</linearGradient></defs>'
           % "".join('<stop offset="%.3f" stop-color="%s"/>' % (i/(len(stops) - 1), col) for i, col in enumerate(stops)))
svg.append('<rect x="%d" y="%d" width="12" height="%d" fill="url(#ramp-ex2)" rx="3"/>' % (cb_x, cb_y, cb_h))
for v_, lab in ((-1.0, '≤ −1'), (-0.5, '−0.5'), (0.0, '0'), (0.5, '0.5'), (1.0, '≥ 1')):
    yt = cb_y + cb_h*(1 - (v_ + vmax)/(2*vmax))
    svg.append('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="#52514e" stroke-width="1"/>'
               '<text x="%d" y="%.1f" font-size="15" fill="#52514e">%s</text>'
               % (cb_x + 12, yt, cb_x + 17, yt, cb_x + 21, yt + 5, lab))
svg.append('<text x="%d" y="%d" font-size="18" fill="#1d2433"><tspan font-style="italic">σ</tspan>'
           '<tspan font-size="72%%" dy="5">1</tspan><tspan dy="-5"> in MPa</tspan></text>' % (cb_x - 8, cb_y - 40))
svg.append('<text x="%d" y="%d" font-size="14" fill="#52514e">tension</text>' % (cb_x - 8, cb_y - 16))
svg.append('<text x="%d" y="%d" font-size="14" fill="#52514e">compression</text>' % (cb_x - 8, cb_y + cb_h + 26))
svg.append('</svg>')
with open('chapter04_exercise2.svg', 'w') as f_:
    f_.write("\n".join(svg) + "\n")
print("\nwrote chapter04_exercise2.svg")
