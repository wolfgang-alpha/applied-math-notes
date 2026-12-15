# The principal directions of a shear stress that grows linearly with the radius.
#
# tau(r) = tau_R r/R circles the origin counter-clockwise. The matrix [[0, tau], [tau, 0]] is examined in two bases:
#
#     disk    (e_r, e_phi):   sigma = tau (e_r e_phi^T + e_phi e_r^T),   v_1 = (e_r + e_phi)/sqrt(2),   spirals r = r_0 e^phi
#     shaft   (e_phi, e_z):   sigma = tau (e_phi e_z^T + e_z e_phi^T),   v_1 = (e_phi + e_z)/sqrt(2),   helices z = r phi + c
#
# The eigenvectors in the picture are computed with numpy; the thin curves are the formulas on the right.
# The script writes shear_eigenvectors.png.
#
#   python3 shear_eigenvectors.py        (numpy, matplotlib)
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot

R, tau_R = 1.0, 1.0
H = 2.6                      # length of the shaft
blue, orange, ink, fill = '#2a78d6', '#eb6834', '#1d2433', '#e8eff9'


def tau(r):
    return tau_R*r/R


def basis(phi):
    return (np.array([np.cos(phi), np.sin(phi), 0.0]), np.array([-np.sin(phi), np.cos(phi), 0.0]),
            np.array([0.0, 0.0, 1.0]))


def largest(r, phi, body):
    """Largest eigenvalue of sigma and its eigenvector, in x, y, z, and the formula for the eigenvector."""
    e_r, e_phi, e_z = basis(phi)
    a, b = (e_r, e_phi) if body == 'disk' else (e_phi, e_z)
    lmbda, v = np.linalg.eigh(tau(r)*(np.outer(a, b) + np.outer(b, a)))      # eigenvalues in ascending order
    formula = (a + b)/np.sqrt(2)
    v_1 = v[:, -1]*np.sign(v[:, -1] @ formula)                               # v and -v are the same direction
    return lmbda[-1], v_1, formula


# ---------------------------------------------------------------- the formulas against numpy
rng = np.random.default_rng(0)
for body in ('disk', 'shaft'):
    error = 0.0
    for r, phi in zip(rng.uniform(0.01, R, 1000), rng.uniform(0, 2*np.pi, 1000)):
        lmbda, v_1, formula = largest(r, phi, body)
        error = max(error, abs(lmbda - tau(r)), np.abs(v_1 - formula).max())
    print("%-5s  largest deviation of lambda_1 from tau and of v_1 from the formula: %.1e" % (body, error))

# ---------------------------------------------------------------- the picture
pyplot.rcParams.update({'font.size': 13, 'mathtext.fontset': 'stix', 'text.color': ink})
fig = pyplot.figure(figsize=(16, 5.9))
rings = ((0.2, 6), (0.4, 12), (0.6, 12), (0.8, 24), (1.0, 24))               # radius, number of points


def disk(position, title):
    ax = fig.add_axes(position)
    ax.add_patch(pyplot.Circle((0, 0), R, facecolor=fill, edgecolor='#c3c2b7'))
    ax.set(xlim=(-1.2, 1.2), ylim=(-1.2, 1.2), aspect='equal')
    ax.axis('off')
    ax.set_title(title)
    return ax


# the field tau
ax = disk((0.0, 0.0, 0.33, 0.9), r'The field $\tau(r) = \tau_R\, r/R$')
for r, n in rings:
    for phi in 2*np.pi*np.arange(n)/n:
        e_r, e_phi, _ = basis(phi)
        tail, tip = r*e_r - 0.12*tau(r)*e_phi, r*e_r + 0.12*tau(r)*e_phi
        ax.annotate('', tip[:2], tail[:2], arrowprops=dict(
            arrowstyle='-|>', mutation_scale=4 + 9*r, color=blue, lw=1.8, shrinkA=0, shrinkB=0))

# v_1 in the disk
ax = disk((0.33, 0.0, 0.33, 0.9), r'Disk, basis $(e_r, e_\varphi)$: $v_1$ follows spirals')
for k in range(24):
    r = np.geomspace(0.5 if k % 2 else 0.04, R, 100)
    phi = 2*np.pi*k/24 + np.log(r)                                           # r = r_0 e^phi
    ax.plot(r*np.cos(phi), r*np.sin(phi), color=orange, lw=1, alpha=0.5)
for r, n in rings:
    for phi in 2*np.pi*np.arange(n)/n + np.log(r):
        lmbda, v_1, _ = largest(r, phi, 'disk')
        s = np.array([r*basis(phi)[0] - 0.11*lmbda*v_1, r*basis(phi)[0] + 0.11*lmbda*v_1])
        ax.plot(s[:, 0], s[:, 1], color=orange, lw=3.2, solid_capstyle='round')

# v_1 on the surface of the shaft: only what faces the viewer is drawn
ax = fig.add_axes((0.67, -0.03, 0.32, 0.95), projection='3d', computed_zorder=False)
ax.set_proj_type('ortho')
azimuth = -90
ax.view_init(elev=26, azim=azimuth)


def visible(phi, margin=0.04):
    return np.cos(phi - np.radians(azimuth)) > margin


p, z = np.meshgrid(np.linspace(0, 2*np.pi, 121), (0, H))
ax.plot_surface(R*np.cos(p), R*np.sin(p), z, color=fill, shade=False, zorder=0, rcount=2, ccount=120)
p, q = np.meshgrid(np.linspace(0, 2*np.pi, 121), (0, R))
ax.plot_surface(q*np.cos(p), q*np.sin(p), H + 0*p, color='white', shade=False, zorder=2, rcount=2, ccount=120)
ring = np.linspace(0, 2*np.pi, 200)
ax.plot(R*np.cos(ring), R*np.sin(ring), H, color='#8d95a5', lw=1, zorder=3)
for c in 2*np.pi*np.arange(8)/8:
    z = np.linspace(0, H, 400)
    phi = z/R + c                                                            # z = r phi + c
    z = np.where(visible(phi), z, np.nan)
    ax.plot(R*np.cos(phi), R*np.sin(phi), z, color=orange, lw=1, alpha=0.6, zorder=1)
    for z in np.arange(0.2, H - 0.1, 0.36):
        phi = z/R + c
        if visible(phi, 0.12):
            lmbda, v_1, _ = largest(R, phi, 'shaft')
            m = R*basis(phi)[0] + z*basis(phi)[2]
            s = np.array([m - 0.11*lmbda*v_1, m + 0.11*lmbda*v_1])
            ax.plot(s[:, 0], s[:, 1], s[:, 2], color=orange, lw=3.2, solid_capstyle='round', zorder=1)
for r, n in ((0.3, 6), (0.62, 10), (0.94, 16)):                              # tau on the cross section
    for phi in 2*np.pi*np.arange(n)/n:
        e_r, e_phi, e_z = basis(phi)
        t = r*e_r + H*e_z - 0.16*tau(r)*e_phi
        ax.quiver(*t, *(0.32*tau(r)*e_phi), color=blue, lw=1.6, arrow_length_ratio=0.4, zorder=4)
ax.set(xlim=(-1, 1), ylim=(-1, 1), zlim=(0, H))
ax.set_box_aspect((2, 2, H), zoom=1.0)
ax.axis('off')
fig.text(0.83, 0.912, r'Twisted shaft, basis $(e_\varphi, e_z)$: $v_1$ follows helices', ha='center', fontsize=15.6)

fig.savefig('shear_eigenvectors.png', dpi=110, facecolor='white')
