# The numbers of hanging_rope.tex: the track rope of a cable car, b = 1000 m between two supports at the same
# height, hanging under its own weight.
#
#   python3 hanging_rope.py        (numpy, scipy)
#
# Inextensible rope of length L (the catenary of the tex file):
#     w(x) = a (cosh(b/2a) - cosh((x - b/2)/a)),   2 a sinh(b/2a) = L,
#     force at the supports T = q a cosh(b/2a) = lambda,   horizontal force H = q a.
# Elastic rope of unstretched length L for comparison (elastic catenary, Irvine, Cable Structures, 1981):
#     b = H L/(E A) + (2 H/q) asinh(q L/(2 H)),   T = sqrt(H^2 + (q L/2)^2).
import numpy as np
from scipy.optimize import brentq

# ---------------------------------------------------------------- the rope
# full locked coil rope, d = 50 mm, wire grade 1770 N/mm^2: ArcelorMittal data sheet "Full Locked Coil"
# modulus of a full locked coil rope: EN 1993-1-11, Table 3.1, 160 +- 10 kN/mm^2
g    = 9.81
d    = 50e-3           # m
A    = 1730e-6         # metallic cross section, m^2 (fill factor A/(pi d^2/4) = 0.88)
m    = 14.449          # kg/m
Fmin = 2754e3          # minimum breaking force, N
E    = 160e9           # Pa
q    = m*g             # weight per unit length, N/m

b, L = 1000.0, 1005.0  # span and rope length of the worked example, m


def catenary(L):
    """Inextensible rope of length L > b: parameter a, sag f, angle alpha at the supports, forces H and T."""
    a = brentq(lambda a: 2*a*np.sinh(b/(2*a)) - L, 1e-3*b, 1e6*b)
    z = b/(2*a)
    return a, a*(np.cosh(z) - 1), np.arctan(np.sinh(z)), q*a, q*a*np.cosh(z)


def elastic(L):
    """Elastic rope of unstretched length L: force at the supports."""
    H = brentq(lambda H: H*L/(E*A) + 2*H/q*np.arcsinh(q*L/(2*H)) - b, 1.0, 1e10)
    return np.hypot(H, q*L/2)


# ---------------------------------------------------------------- the worked example
print("rope: q = %.1f N/m, A = %.0f mm^2, fill factor %.3f, density incl. grease %.0f kg/m^3"
      % (q, A*1e6, A/(np.pi*d**2/4), m/A))
print("      weight of the rope qL = %.1f kN, half of it %.1f kN" % (q*L/1e3, q*L/2e3))

a0 = np.sqrt(b**3/(24*(L - b)))                       # shallow rope: sinh z = z + z^3/6
print("\nNewton for 2 a sinh(b/2a) = L, from the shallow-rope estimate a0 = sqrt(b^3/(24 (L - b))):")
a_k = a0
for k in range(4):
    z = b/(2*a_k)
    r = 2*a_k*np.sinh(z) - L
    print("  a_%d = %.4f m   residual %.2e m" % (k, a_k, r))
    a_k -= r/(2*np.sinh(z) - 2*z*np.cosh(z))

a, f, alpha, H, T = catenary(L)
z = b/(2*a)
sigma, eps = T/A, T/(E*A)
print("\nL = %.0f m: a = %.1f m, b/2a = %.5f, cosh = %.5f, sinh = %.5f, tanh = %.5f"
      % (L, a, z, np.cosh(z), np.sinh(z), np.tanh(z)))
print("  sag f = %.2f m (shallow estimate b^2/8a0 = %.2f m), f/b = %.1f %%" % (f, b**2/(8*a0), 100*f/b))
print("  alpha = %.2f deg at the supports" % np.degrees(alpha))
print("  T = qL/(2 sin alpha) = %.1f kN = lambda = q a cosh(b/2a) = %.1f kN" % (q*L/(2*np.sin(alpha))/1e3, T/1e3))
print("  H = q a = %.1f kN (estimate q b^2/(8 f) = %.1f kN), H/T = %.4f" % (H/1e3, q*b**2/(8*f)/1e3, H/T))
print("  sigma = T/A = %.1f MPa, eps = sigma/E = %.4f %%, eps L = %.2f m (slack L - b = %.0f m)"
      % (sigma/1e6, 100*eps, eps*L, L - b))
print("  safety Fmin/T = %.2f;  the elastic rope of the same length: T = %.1f kN" % (Fmin/T, elastic(L)/1e3))

# ---------------------------------------------------------------- failure
sigma_b = Fmin/A
print("\nrope at its minimum breaking force: Fmin/A = %.0f MPa, linear strain Fmin/(E A) = %.2f %%"
      % (sigma_b/1e6, 100*sigma_b/E))
print("rigid rotation by alpha: linear strain cos(alpha) - 1 = %.2f %%" % (100*(np.cos(alpha) - 1)))
z_b = brentq(lambda z: q*b*np.cosh(z)/(2*z) - Fmin, 1e-6, 1.0)
print("the inextensible rope breaks for L - b < %.3f m" % (b*(np.sinh(z_b)/z_b - 1)))

# ---------------------------------------------------------------- the table
print("\nL - b    f      alpha   T       sigma   eps      eps L   Fmin/T   T elastic")
for s in [1.0, 2.0, 5.0, 10.0, 20.0, 50.0]:
    a_s, f_s, al_s, H_s, T_s = catenary(b + s)
    print("%5.0f  %6.1f  %5.1f  %6.0f  %6.0f  %6.3f   %5.2f   %5.1f   %6.0f"
          % (s, f_s, np.degrees(al_s), T_s/1e3, T_s/A/1e6, 100*T_s/(E*A), T_s/(E*A)*(b + s), Fmin/T_s,
             elastic(b + s)/1e3))

# ---------------------------------------------------------------- the plot: T over L - b, elastic rope
print("\nelastic rope, coordinates (L - b in m, T in kN) for pgfplots:")
print(" ".join("(%g,%.0f)" % (s, elastic(b + s)/1e3) for s in [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20,
                                                                    50, 100]))
