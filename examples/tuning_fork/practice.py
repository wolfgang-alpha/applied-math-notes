# A practice recording for tuning_fork.ipynb: not a real fork, but computed, so that the notebook can be tried without one.
#
# The frequencies are those of a finite element model whose dimensions differ a little from the ones "measured" in the
# notebook (for example a yoke of 4.15 mm instead of 4.0 mm), with E = 206 GPa and rho = 7830 kg/m^3. The damping,
# the loudness of the modes and the noise of the room are invented. Writes practice.wav.
import numpy as np
from scipy.io import wavfile

rate, seconds = 44100, 10.0
t = np.arange(int(rate*seconds))/rate
blow = 0.5                                            # the fork is struck after half a second

#          frequency  loudness  damping
modes = [(  399.4,     1.00,    2.3e-4),              # the prongs against each other: the tone of the fork
         ( 2513.3,     0.45,    5.5e-4),              # the same with one more node: the clang tone
         ( 6951.7,     0.12,    8.0e-4),
         ( 1437.5,     0.30,    1.2e-2),              # here the stem moves: the hand takes the energy away
         ( 3932.5,     0.15,    1.0e-2)]

s = np.zeros(len(t))
after = t >= blow
for f, a, zeta in modes:
    omega, tau = 2*np.pi*f, t[after] - blow
    s[after] += a*np.exp(-zeta*omega*tau)*np.cos(omega*tau)

rng = np.random.default_rng(5)                        # the room: noise and the hum of the mains
s += 0.004*rng.standard_normal(len(t)) + 0.003*np.sin(2*np.pi*50*t)

wavfile.write('practice.wav', rate, (0.8*32767*s/abs(s).max()).astype(np.int16))
