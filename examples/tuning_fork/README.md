# A real tuning fork

The experiment of the slides of [chapter 5](../../slides/chapter05.pdf): strike a tuning fork, record it,
measure it, weigh it, and build a finite element model that sounds the same.

| File | |
|---|---|
| [tuning_fork.ipynb](tuning_fork.ipynb) | all steps: FFT, damping, mesh with Gmsh, modes with FEniCS, fit, test, listen |
| [recorder.html](recorder.html) | records with the laptop in the browser and saves a WAV file; also turns a phone recording into one |
| [practice.wav](practice.wav) | a practice recording, so that the notebook can be tried without a fork |
| [practice.py](practice.py) | computes the practice recording |

## What you need

A tuning fork, a wooden and a metal spoon, a calliper, a kitchen scale (better one that shows 0.1 g), a laptop, a quiet
room.

## Step by step

1. **Record** twice, ten seconds each. First hold the fork by its stem with the prongs 2 to 3 cm from the microphone, then
   strike it there: softly with a wooden spoon, then harder with the handle of a metal spoon. Only the hard blow excites the
   second tone f₂. Open `recorder.html` from the file manager with Chrome or Firefox (inside Jupyter it gets no
   microphone) and use the built-in microphone of the laptop, not a headset. The page asks the browser to switch off the
   automatic volume control and the noise suppression, which would falsify the decay.
2. Put the file next to the notebook and write its name into section 1. The **FFT** shows the frequencies f₁ and f₂, the
   **decay** gives the damping ratios ζ₁ and ζ₂. The points have to lie on a straight line; if they do not, record again.
3. **Measure** the fork and write the lengths into section 3. The length and the width of the prongs and the thickness of
   the yoke decide the tone. The calliper cannot reach the yoke: it is the total length minus prongs minus stem.
   **Weigh** the fork: mass divided by the volume of the mesh is the density.
4. FEniCS computes the modes. f₁ gives Young's modulus. Is it right for the material? Does the model predict f₂?
5. Listen to the recording and to the model.

The model has prongs with a rectangular cross section, the same from the yoke to the tip. Check that your fork looks like
that. Do not evaluate a recording with the stem pressed onto a table: there 2 f₁ can be louder than f₁.

The volume can also be measured: put a glass of water on the scale, hang the fork into it on a thread without touching
the glass, and read off how much more the scale shows: 1 g for every cm³.

## Running

Start the notebooks as described in the [README](../../README.md) of the repository and open
`examples/tuning_fork/tuning_fork.ipynb`. It runs in about 15 seconds. Without Docker it also needs Gmsh
(`sudo apt install python3-gmsh` on Debian or Ubuntu). `recorder.html` works offline.
