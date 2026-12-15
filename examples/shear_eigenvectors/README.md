# The principal directions of a circling shear stress

![Three pictures: arrows circling the centre of a disk, longer towards the rim; eigenvectors in the disk, lying on spirals at 45 degrees to the radius; eigenvectors on the surface of a twisted shaft, lying on helices at 45 degrees to the axis](shear_eigenvectors.png)

A shear stress τ circles the origin counter-clockwise, zero at the centre and growing linearly to its maximum at
the rim, τ(r) = τ_R·r/R. In which direction does the largest principal stress of

    σ = [[0, τ], [τ, 0]]

act? Mohr's circle (chapter 4) has the centre 0 and the radius τ, so the eigenvalues are ±τ, and the eigenvector v₁ of
the largest one, +τ, is the diagonal between the two basis vectors. The radius changes the size of the principal
stress, not the angle of 45°. What this looks like depends on the basis the matrix belongs to:

| Basis | Eigenvector v₁ | Curves that follow v₁ |
|---|---|---|
| (e_r, e_φ), in the disk | (e_r + e_φ)/√2, in x, y: (cos(φ + 45°), sin(φ + 45°)) | dr/dφ = r: the logarithmic spirals r = r₀·e^φ |
| (e_φ, e_z), in a twisted shaft | (e_φ + e_z)/√2 | at the radius r: the helices z = r·φ + c |

At r = 0 the stress vanishes, every direction is an eigenvector, and v₁ is not defined.

The shaft belongs to exercise 5 of chapter 4: τ(r) is the shear stress of torsion. Chalk is brittle and cracks
perpendicular to v₁, so a twisted piece of chalk breaks along a helix, too.

The disk shows the geometry of the eigenvectors, but it is not in equilibrium by itself. The shear stress
σ_rφ = τ_R·r/R has the divergence 3τ_R/R in the direction e_φ, which a body force would have to balance. The
stress in the shaft is in equilibrium without one.

## Files

| File | |
|---|---|
| [shear_eigenvectors.py](shear_eigenvectors.py) | computes the eigenvectors with numpy, compares them with the formulas and writes the picture |
| [shear_eigenvectors.html](shear_eigenvectors.html) | the same pictures to play with: read off λ₁ and v₁ at any point, add the second eigenvector, turn the shaft |

## Running

`python3 shear_eigenvectors.py` in this folder; it needs numpy and matplotlib, not FEniCS. GitHub shows only the source
of the HTML page: clone the repository and open the file in a browser. It works offline.
