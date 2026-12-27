# Two-term Weyl laws for multi-speed systems, Lamé elasticity and Maxwell fields

Peiwei Wu and Qian Peng · December 27, 2026

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25679995) · [Citation metadata](CITATION.cff)

Qian Peng is the corresponding author ([qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)).

When pressure and shear waves can convert into one another, following each mode separately can miss entire families of closed rays. The paper compares two outcomes for the sharp count of positive angular frequencies.

## Homogeneous Euclidean elasticity

**Theorem E** gives the two-term Weyl law in a bounded three-dimensional cavity whose smooth compact boundary has nonzero Gaussian curvature almost everywhere. The result applies to smooth walls with positive normal curvatures and to compact real-analytic walls of arbitrary shape, including nonconvex ones. It covers both clamped and traction-free boundaries at constant density and constant Lamé moduli of positive strain energy. The free coefficient includes the Rayleigh wave.

Section 8 starts with a four-flight trajectory in the unit ball. Conversion occurs at every impact, but the return is confined to an isolated angular level. For a general wall, a density point of any positive-volume family would force a formal identity of oriented lines with positive action. Under the stated curvature condition one may choose the density point away from every curvature exception. Appendix A rules out that formal identity for every finite word. Section 8.4 then applies Fact 1.5 of [Capoferri, Friedlander, Levitin and Vassiliev](https://doi.org/10.1007/s12220-023-01269-y) directly.

The proof uses local results of two preprints on [ordinary reflection](https://doi.org/10.5281/zenodo.25514663) and [transmission](https://github.com/zxcipo753/snell-refraction-transmission-billiards-ivrii). Appendix A.1 identifies the inputs. Sections A.2–A.4 treat repeated quadratic contacts, the two residue conditions and the induction over mixed words. The smooth problem remains open here for general walls, including strictly convex bodies defined only by the absence of boundary segments when the curvature condition fails.

## Curved examples and other systems

- **Theorems A and B** construct a smooth strictly convex Riemannian ball in each dimension at least three. A positive-volume family returns after two flights although each pure periodic set is null. Every proposed constant second coefficient fails. Sections 3–7 treat the metric, wall deformation, signed trace, finite systems and Lamé reflection.
- **Theorem C** gives a uniaxial dielectric in three dimensions. Sections 10–11 isolate the positive physical Maxwell spectrum and compute the conversion amplitude when both coefficients of the wall condition (2) are nonzero.
- **Theorem D** treats analytic characteristic geometry with strict convexity for every sheet. Section 2 proves nullity for all finite words. Lemma 9.1 gives a separate sufficient condition for smooth second-order systems with controlled crossings. Conical biaxial singularities lie outside its scope.

## Reproduction

Run the following in this directory with Python 3.8 or later and Tectonic. The [script](verify.py) needs only the Python standard library. The bibliography and vector figure are embedded in the source.

~~~sh
python3 -I -B -W error verify.py
/opt/homebrew/bin/tectonic -X compile main.tex
~~~

The script reports 18 groups. The eight optical groups contain 6,598 exact checks. A separate group evaluates both unit-shear coefficient derivatives over the rationals on an interpolation grid.

| Calculation | What it checks |
| --- | --- |
| Intervals and words | 512 rows, 1,027 transition rates, 4,096 count vectors and the primitive word PPSS |
| Bounds | Rational curvature and time margins, strain endpoints in dimensions 3–150 and 24 Abel moments |
| Elasticity | 40 matrix solves, both cyclic cuts, inactive shear directions and the explicit lower bound |
| Finite systems | Projection and closed-channel identities, 4,096 cycles, sample jet ranks and grazing signs. The real matrix representation of a complex trace gives twice its real part. |
| Spectral cutoffs | 1,024 noncommuting products and the squared norm estimate |
| Maxwell | Frozen curl equations, flux and conversion, vanishing PEC and PMC cross terms, completion symbols at selected covectors |
| Rayleigh branch | Rational brackets for seven parameter values and numerical comparisons with area formulas in dimensions three and five |
| Radial inversion | Nested quadrature on truncated interval families |
| Crystal inversion | Numerical first variation, paired angles, radial length compensation and samples of the inverse derivative difference |
| Boundary coefficients | First derivatives of the two normalized three-dimensional expressions at zero, on 11 rational parameter values |
| Elastic trajectories | Flux and conversion products, the four-flight action, angular derivative and the three-dimensional lower bound |
| Quadratic contacts | Confocal advances, marked endpoint signs and actions, central and parabolic meridians |
| Square classes | Residue examples, flex and norm polynomials, permutations and binary sign calculations |

Quadrature, radial inversion, the crystal perturbation and numerical area comparisons are diagnostics. The script does not establish the generic divisor arguments, induction over arbitrary word lengths, microlocal propagation or spectral limits.
