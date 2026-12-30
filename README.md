# Two-term Weyl laws for multi-speed systems, Lamé elasticity and Maxwell fields

Peiwei Wu and Qian Peng · December 27, 2026

Qian Peng is the corresponding author ([qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)).

**The [revised source](main.tex) contains Theorems A–G.** The [archived PDF](main.pdf) and [citation metadata](CITATION.cff) describe the published [Zenodo record](https://doi.org/10.5281/zenodo.25681776), which contains Theorems A–E. The PDF has not been rebuilt from the revision. The [concept DOI](https://doi.org/10.5281/zenodo.25679995) covers the release history.

The counts use positive angular frequencies and include multiplicity. Can the second Weyl coefficient be read off by studying each wave speed separately? A pressure wave and a shear wave can advance by complementary angles. Each rotation has irrational angle, yet together they return the incoming state. The spectral effect depends on the sum of the amplitudes of the returning paths.

## Converted waves on a curved ball

- **A.** In every dimension at least two, one nontrapping, strictly convex Riemannian ball works for all constant Lamé moduli of positive strain energy. The pure periodic sets are null. Both the clamped and traction-free counts fail to have a constant second coefficient. In dimensions at least three the deformed boundary has no open umbilic patch.
- **B.** On the same ball the sharp two-term law for finitely many scalar speeds holds precisely when the constant space of allowed boundary values splits over the distinct speeds. Bounded self-adjoint bulk and trace perturbations may mix the summands.
- **C.** A three-dimensional radially uniaxial dielectric distinguishes converting perfect electromagnetic conductor conditions from the electric and magnetic endpoints. The result counts the positive physical spectrum on both the spherical and deformed tables.
- **F.** For these elastic and optical examples and for two scalar speeds, the second term is the local coefficient plus a finite sum of odd, absolutely continuous periodic functions whose derivatives belong to weak $L^2$. The Hölder exponent $1/2$ is sharp. Complete conversion on a closed band together with a positive measure of even finite intervals characterizes failure of square integrability for its density. The expansion extends to orthogonal groups of at most two speeds preserved by the boundary projection. The local coefficient uniquely minimizes the normalized limsup error. Even when the oscillation is nonzero, every frequency window of vanishing width has mass of smaller order than the boundary term.
- **G.** For every finite scalar speed list the correction is uniformly almost periodic, Hölder continuous and locally absolutely continuous in frequency. The closed channel in a three-speed example breaks odd symmetry. The power bound on narrow windows takes the high-frequency limsup at fixed width.

Sections 3–7 give the metric, the common wall deformation, the signed trace and the two reflection calculations. Sections 10–11 treat the Maxwell completion, radial inversion and transport. Section 12 sums all balanced paths by a walk on the integers. Removing a wall patch deletes sites of the walk. The surviving component is a finite interval or the whole line. Section 13 treats several rotations at once. Continuing a normal root around its threshold reverses the sign of exactly one speed block. The resulting determinant identity controls the sum over histories even after sites have been deleted. Translation along directed intervals with outgoing half-lines excludes singular spectral mass in the limiting windows.

## Two settings with a constant second term

**D.** Section 2 excludes positive-measure periodic sets for all finite regular words under analytic characteristic geometry and strict convexity for each sheet. The spectral assertion assumes separated principal eigenvalues of constant multiplicity and regular elliptic boundary conditions. Lemma 9.1 gives a criterion with smooth crossings and uses only active periodic paths. Section 11.5 gives a quasianalytic extension and examples simultaneously in every Gevrey class of order greater than one.

**E.** For a bounded smooth three-dimensional Euclidean cavity with Gaussian curvature nonzero almost everywhere, both homogeneous Lamé problems have sharp two-term laws. The free coefficient includes the Rayleigh wave. The hypotheses allow nonconvex real-analytic boundaries. Strict convexity by secants alone does not imply the curvature condition.

Section 8 distinguishes a single four-flight return from a periodic family. A density point of a family would give a formal identity with positive optical action. Appendix A rules this out using local results from the preprints on [ordinary reflection](https://doi.org/10.5281/zenodo.25514663) and [transmission](https://doi.org/10.5281/zenodo.25227524). Section 8.4 gives a computable order for a fixed word length and curvature-jet bound, with a local sublevel estimate. Section 8.5 applies Fact 1.5 of [Capoferri, Friedlander, Levitin and Vassiliev](https://doi.org/10.1007/s12220-023-01269-y). Theorems A–D, F and G are independent of the two formal-optics preprints.

## Companion calculations

Run the following in this directory with Python 3.8 or later. The [script](verify.py) uses the standard library. The bibliography and vector figure are embedded in the LaTeX source.

~~~sh
python3 -I -B -W error verify.py
~~~

The 21 groups include 6,598 exact checks in eight optical groups.

| Calculation | Scope |
| --- | --- |
| Intervals and words | 512 rows with both choices of exponents, 1,027 transition rates, 4,096 count vectors and the primitive word PPSS |
| Bounds | Curvature and time margins, strain endpoints in dimensions 2–150 and 24 Abel moments |
| Elasticity | 50 matrix solves, both cyclic cuts, inactive shear directions and the three-dimensional lower bound of 9/10,000 |
| Finite systems | Projection and closed-channel identities, 4,096 cycles, cumulative jet ranks and grazing signs |
| Spectral cutoffs | 1,024 noncommuting products and the squared norm estimate |
| Maxwell | Frozen curl equations, flux and conversion, PEC and PMC cross terms and completion symbols at selected covectors |
| Rayleigh branch and radial inversion | Seven rational root brackets, numerical area comparisons in dimensions three and five, nested quadrature, first variations and radial length compensation |
| Boundary coefficients | Unit-shear first derivatives on 11 rational interpolation nodes |
| Returning paths | 150 exact diagonal moments through ten flights, direct word sums, the four-flight harmonic and a completely converting two-site cycle |
| Interval densities | 36 exact midpoint resolvents for three coins on intervals of one to twelve sites |
| Principal minors | 24 real and 8 complex sign changes for open, repeated and closed channels |
| Optical geometry | Flux, the four-flight action and angular derivative, confocal advances, marked endpoint signs, meridian restrictions, residue and norm polynomials, permutations and sign calculations |

Quadrature and floating-point comparisons are diagnostics. The finite tests prove no general propagation, nondegeneracy, spectral continuity or asymptotic statement. The proofs are analytic and algebraic.
