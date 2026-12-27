Archive: https://doi.org/10.5281/zenodo.25679996 (Concept DOI: https://doi.org/10.5281/zenodo.25679995)

# Mode-converting billiard trajectories and failure of two-term Weyl laws for multi-speed systems

Peiwei Wu and Qian Peng · December 27, 2026

Correspondence may be addressed to Peiwei Wu at z5682221@gmail.com.

A ray can return after two flights on different characteristic sheets even when the periodic rays on each sheet have measure zero. The paper constructs smooth examples in which the ordered reflection amplitudes give a nonzero contribution to the wave trace. For the sharp count of positive angular frequencies, every proposed constant second coefficient then fails.

## Reading the paper

- **Theorems A and B** use one ball for each dimension at least three and each curvature tolerance. Sections 3–4 construct the metric and deform the wall. Sections 5–7 derive the trace bound, select the earliest interacting pair and compute the elastic conversion signs. The two elastic boundary conditions are clamped and traction-free.
- **Theorem C** uses a separate three-dimensional uniaxial medium. Sections 9–10 remove the longitudinal modes and the duplicate spectral sign, construct optical metrics with equal radial lengths and compute the physical conversion amplitude. Both coefficients of the electromagnetic wall condition in (2) must be nonzero. The PEC reformulation has magnetoelectric coupling.
- **Theorem D and Lemma 8.1** give sufficient conditions for a sharp two-term law. Section 2 treats every finite word under analytic strict convexity. Section 8 treats smooth second-order sheets with the stated crossing and periodicity exclusions. Its local spectral input is specified in Section 8.1.

The examples leave open the general homogeneous Euclidean Lamé problem. The argument for smooth optical sheets does not cover conical biaxial singularities.

## Files and reproduction

Read [the paper](main.pdf) or build it from [the self-contained source](main.tex). The bibliography and vector diagram are embedded in the TeX file. [Citation metadata](CITATION.cff) lists the authors and the preferred citation. [The companion script](verify.py) uses the Python standard library and requires no input files.

Run these commands in this directory with Python 3.8 or later and a populated Tectonic cache.

~~~sh
python3 -I -B verify.py
/opt/homebrew/bin/tectonic --only-cached main.tex
~~~

The script reports nine groups and exits with status zero on success. The historical filename in its docstring refers to the proof now presented in the paper. Equation numbers are unchanged.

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

The last two groups and the area comparisons are numerical diagnostics. The general claims about all dimensions and parameters, null sets, boundary propagation and spectral limits are proved in the paper. The script is independent of those analytic arguments.
