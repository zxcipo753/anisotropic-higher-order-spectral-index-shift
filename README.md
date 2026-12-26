# A strict index shift for free and clamped spectra of anisotropic higher-order energies

**Peiwei Wu and Qian Peng** · December 27, 2026

[Paper](main.pdf) · [LaTeX source](main.tex) · [Exact checks](verify.py) · [Lean 4 archive](anisotropic-spectral-shift-lean4-l105.tar.xz) · [Checksums](SHA256SUMS.txt)

**Version 1.1.0** adds a partial Lean 4 formalization. The mathematical statements and proofs are unchanged from the [first release on Zenodo](https://doi.org/10.5281/zenodo.25667398). The [concept DOI](https://doi.org/10.5281/zenodo.25667397) covers all versions.

## The comparison

Let $\Omega\subset\mathbb R^d$ be a nonempty bounded connected open set, with integers $d,m\ge2$. For a constant real self-adjoint positive definite map $A$ on symmetric $m$-tensors, consider

$$
q_{A,\Omega}[u]=\int_\Omega\langle A D^m u,D^m u\rangle\,dx.
$$

The free and clamped levels $\mu_j$ and $\lambda_j$ use $H^m(\Omega)$ and $H_0^m(\Omega)$ with the same $L^2$ mass. Numbering starts at one. Theorem 1 gives

$$
\mu_{k+b}<\lambda_k,\qquad b=\binom{d+m-1}{m-1},\qquad k\ge1.
$$

On Lipschitz domains these are eigenvalues counted with multiplicity. Exactly $b$ free eigenvalues vanish. At a clamped eigenvalue $E$, at least $b+\#\{j:\lambda_j\le E\}$ free eigenvalues lie strictly below $E$. On rough domains the result uses min–max levels and requires no assumption of discreteness on the free side.

## Sums of squares

Theorem 2 treats $q[u]=\sum_{j=1}^r\|b_j(-i\nabla)u\|_2^2$ for independent real homogeneous polynomials of degree $m$ with no common nonzero complex zero. Let $\mathfrak I$ be their ideal and $n$ the dimension of the polynomial kernel. The intermediate levels $\lambda_j^*$ use global $H^m$ functions vanishing almost everywhere outside $\Omega$. They agree with $\lambda_j$ for Lipschitz domains.

- One always has $\mu_{k+n}\le\lambda_k^*\le\lambda_k$.
- The first comparison is strict at every index if $\mathfrak I$ contains a nonzero homogeneous polynomial of degree $2m-2$ nonnegative on $\mathbb R^d$.
- Without the sign condition it is still strict at the first $\min(q,r-1)$ indices of every cluster of multiplicity $q$ in the $\lambda_j^*$ list.

Corollary 9 gives strictness at every index for two nonparallel flat boundary patches. One flat patch suffices when $m=2$ or $d=2$. The proof uses tangential derivatives and interior analyticity, with no regularity assumption on the rest of the boundary.

For the trace-free derivative on a Lipschitz domain with connected exterior, Corollary 8 and Section 4.4 give strictness except possibly at the last index of a cluster of multiplicity at least $r$. Even one local product patch as in Corollary 9 gives strictness at every index for this system.

The dimension $n$ lies between $b$ and $m^d$. For the pure derivatives $\partial_j^m$, the monomials whose individual exponents are less than $m$ give $m^d$ zero modes. The polynomial $\xi_1^{2m-2}$ gives strictness. Whether a larger spectral shift holds requires a separate argument.

## Guide to the proof

The [full derivative comparison of Wu and Peng](https://doi.org/10.5281/zenodo.25646963) treats $A=I$ on Lipschitz domains. Section 1 shows why the radial moment argument can fail for anisotropic symbols. Section 2 constructs a differential matrix square root of $Q=\sum b_j^2$ and projects an inverse potential off the full polynomial kernel.

Section 3 applies $L(-i\nabla)$ before dilation. Membership in the ideal keeps the test zero almost everywhere outside the domain. Homogeneity gives the commutator in (11). When there is no nonnegative multiplier, products of symbols with Fourier transforms bound the dimension of the equality space. A finite-dimensional restriction returns the count to the scalar levels.

Section 4 separates affine equivalence from equality of symbols. For the normalized trace-free derivative on a ball, Proposition 11 identifies the positive radial free spectrum with a clamped angular sector. Despite equality for individual trial functions, Theorem 12 gives strict ordering of the full positive lists on every ball. Rotation weights and an extra free trial function of higher angular degree supply the missing index.

## Formalization scope

The Lean 4 companion proves the polynomial kernel bounds given a regular sequence of $d$ forms of degree $m$ in the symbol ideal, the exact counts for full and pure derivatives, and the signed matrix square-root identity.
It verifies the dilation and trial identities under explicit operator and pairing hypotheses and proves the profile isomorphism at nonzero levels for operators $D,T$ satisfying $DT-TD=I$ with $D$ surjective.
The finite-dimensional comparisons take spectral, Fourier and angular trial data as hypotheses, leaving the construction of the regular sequence and the analytic realization of the potentials, trials and spectra to the proofs in the text.

In particular, `fullShift` derives the shifted inequality at a supplied clamped cutoff from trial identities, spectral counts and a spanning hypothesis on the symbols. On the ball, `ballCount` yields $\dim_{\mathbb C}X\le\dim_{\mathbb C}W$ at one cutoff. The conversion to an index inequality is separate. Theorems 1, 2 and 12 and Proposition 11 still require the analytic arguments in the paper.

### Three qualifications for reading the bundle

1. **The angular trial on the ball.** For fixed data, `angularStrict` proves $q(v)<\rho\|v\|^2$. In `ballCount` the hypothesis `hang` supplies `AngularData` when $m\le M$. The transform and its exterior tail are existential witnesses. Under the positivity and Haar measure assumptions here, such data exist exactly when there is a nonzero trial of weight $M+m$ with that strict inequality. Thus the hypothesis can already encode strictness. The paper constructs the trial from a clamped mode and its inverse potential. Lean deduces the missing free mode from the supplied data, spectral splitting and weight bounds.

2. **The projection kernel.** Write $P$ for the finite projection. In `weakCount` the extra hypothesis `hgt` requires $q(x)>\rho\|v(x)\|^2$ whenever $Px=0$ and $v(x)\ne0$. Given `TrialData` and $\rho>0$, this is equivalent to injectivity of $P$ together with $v(0)=0$. In `idealCount`, `forcedEquality` makes the identities in `EqualityData` apply on the entire kernel. With zero boundary data and the stated positivity, the supplied mass, test, commutator and skew identities force injectivity. The spectral splitting and the identification of these abstract maps with the differential operators and Fourier transforms require the analytic argument. `TrialData` alone does not give the count.

3. **The printed statement of `ballCount`.** Three ellipses in `logs/statements.log` (lines 77–94) omit the equality data, profile, projection and angular hypotheses and the conclusion. The full statement appears in `AnisotropicShift/Ball.lean` (lines 71–90). The independent audit checked the complete exported type and the presence of its proof in `AnisotropicShift.ndjson.xz`. The inventory check alone cannot detect truncation of a printed signature.

### Checking the archive

From the package directory, verify the checksums before rebuilding the PDF. Extract into a fresh directory.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
mkdir lean-check
tar -xJf anisotropic-spectral-shift-lean4-l105.tar.xz -C lean-check
python3 -B lean-check/LEAN_BUNDLE/verify_bundle.py
~~~

The archive preserves the original `LEAN_BUNDLE/`, including `SCOPE.md`, `verification.json` and the remote check logs. The 19 modules contain 127 named theorems, 43 definitions and 3 abbreviations. The recorded `nanoda_bin` run checked 40,614 declarations including dependencies and generated declarations. The recorded axiom sets are contained in `propext`, `Classical.choice` and `Quot.sound`.

The Python command checks file hashes, the decompressed export, the declaration inventory and the recorded results. It runs no proof checker. The optional `--inputs` argument refers to the original Zenodo files for version 1.0.0. The manuscript and README in this package have changed since that run.

## Reproduction

Use [Tectonic](https://tectonic-typesetting.github.io/) and Python 3.8 or later with assertions enabled. The script uses the standard library offline. Tectonic may download packages on its first run.

~~~sh
tectonic main.tex
python3 verify.py
~~~

The success line is `PASS: finite exact checks only`. The computations use integer and rational arithmetic. The Sobolev estimates, spectral statements, polynomial ideal argument and general identities are proved analytically. No spectrum is discretized.

| Calculation | Finite scope |
| --- | --- |
| Plates and projection | 250 planar Hessian samples at $\sigma=\pm3/5$, signed cubic curls and the mass fraction $51/100$ on a square |
| Two-point measures | 54 parameter and frequency pairs, five negative differences and three ties. Each tie violates a sampled quadratic-weight identity below. |
| Clifford matrices | All 2,046 basis columns for 1 through 10 generators, checking involutions, anticommutation and one integer linear combination per size |
| Trial functions | Exact polynomial integrals for the eight-component square and the scalar annulus in Example 5, including mass, pairing and energy |
| Dilation | 24 planar checks for $2\le m\le7$ of the polynomial commutator, skew pairing and Gaussian integrals |
| Harmonic symbols | 80 checks in dimensions two and three for $2\le m\le6$ using the real and imaginary parts of $(x_1+i x_2)^m$, including the radial Laplacian |
| Angular trials | 27 pairs of radial polynomials for the construction in Theorem 12, with $d=2,3,5$, $m=2,3,4$ and $M=m,m+1,m+3$. These test the boundary jets, the two norm identities and strict trial quotients, assuming unit angular normalization. |
| Kernel and clusters | 12 pure-power Hilbert series and 2,520 instances of the index arithmetic assuming the bound in Lemma 7 |
| Alternative quadratic weights | 20 formal-gradient calculations, Euler's identity on 4,911 monomials, and 16 Gaussian integrations by parts with complex amplitudes |

For the square trial the three symbol rows are $X^2+XY$, $2XY+Y^2$ and $2Y^2$. The unprojected potential has the single nonzero component $[x(1-x)y(1-y)]^4$. For the annulus the projection leaves opposite constants in the two complementary components.

| Trial domain | Projected potential $R(v)$ | Clamped data $R(u)$ |
| --- | ---: | ---: |
| Unit square | $159128323200/13538339$ | $4598064/67$ |
| Annulus of radii 1 and 2 | $1576960/7173$ | $963040/99$ |

## An alternative calculation for full derivative control

For positive definite $A$ one can also rule out equality by quadratic weights. Here are the identities behind the additional checks. Let $g$ be a nonzero scalar compactly supported potential as in (9). For any real homogeneous $C$ of degree $m-1$, all symbols $\xi_i C$ are in the span of the $b_j$. Thus the corresponding functions $w_i$ belong to the same eigenspace on $\mathcal Z$ by the proof of Lemma 7. Write $F_i=\widehat w_i=\xi_i C\widehat g$ and $X_h=h\cdot x$.

Test the equation for $w_i$ with $X_h^2w_j$ and subtract the conjugate of the reversed test. These tests remain in $\mathcal Z$ by compact support. With $\partial_h=h\cdot\nabla_\xi$, the mass cancels and the energy difference is

$$
0=\int Q\,\partial_h S_{ij}=-\int(\partial_h Q)S_{ij},\qquad
S_{ij}=(\partial_h F_i)\overline{F_j}-F_i\overline{\partial_h F_j}.
$$

For orders zero through two, the derivatives of $F_i$ have the $H^m$ Fourier weight in $L^2$ since polynomial multiples of $w_i$ belong to $H^m$. This gives integrability by Cauchy–Schwarz and justifies integration by parts with expanding cutoffs. The terms differentiating the common amplitude in $S_{ij}$ have zero real part. Consequently, for $G=\nabla Q$,

$$
\int L_{ij}(h,C)|\widehat g|^2=0,\qquad
L_{ij}(h,C)=(h\cdot G)(h_i\xi_j-h_j\xi_i)C^2 .
$$

Set $C=\xi_2^{m-1}$ and $D=\xi_1\xi_2^{m-2}$. The coefficient test treats $G$ as independent variables and checks

$$
\begin{aligned}
(\xi\cdot G)C^2
={}&\frac d4\big[L_{12}(e_1,C+D)-L_{12}(e_1,C-D)\big]\\
&+\sum_{j=2}^d\big[L_{1j}(e_1+e_j,C)-L_{1j}(e_1,C)-L_{1j}(e_j,C)\big].
\end{aligned}
$$

The first term is $dG_1\xi_1 C^2$ since $\xi_2D=\xi_1C$. Each summand is $(G_j\xi_j-G_1\xi_1)C^2$. Integration against $|\widehat g|^2$ annihilates the right side, whereas $\xi\cdot G=2mQ$ makes the left integral positive. The separate Gaussian tests use data outside the eigenfunction hypothesis so the integration-by-parts sign is tested on nonzero values.

## License

See the [MIT license](LICENSE).
