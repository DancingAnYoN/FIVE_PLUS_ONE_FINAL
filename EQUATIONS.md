# Equations implemented in MMIEF

Reference: R. L. Marsa and M. W. Choptuik, *Black-hole–scalar-field
interactions in spherical symmetry*, Phys. Rev. D **54** 4929 (1996),
https://arxiv.org/abs/gr-qc/9607034.

## Conventions and gauge

We set G=c=1, use metric signature (-+++), and the sign convention
`K_ij = -1/2 L_n gamma_ij`.

\[
 ds^2=-\alpha^2dt^2+a^2(dr+\beta\,dt)^2+J^2d\Omega^2,\qquad
 J(t,r)=r+f(t),\qquad \alpha=a(1-\beta).
\]

A dot denotes \(\partial_t\), a prime denotes \(\partial_r\).
The advanced null coordinate is \(v=t+r\); radial null speeds are
\(c_{\rm in}=-1\), \(c_{\rm out}=1-2\beta\).

\[
 A=K^r{}_r,\qquad B=K^\theta{}_\theta,\qquad
 \Phi=\partial_r\varphi,\qquad
 \Pi=\frac{a}{\alpha}(\partial_t\varphi-\beta\Phi).
\]

The lapse, shift and radial curvature component are reconstructed:

\[
\begin{aligned}
 A&=B+JB'-\frac{4\pi J}{a}\Phi\Pi,\\
 \dot f&=\left.\frac{4\pi J^2}{a^2}(\Phi+\Pi)^2\right|_{r=r_h},\\
 \beta&=\frac{\dot f+aJB}{1+aJB},\\
 \alpha&=\frac{a(1-\dot f)}{1+aJB}.
\end{aligned}
\]

The apparent horizon is kept at \(r_h=2M_0\), with
\(a(t,r_h)J(t,r_h)B(t,r_h)=1\) and physical horizon mass \(M_h=J_h/2\).

## What is evolved and what is solved

The fields integrated in time are \(B,\Phi,\Pi,\varphi\) and \(f\):

\[
\boxed{\begin{aligned}
 \dot B&=\beta B'+a(1-\beta)B(A+2B)
     +\frac{1-\beta}{J^2}\left(a-\frac1a\right)
     +\frac{\beta'}{aJ},\\
 \dot\Phi&=[\beta\Phi+(1-\beta)\Pi]',\\
 \dot\Pi&=\frac1{J^2}\left[J^2(\beta\Pi+(1-\beta)\Phi)\right]'
      -\frac{2\dot f}{J}\Pi,\\
 \dot\varphi&=\beta\Phi+(1-\beta)\Pi,\\
 \dot f&=\left.\frac{4\pi J^2}{a^2}(\Phi+\Pi)^2\right|_{r_h}.
\end{aligned}}
\]

At every RK4 stage, before the right-hand side is evaluated, \(a\) is solved
from the Hamiltonian constraint (through the Misner–Sharp mass, next section)
and \(A\) from the momentum constraint. The Einstein equation

\[
 \dot a=-a^2(1-\beta)A+(a\beta)'
\]

is therefore never integrated; it holds to truncation error for the solved
\(a\). An earlier version of the code also integrated it, then overwrote
\(a\) by the Hamiltonian solve at every stage, which gave the same results
to round-off.

Terminology: both independent Einstein constraints are enforced at every RK4
stage, up to discretization and the approximate outer scalar boundary
condition. This is a *constraint-solved* formulation, not a *fully
constrained* one in the strict ADM sense, because the angular curvature
\(B\) is still evolved.

## Constraints

\[
\boxed{\begin{aligned}
 0 &= a'+\frac{a^3-a}{2J}+\frac{a^3J}{2}B(2A+B)
             -2\pi Ja(\Phi^2+\Pi^2),\\
 0 &= B'+\frac{B-A}{J}-\frac{4\pi}{a}\Phi\Pi,\\
 0 &= \Phi-\partial_r\varphi.
\end{aligned}}
\]

The spherical Misner–Sharp mass obeys

\[
 m=\frac J2\left(1-\frac1{a^2}+J^2B^2\right),\qquad
 m'=4\pi J^2\left[\frac{\Phi^2+\Pi^2}{2a^2}
                     +\frac{JB}{a}\Phi\Pi\right].
\]

At every RK4 stage the mass ODE is integrated outward from the horizon value
\(m(J_h)=J_h/2\) (which is \(aJB=1\) there) with one radial RK4 step per
grid interval, using fourth-order midpoint interpolation of \(B,\Phi,\Pi\),
and \(a=[1-2m/J+(JB)^2]^{-1/2}\) is reconstructed on every grid point.
\(A\) then follows pointwise from the momentum constraint, using the same
discrete \(B'\) as the right-hand side, so the discrete momentum residual
is zero. The Hamiltonian residual, evaluated independently with finite
differences, is written to `diagnostics.csv`.

## Initial data

Set \(M_0=1\), \(f(0)=0\), \(r_h=2M_0\).
Start from a Gaussian profile with a smooth cutoff near the horizon:

\[
 \varphi_0=\varepsilon\,\chi(r)
       \exp[-(r-r_0)^2/\sigma^2],\qquad
 \Phi_0=\varphi'_0,\qquad
 \Pi_0=\Phi_0+\frac{\varphi_0}{r(1-\beta_0)}.
\]

The initial metric is not kept exactly Schwarzschild when \(\varepsilon\ne0\).
The constraints fix only two of \(a_0, A_0, B_0\); the third, \(A_0\), is a
free choice of the initial hypersurface. We solve the two constraints radially
for \(m\) and \(B_0\), with \(a_0(r)=[1-2m(r)/r+(rB_0(r))^2]^{-1/2}\) and
\(A_0\) chosen by `kr_ansatz` in the parameter file:

- `"marsa_choptuik"` (default), Eq. (5.5) of the paper:
\[
 A_0(r)=-\frac{2m(r)(r+m(r))}{[r(r+2m(r))]^{3/2}}.
\]
- `"fortran"`, `set_kr` of `fortran_three_plus_one` (`marsa_MMIEF_v2.f`, `cc = 1`,
  `k1 = 0` at \(t=0\); its units \(4\pi G=1\) converted to \(G=1\)), with
  \(q=1+arB\):
\[
 A_0=\frac{1}{qa}\left[\frac{(2-q-a^2/q)(q+1)}{2r}+2\pi r(\Phi^2+\Pi^2)\right].
\]
  With the constraints, \(X\equiv arB-a^2+1\) obeys
  \(X'=-2\pi r(\Pi-\Phi)^2+O(X)\), so \(X=0\) wherever \(\Pi=\Phi\). \(X=0\)
  means \(B_0=B_S(m(r),r)\) and \(a_0=a_S(m(r),r)\), the slice of an ingoing
  Vaidya shell in IEF form.

Both choices give exact Schwarzschild data in vacuum. Outside the pulse the
momentum constraint gives \(B_0=B_S(M_\infty,r)+C/r\). With (5.5),
\(C\approx-M_{\rm pulse}/23\) for the default pulse, so the outer region is
Schwarzschild on a slightly tilted, not an IEF, slice (shift at infinity
\(\approx C\)). With `"fortran"`, \(C=X(\infty)\), which is smaller by a
factor of about 300 for the Fortran's default pulse.

At the horizon, in the scalar-free cutoff region,
\(m(r_h)=M_0\), \(B(r_h)=1/(2\sqrt2M_0)\).

The unperturbed Schwarzschild fields are

\[
 a_S=\sqrt{1+2M/r},\quad
 B_S=\frac{2M(r+2M)}{[r(r+2M)]^{3/2}},\quad
 A_S=-\frac{2M(r+M)}{[r(r+2M)]^{3/2}},\quad
 \beta_S=\frac{2M}{r+2M}.
\]

## Outer and inner boundaries

- Inner boundary: fixed apparent-horizon coordinate \(r=r_h\), with
  one-sided spatial derivatives and no imposed incoming physical scalar
  characteristic from the excised interior.
- Outer boundary: approximate outgoing waves. The scalar condition is

\[
 (1-\beta)(\Pi+\Phi)
 +\frac{1-2\beta+\dot f}{J}\varphi\simeq0.
\]

It changes only \(\Pi\) at the last grid point. Because \(a\) at
\(r_{\max}\) enters this condition and the outer \(\Pi\) enters the mass
integral over the last two intervals, the two are iterated to convergence at
each stage. For \(B\) the falloff \(B\sim J^{-2}\) gives the outgoing
condition \((\partial_t+c_{\rm out}\partial_r)(J^2B)=0\).
All finite-boundary conditions are approximate; boundary reflections must
be checked by increasing \(r_{\max}\).

## Numerical discretization

Uniform fixed grid \(r_i=r_h+i\Delta r\), with
\(J_i(t)=r_i+f(t)\), and Courant factor \(C=\Delta t/\Delta r\).
Interior finite differences are fourth-order:

\[
 (D_ru)_i=\frac{u_{i-2}-8u_{i-1}+8u_{i+1}-u_{i+2}}{12\Delta r}.
\]

The PDE system becomes ODEs by Method of Lines and is advanced with
classical RK4. The effective timestep is reduced automatically if the
computed radial scalar characteristic speed exceeds one in magnitude.

A sixth-order KO filter and Schwarzschild well-balancing (the discrete
\(\dot B\) of exact Schwarzschild data is subtracted, so the vacuum stays
static to round-off) are used as numerical stabilizers. These are implementation choices and must be tested
under refinement.

## Waveforms and diagnostics

Fixed-areal-radius observers have moving numerical locations
\(r_{obs}(t)=J_{obs}-f(t)\). The radii are set by `observers.J` in the parameter file.
Also export the asymptotically normalized EF time \(T=t-f(t)\).

For weak fields, we expect \(\ell=0\) Schwarzschild scalar QNM ringing,
and ultimately a generic fixed-radius Price tail \(\varphi\sim T^{-3}\).
The GLMakie QNM and local-power estimators are exploratory until
convergence and boundary tests are completed.
