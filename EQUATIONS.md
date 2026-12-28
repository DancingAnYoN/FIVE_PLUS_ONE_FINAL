# Equations implemented in MMIEF (D dimensions, default 5+1)

References:

- P. Rykała, *Wonders of Self-Gravitating Scalar Fields*, notes of
  12.11.2026 (`EINSTEIN_KELIN_GORDON_SYSTEM-5.pdf`), Part 5: the
  Einstein–Klein–Gordon system in MMIEF gauge for general \(D\ge4\)
  (Sec. 5.1), in 3+1 (Sec. 5.2) and in **5+1 (Sec. 5.3, Eqs. 112–131)**.
- R. L. Marsa and M. W. Choptuik, *Black-hole–scalar-field
  interactions in spherical symmetry*, Phys. Rev. D **54** 4929 (1996),
  https://arxiv.org/abs/gr-qc/9607034 (the 3+1 method this code started from).

The code is written for a general spacetime dimension \(D=n+2\ge4\), where
\(n=D-2\) is the dimension of the symmetry spheres. The parameter file sets
\(D\) with `[physics] dimension`; the default is \(D=6\) (\(n=4\)), the 5+1
system. \(D=4\) reproduces the 3+1 solver of `tails_three_plus_one`
(branch `reconstruction`) and is kept as a regression check.
The boxed equations are written for general \(n\); the 5+1 values are
given next to them.

## Conventions and gauge

We set \(G_D=c=1\), so \(\kappa_D=8\pi G_D=8\pi\); use metric signature
\((-+\cdots+)\), MTW curvature conventions, and \(K_{ij}=-\tfrac12\mathcal L_n\gamma_{ij}\).

\[
 ds^2=-\alpha^2dt^2+a^2(dr+\beta\,dt)^2+J^2d\Omega_n^2,\qquad
 J(t,r)=r+f(t),\qquad \alpha=a(1-\beta).
\]

A dot denotes \(\partial_t\), a prime denotes \(\partial_r\).
The advanced null coordinate is \(v=t+r\); radial null speeds are
\(c_{\rm in}=-1\), \(c_{\rm out}=1-2\beta\).

\[
 A=K^r{}_r,\qquad B=K^\theta{}_\theta,\qquad K=A+nB,\qquad
 \Phi=\partial_r\varphi,\qquad
 \Pi=\frac{a}{\alpha}(\partial_t\varphi-\beta\Phi).
\]

With \(Q=aJB\), the lapse, shift and radial curvature component are
reconstructed (PDF Eqs. 114–120, 131):

\[
\begin{aligned}
 A&=B+JB'-\frac{\kappa_D J}{n\,a}\Phi\Pi
   &&\text{(5+1: } \kappa_6J\Phi\Pi/(4a)\text{)},\\
 \dot f&=\left.\frac{\kappa_D J^2}{n(n-1)\,a^2}(\Phi+\Pi)^2\right|_{r=r_h}
   &&\text{(5+1: } \kappa_6/12\text{)},\\
 \beta&=\frac{\dot f+Q}{1+Q},\qquad
 \alpha=\frac{a(1-\dot f)}{1+Q}.
\end{aligned}
\]

The apparent horizon (\(\theta_+=\tfrac nJ(\tfrac1a-JB)=0\), i.e. \(Q=1\)) is
kept at \(r_h=2M_0\). The PDF leaves the derivation of the locking law
\(\dot f\) open ("Derivation TBD"); it was checked symbolically here: with
\(B=1/(aJ)\), \(a'\) and \(B'\) from the two constraints, \(\dot a\) from
\(\dot a=-a^2(1-\beta)A+(a\beta)'\) and \(\dot B\) from the evolution equation
below, \(\partial_tQ|_{r_h}=0\) has the single solution
\(\dot f=\kappa_DJ^2(\Pi+\Phi)^2/(n(n-1)a^2)\) for \(n=2,3,4\).

**Units.** \(M_0\) is the length unit of a run: the initial horizon radius is
\(r_h=2M_0\) in every \(D\). In \(D=4\) it is the Schwarzschild mass. In \(D\)
dimensions the Schwarzschild–Tangherlini mass parameter is
\(\mu_0=(2M_0)^{D-3}\) (\(F=1-\mu/J^{D-3}\)); the ADM mass is
\(M_{\rm ADM}=(D-2)\Omega_{D-2}\mu/(16\pi)\), \(=2\pi\mu/3\) in \(D=6\).
The only mass the code writes is the horizon scale \(M_h=J_h/2\), half the
apparent-horizon areal radius.

## What is evolved and what is solved

The fields integrated in time are \(B,\Phi,\Pi,\varphi\) and \(f\)
(PDF Eqs. 123–127):

\[
\boxed{\begin{aligned}
 \dot B&=\beta B'+a(1-\beta)B(A+nB)
     +\frac{(n-1)(1-\beta)}{J^2}\left(a-\frac1a\right)
     +\frac{\beta'}{aJ},\\
 \dot\Phi&=[\beta\Phi+(1-\beta)\Pi]',\\
 \dot\Pi&=\frac1{J^n}\left[J^n(\beta\Pi+(1-\beta)\Phi)\right]'
      -\frac{n\dot f}{J}\Pi,\\
 \dot\varphi&=\beta\Phi+(1-\beta)\Pi,\\
 \dot f&=\left.\frac{\kappa_D J^2}{n(n-1)a^2}(\Phi+\Pi)^2\right|_{r_h}.
\end{aligned}}
\]

For 5+1 (\(n=4\)): \(a(1-\beta)B(A+4B)+3(1-\beta)(a-1/a)/J^2\) and
\(\partial_t(J^4\Pi)=\partial_r[J^4(\beta\Pi+(1-\beta)\Phi)]\). Expanding the
\(\Pi\) equation with \(\dot f=\beta-(1-\beta)Q\) gives the PDF's Eq. (127),
\(\dot\Pi=[\beta\Pi+(1-\beta)\Phi]'+4(1-\beta)(aB\Pi+\Phi/J)\).

At every RK4 stage, before the right-hand side is evaluated, \(a\) is solved
from the Hamiltonian constraint (as a radial ODE, next section)
and \(A\) from the momentum constraint. The Einstein equations

\[
 \dot a=-a^2(1-\beta)A+(a\beta)',
\]

and the PDF's Eq. (122) for \(\dot A\) are therefore never integrated; they hold to
truncation error for the solved \(a\) and \(A\).

Terminology: both independent Einstein constraints are enforced at every RK4
stage, up to discretization and the approximate outer scalar boundary
condition. This is a *constraint-solved* formulation, not a *fully
constrained* one in the strict ADM sense, because the angular curvature
\(B\) is still evolved.

## Constraints

(PDF Eqs. 82–83; 5+1: Eqs. 118–119.)

\[
\boxed{\begin{aligned}
 0 &= a'+\frac{(n-1)(a^3-a)}{2J}+\frac{a^3J}{2}B\big(2A+(n-1)B\big)
             -\frac{\kappa_D}{2n}Ja(\Phi^2+\Pi^2),\\
 0 &= B'+\frac{B-A}{J}-\frac{\kappa_D}{n\,a}\Phi\Pi,\\
 0 &= \Phi-\partial_r\varphi.
\end{aligned}}
\]

For 5+1: \(\tfrac{3}{2J}(a^3-a)\), \(B(2A+3B)\), \(\kappa_6/8\) and \(\kappa_6/(4a)\).

No mass function is used (the PDF's Misner–Sharp sections are empty, and the
code does not need one). At every RK4 stage the Hamiltonian constraint, with
\(A\) eliminated through the momentum constraint, is integrated as a radial ODE
for \(a\):

\[
 a'=-\frac{(n-1)(a^3-a)}{2J}-\frac{a^3J}{2}B\big[(n+1)B+2JB'\big]
    +\frac{\kappa_D}{n}a^2J^2B\,\Phi\Pi+\frac{\kappa_D}{2n}aJ(\Phi^2+\Pi^2),
\]

outward from the apparent horizon, where \(aJB=1\) gives \(a_h=1/(J_hB_h)\),
with one radial RK4 step per grid interval. The unknown is the deviation
\(\delta a=a-a_T(J)\) from the Tangherlini value, and \(B'\) is taken as
\(B_T'(J)+D_r(B-B_T)\) (analytic vacuum part, fourth-order differences of the
remainder), with fourth-order midpoint interpolation of the remainders and of
\(\Phi,\Pi\) (one-sided on the first and last interval). Vacuum
Tangherlini data are therefore reproduced to round-off; the steep \(D=6\)
vacuum \(B\sim\mu/J^4\) near the horizon is never differenced.
The subtracted background is the hole of the current horizon radius
\(2M_0+f(t)\), so no static remainder \(\propto f\) is left at the horizon after
accretion; \(\partial_r\beta\) in the \(B\) equation is split the same way, with
\(\beta_T=1-1/a_T^2\).
\(A\) then follows pointwise from the momentum constraint with the same
discrete \(B'\), so the discrete momentum residual is zero. The Hamiltonian
residual, evaluated independently with plain finite differences, is written
to `diagnostics.csv`.

## Initial data

Set \(M_0=1\), \(f(0)=0\), \(r_h=2M_0\).
Start from a Gaussian profile, ingoing to leading order in \(1/J\)
(\(J^{n/2}\varphi=g(t+r)\)), optionally (`cutoff = true`) multiplied by a
\(C^\infty\) cutoff \(\chi\) that vanishes near the horizon. The cutoff is off
by default: \(\chi\) is not analytic, its spectrum decays only like
\(e^{-c\sqrt{k}}\), and where it overlaps the pulse it adds high-frequency
content the grid cannot resolve. In \(D=6\) that content dominates the signal
after the ringdown (see VALIDATION.md):

\[
 \varphi_0=\varepsilon\,\chi(r)
       \exp[-(r-r_0)^2/\sigma^2],\qquad
 \Phi_0=\varphi'_0,\qquad
 \Pi_0=\Phi_0+\frac{n}{2}\,\frac{\varphi_0}{r(1-\beta_0)}.
\]

Without the cutoff \(\varphi(r_h)=\varepsilon e^{-(r_h-r_0)^2/\sigma^2}\) is
tiny but not zero; nothing in the construction requires it to vanish.

The initial metric is not kept exactly Schwarzschild–Tangherlini when
\(\varepsilon\ne0\). The constraints fix only two of \(a_0, A_0, B_0\); the
third, \(A_0\), is a free choice of the initial hypersurface. We integrate
the Hamiltonian constraint for \(a_0\) and the momentum constraint for \(B_0\)
outward from the horizon (as deviations from the Tangherlini slice, which they
equal at \(r_h\)), with \(A_0\) chosen by `kr_ansatz` in the parameter file:

- `"marsa_choptuik"` (default): the Tangherlini \(A\) written through the
  local \(a\) (in vacuum \(a^2=1+h\)),
\[
 A_0(r)=-\frac{(n-1)(a^4-1)}{2r\,a^3}.
\]
  In \(D=4\) this is Eq. (5.5) of Marsa & Choptuik,
  \(-2m(r+m)/[r(r+2m)]^{3/2}\), with \(m\) replaced by \(r(a^2-1)/2\).
- `"fortran"`, `set_kr` of `fortran_three_plus_one` (`marsa_MMIEF_v2.f`,
  `cc = 1`, `k1 = 0` at \(t=0\); its units \(4\pi G=1\) converted to
  \(G=1\)), generalised to \(D\) dimensions, with \(q=1+arB\):
\[
 A_0=\frac{1}{qa}\left[\frac{(n-1)(2-q-a^2/q)(q+1)}{2r}
     +\frac{\kappa_D}{2n}r(\Phi^2+\Pi^2)\right].
\]
  With the constraints, \(X\equiv arB-a^2+1\) obeys
  \(X'=-\tfrac{\kappa_D}{2n}r(\Pi-\Phi)^2+O(X)\) (checked symbolically for
  \(n=2,3,4\)), so \(X=0\) wherever \(\Pi=\Phi\): the slice of an ingoing
  Vaidya shell in IEF form. For \(n=2\) this is exactly the Fortran formula.

Both choices give exact Schwarzschild–Tangherlini data in vacuum.

At the horizon \(a(r_h)=\sqrt2\), \(B(r_h)=1/(\sqrt2\,r_h)\), so \(aJB=1\).

The unperturbed Schwarzschild–Tangherlini fields in IEF slicing are, with
\(h=\mu/J^{n-1}\),

\[
 a_T=\sqrt{1+h},\quad
 B_T=\frac{h}{J\sqrt{1+h}},\quad
 A_T=-\frac{(n-1)h(2+h)}{2J(1+h)^{3/2}},\quad
 \beta_T=\frac{h}{1+h},\quad \alpha_T=\frac1{\sqrt{1+h}}.
\]

These satisfy both constraints and \(\dot a=\dot B=0\) with \(\dot f=0\)
(checked symbolically for \(n=2,3,4\)).

## Outer and inner boundaries

- Inner boundary: fixed apparent-horizon coordinate \(r=r_h\), with
  one-sided spatial derivatives and no imposed incoming physical scalar
  characteristic from the excised interior.
- Outer boundary: approximate outgoing waves. The scalar condition is the
  Sommerfeld condition \((\partial_t+c_{\rm out}\partial_r)(J^{n/2}\varphi)=0\),

\[
 (1-\beta)(\Pi+\Phi)
 +\frac n2\,\frac{1-2\beta+\dot f}{J}\varphi\simeq0.
\]

It changes only \(\Pi\) at the last grid point. Because \(a\) at
\(r_{\max}\) enters this condition and the outer \(\Pi\) enters the \(a\)
integration over the last two intervals, the two are iterated to convergence at
each stage. \(\Phi\) at the last point obeys the radial derivative of the same
condition. For \(B\) the Tangherlini falloff \(B\sim\mu/J^{n}\) gives the
outgoing condition \((\partial_t+c_{\rm out}\partial_r)(J^nB)=0\).
All finite-boundary conditions are approximate (the \(J^{n/2}\) falloff of an
outgoing wave holds only to leading order in \(1/J\) for \(n>2\)); boundary
reflections must be checked by increasing \(r_{\max}\).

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

A sixth-order KO filter and vacuum well-balancing (the discrete
\(\dot B\) of exact Schwarzschild–Tangherlini data is subtracted, so the vacuum
stays static to round-off) are used as numerical stabilizers. These are
implementation choices and must be tested under refinement.

Two optional terms (both off by default) remove numerical errors of the scalar
field that otherwise stay behind after the pulse has passed:

- `ko_horizon` \(=\sigma_h\): the KO filter skips the three points nearest the
  horizon, so a mode living on the horizon point decays only at the rate
  \(\approx0.2\,\sigma_{KO}/\Delta r\). With \(\sigma_h>0\), \(\Phi\) and \(\Pi\) get
  \(\mp(\sigma_h/64\Delta r)\,\Delta^6\) at these points (signs \(-,+,-\)), where
  \(\Delta^6\) is the sixth difference of the seven innermost points. This is
  \(O(\Delta r^5)\).
- `phi_constraint_speed` \(=v\): \(\dot\varphi=\beta\Phi+(1-\beta)\Pi+v(\varphi'-\Phi)\).
  The added term vanishes for exact solutions. The error \(C=\varphi'-\Phi\),
  constant in time for \(v=0\), then obeys \(\dot C=(vC)'\) and moves into the hole.

## Waveforms and diagnostics

Fixed-areal-radius observers have moving numerical locations
\(r_{obs}(t)=J_{obs}-f(t)\). The radii are set by `observers.J` in the parameter file.
Also export the asymptotically normalized EF time \(T=t-f(t)\).

The stationary outgoing null delay in IEF time, used to shift fit windows
between observers, is \(\Delta T=\int(1+h)/(1-h)\,dJ\); `mmief_outgoing_delay`
evaluates it in closed form for any \(D\) (in \(D=4\):
\(\Delta J+4M\ln[(J-2M)/(J_{\rm ref}-2M)]\)).

In \(D=4\), weak fields show \(\ell=0\) Schwarzschild scalar QNM ringing
(\(M_f\omega=0.110455-0.104896i\)) and a fixed-radius Price tail
\(\varphi\sim T^{-3}\). In \(D=6\) the \(\ell=0\) Tangherlini mode is
\(r_h\omega=0.8894397-0.5330988i\), i.e. \(M_h\omega=0.4447199-0.2665494i\)
with \(M_h=r_h/2\) (spectral calculation, reproduced by the 5+1 ringdown fits
to \(10^{-4}\)); the linear \(\ell=0\) tail in even \(D>4\) is
\(t^{-(3D-8)}=t^{-10}\) (Cardoso, Yoshida, Dias & Lemos, Phys. Rev. D 68,
061503 (2003)). In the 5+1 reference runs the late tail is \(t^{-6}\) and
scales as \(\varepsilon^3\): it is a nonlinear effect, not the linear tail.
These references are tabulated in `scripts/reference_values.jl`; the QNM
checker scripts refuse runs of other dimensions.
