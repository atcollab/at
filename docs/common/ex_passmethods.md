# "Exact" passmethods

The "Exact" passmethods are based on E. Forest's book[^Forest]. They are similar to the
tracking in PTC and are not restricted by the small angle approximation.
They use the full expansion of the longitudinal momentum:
```{math}

p_z=\sqrt{(1+\delta)^2-p_x^2-p_y^2}
```
Resulting in:
```{math}

x' &= \frac{p_x}{\sqrt{(1+\delta)^2-p_x^2-p_y^2}} \\
y' &= \frac{p_y}{\sqrt{(1+\delta)^2-p_x^2-p_y^2}}
```
"Exact" passmethods are more computationally intensive and much slower than
the default methods. They are mainly useful for small rings (small bending
radius, large angles).

## `ExactDriftPass`
Exact integration in a free space region.

Length
: Drift length.

(ExactMultipolePass)=
## `ExactMultipolePass`
Exact integration in a straight magnet.

Length, PolynomB, PolynomA, MaxOrder, NumIntSteps
: see [StrMPoleSymplectic4Pass](#StrMPoleSymplectic4Pass).

```{rubric} Bending magnet passmethods
```

For bending magnet passmethods, the term "rectangular" refers to the layout of the
magnetic field, not to the shape of the magnet or to the angle of the pole faces.

- In a "sector" magnet, the magnetic axis is an arc of a circle following the
design trajectory,
- In a "rectangular" magnet, the magnetic axis is a straight line (ex.: off-axis
quadrupole).

In case of a pure dipole (uniform magnetic field), both are equivalent, so one can use
any of the available methods. They give identical results.

(ExactSectorBendPass)=
## `ExactSectorBendPass`
Exact integration in a curved magnet.

This method uses the bend-kick split of the Hamiltonian. The "bend" step integrates
the order 0 of the field expansion (dipole field) while the kick includes the effects
of the higher orders of the field expansion and of the synchrotron radiation.
Following the notations in [^Forest],
the map corresponds to {math}`\mathcal{Y}(\varepsilon_1) \mathcal{F}_1
\mathcal{U}(-\varepsilon_1) \: \mathcal{W} \: \mathcal{U}(-\varepsilon_2)
\mathcal{F}_2 \mathcal{Y}(\varepsilon_2)` with:
- {math}`\mathcal{Y}(\varepsilon_1)`: y-axis rotation (Eq. 10.26)
- {math}`\mathcal{F}_1`: dipole fringe field in the hard-edge limit (Eq. 13.13), [^F2]
- {math}`\mathcal{U}(-\varepsilon_1)`: entrance wedge (Eq. 12.41)
- {math}`\mathcal{W}`: bend-kick sequence in cylindrical geometry(Eq. 12.18)
- {math}`\mathcal{U}(-\varepsilon_2)`: exit wedge
- {math}`\mathcal{F}_2`: dipole fringe field in the hard-edge limit
- {math}`\mathcal{Y}(\varepsilon_2)`: y-axis rotation

```{Tip}
For a pure dipole field, without synchrotron radiation, it is possible to
integrate the whole magnet in one step, resulting in a much faster transfer. For
this, use `NumIntSteps=0`.
```

PolynomB, PolynomA, MaxOrder, NumIntSteps
: see [StrMPoleSymplectic4Pass](#StrMPoleSymplectic4Pass)

Length, BendingAngle, EntranceAngle, ExitAngle
: see [BndMPoleSymplectic4Pass](#BndMPoleSymplectic4Pass)

```{Caution}
`ExactSectorBendPass` show a small discontinuity around origin. Therefore it is
not recommended to use it for computations based on transfer matrices (linear
optics). This can be mitigated by increasing the differentiation steps `XYStep`
and `DPStep` with respect to their default values.
```

(ExactCurvilinearBendPass)=
## `ExactCurvilinearBendPass`
Same as [ExactSectorBendPass](#ExactSectorBendPass), with the multipole field
expanded in the curvilinear frame of the magnet so that it satisfies the Maxwell
equations with the metric factor {math}`1+hx`. PolynomB and PolynomA give the field
on the median plane, the off-plane terms follow from the recursion
{math}`(j+1)X_{j+1}=Y_j'`, {math}`(j+1)Y_{j+1}=-(X_j'+hX_j/(1+hx))`
with {math}`B_y=\sum_j Y_j(x)y^j`, {math}`B_x=\sum_j X_j(x)y^j`, truncated at the order
{math}`\max(n+2, 4)` where {math}`n` is the highest non-zero multipole. This is the
field model of elegant's CSBEND. `ExactCurvilinearBendRadPass` and
`ExactCurvilinearBendQuantPass` add synchrotron radiation and quantum excitation.

(ExactRectangularBendPass)=
## `ExactRectangularBendPass`
Exact integration in a bending magnet with Cartesian layout.

This method uses the drift-kick split of the Hamiltonian in the Cartesian
coordinates of the magnet.
Following the notations in [^Forest],
the map corresponds to {math}`\mathcal{Y}(\varepsilon_1) \mathcal{F}_1
\mathcal{U}(\theta/2-\varepsilon_1) \: \mathcal{D} \: \mathcal{U}(\theta/2-\varepsilon_2)
\mathcal{F}_2 \mathcal{Y}(\varepsilon_2)` with:
- {math}`\mathcal{Y}(\varepsilon_1)`: y-axis rotation (Eq. 10.26)
- {math}`\mathcal{F}_1`: dipole fringe field in the hard-edge limit (Eq. 13.13), [^F2]
- {math}`\mathcal{U}(\theta/2-\varepsilon_1)`: entrance wedge (Eq. 12.41)
- {math}`\mathcal{D}`: drift-kick sequence
- {math}`\mathcal{U}(\theta/2-\varepsilon_2)`: exit wedge
- {math}`\mathcal{F}_2`: dipole fringe field in the hard-edge limit
- {math}`\mathcal{Y}(\varepsilon_2)`: y-axis rotation

For consistency with other passmethods, the `Length` attribute is the length {math}`L`
of the arc within the magnet, and not the Cartesian length {math}`L_c` of the
magnet. {math}`L=L_c\frac{\theta/2}{sin(\theta/2)}`

If the magnet field includes quadrupole or higher components, the reference trajectory 
in the magnet is no more an arc of a circle. A tuning of the `X0ref` attribute is
necessary to get the correct output angle from the magnet. This can be seen as a
horizontal translation of the magnet until the correct deviation angle is obtained.
Similarly, the path lengthening must be adjusted through the `RefDZ` attribute to
take into account the length of the non-circular trajectory.

This tuning is performed using a dedicated function/method:

- python: {py:meth}`.Dipole.rbendtune`
  ```python
  # Identify the rectangular bends (for example...)
  rbends = ring.get_bool_index(checkattr("PassMethod", "ExactRectangularBendPass")
  # Set their correct attributes
  for dip in ring.select(rbends):
      dip.rbendtune()
  ```
- Matlab: `atrbendtune()`
  ```Matlab
  % Identify the rectangular bends (for example...)
  rbends=atgetcells(ring,'PassMethod', 'ExactRectangularBendPass');
  % Set their correct attributes
  ring(rbends)=cellfun(@atrbendtune,ring(rbends),'UniformOutput',false);
  ```

PolynomB, PolynomA, MaxOrder, NumIntSteps
: see [StrMPoleSymplectic4Pass](#StrMPoleSymplectic4Pass)

Length, BendingAngle, EntranceAngle, ExitAngle
: see [BndMPoleSymplectic4Pass](#BndMPoleSymplectic4Pass)

(ExactRectBendPass)=
## `ExactRectBendPass`
Exact integration in a bending magnet with Cartesian layout.

Similar to [ExactRectangularBendPass](#ExactRectangularBendPass), but using a
different formalism. The map is expressed by
{math}`\mathcal{Y}(\varepsilon_1) \mathcal{F}_1
\mathcal{U}(\theta/2-\varepsilon_1) \: \mathcal{V} \: \mathcal{U}(\theta/2-\varepsilon_2)
\mathcal{F}_2 \mathcal{Y}(\varepsilon_2)`:
- {math}`\mathcal{Y}(\varepsilon_1)`: y-axis rotation (Eq. 10.26)
- {math}`\mathcal{F}_1`: dipole fringe field in the hard-edge limit (Eq. 13.13), [^F2]
- {math}`\mathcal{U}(\theta/2-\varepsilon_1)`: entrance wedge (Eq. 12.41)
- {math}`\mathcal{V}`: bend-kick sequence in cartesian geometry(Eq. 12.39)
- {math}`\mathcal{U}(\theta/2-\varepsilon_2)`: exit wedge
- {math}`\mathcal{F}_2`: dipole fringe field in the hard-edge limit
- {math}`\mathcal{Y}(\varepsilon_2)`: y-axis rotation

`ExactRectBendPass` needs more computations per step than
`ExactRectangularBendPass` and suffers from the same discontinuities as
`ExactSectorBendPass`. However, in the case of a pure dipole field, one can set
`NumIntSteps` to zero.

This method is available for tests but it is recommended
to use `ExactRectangularBendPass` or`ExactSectorBendPass`.

See [ExactRectangularBendPass](#ExactRectangularBendPass) for usage and tuning.

PolynomB, PolynomA, MaxOrder, NumIntSteps
: see [StrMPoleSymplectic4Pass](#StrMPoleSymplectic4Pass)

Length, BendingAngle, EntranceAngle, ExitAngle
: see [BndMPoleSymplectic4Pass](#BndMPoleSymplectic4Pass)

(ExactCorrectorPass)=
## `ExactCorrectorPass`
Exact integration through a uniform dipole field in a straight frame.

The field is tilted by {math}`\arctan(\tan\theta_v/\tan\theta_h)` and its strength
is such that the reference particle exits with slopes
{math}`(\tan\theta_h, \tan\theta_v)`, where {math}`(\theta_h, \theta_v)` is
*KickAngle*. The map is the bend-kick map in Cartesian geometry (Eq. 12.39 in
[^Forest]), as in elegant's EKICKER. With `Length=0`, it reduces to a thin kick.
Correctors using it are not split, since the map of a fraction of the element is
not the fraction of the kick.

Length, KickAngle, FieldScaling
: see `CorrectorPass`

(Lindberg)=
## Hwang-Lindberg dipole fringe field
`FringeBendEntrance=5`, `FringeBendExit=5` select the nonlinear dipole fringe field
model of K. Hwang and R. Lindberg [^Lindberg], as implemented in elegant
(CSBEND `EDGE_EFFECTS=4`). It is available in all dipole passmethods. It uses
`FullGap` (must be non-zero), `FringeInt1`, `FringeInt2` and the pole-face
curvatures `H1`, `H2` [m⁻¹]. In passmethods with a straight frame, it is applied in the
curvilinear frame with the edge angle, as in elegant, followed by the exact wedge into
the magnet frame, so that sector and rectangular magnets give the same edge map.

The model shifts the trajectory inside the magnet by
{math}`\pi^2 g^2 \sec^2\varepsilon / (6\rho(1+\delta))` at each edge, which changes
the path length of the reference particle.

[^Lindberg]: K. Hwang, R. Lindberg, as implemented in elegant
(src/csbend.c, dipoleFringeKHwangRLindberg), see https://github.com/rtsoliday/elegant.

[^Forest]: Étienne Forest, _Beam Dynamics, a new Attitude and Framework_, 
Harwood Academic Publishers.

[^F2]: É. Forest, S.C. Leemann, F Schmidt, _Fringe Effects in MAD - Part I_.