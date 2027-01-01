# Parameters and runfiles

This guide explains CosmoTherm's physical and numerical settings. A **runfile**
is an `.ini` text file containing settings for a calculation, used by the
C++ executable.

The reference runfile, `parameters-ref.ini`, keeps the assignments, option lists
and short practical notes; longer explanations are collected here in the same
section order.

In Python, you can set these parameters directly or read them from a runfile with
`ct.read_parameter_file(...)`. You do not need a runfile to use this guide:
the parameter explanations also apply when you set values directly in Python.
The guide covers the C++ code as well, so some modes and settings are
not available through the Python interface.

Python names are shown inline for the supported thermalization interface. Here,
`solver`, `cosmology` and `heating` are instances of `ct.SolverParameters`,
`ct.CosmologyParameters` and `ct.HeatingParameters` (`import cosmotherm as ct`).
The attribute name is also the keyword you can provide to the constructor;
for instance, `solver.zs` corresponds to `ct.SolverParameters(zs=...)`.

The later sections also explain how to maintain reference and example runfiles
and organise research configurations.

Shared runfiles live in `runfiles/`, with frequency-hierarchy examples grouped
under `runfiles/FH-examples/`. Project-specific folders live under `runfiles/Project-runfiles/`.
Python/C++ comparison files are grouped under `runfiles/pytest/`.

## Choosing a run mode

The `runmode` key selects the calculation to perform. Its default when omitted
is `default`:

```ini
runmode = default
```

Use the exact names below, including capitalisation, hyphens and underscores.
A run mode supplied on the command line takes precedence over the runfile value.
Python exposes `default` through `ct.solve_thermalization_problem(...)`, and the
`yn_system` / `yn_T_aniso_system` subset of `Freq_hierarchy_sing` through
`ct.solve_frequency_hierarchy(...)`. Scalar `Freq_hierarchy_power_spectrum` for
`yn_T_aniso_system` is exposed through `ct.solve_frequency_hierarchy_power_spectrum(...)`.
It returns an `FHPowerSpectrumSolution`: `get_ell()` gives the multipoles,
`get_names()` lists the spectra, and `get_power_spectrum(name)` gives their
`ell*(ell+1)*C_ell/(2*pi)` values in microkelvin squared.
Use `save_to="power_spectrum.npz"` to save at the end of the calculation, or
`ct.save_results(result, "power_spectrum.npz")` afterwards.
`ct.load_results(...)` returns the same kind of object.
Its primordial integration uses `A0`, `k0`, `nS`, `nrun`, not the alternative
`curvature PS model M` shapes. Other drivers listed below are not yet exposed.

### Thermalization

| Mode | Calculation |
|---|---|
| `default` | A thermalization run using the selected heating mode. This is the main mode for most thermalization calculations. |
| `default-Analysis` | A thermalization run with additional likelihood evaluations. |
| `default-Cosmic-string-database` | Builds a database for cosmic-string scenarios. |

### Visibility and Green's functions

| Mode | Calculation |
|---|---|
| `visibility` | Computes the fraction of injected energy surviving as a distortion, for single heating or decay. |
| `visibility-batch` | Repeats visibility calculations for several values of the fractional energy release. This has its own batch implementation. |
| `Greens` | Energy-injection Green's functions, with injection at a range of redshifts. |
| `Greens-nu` | Photon-injection Green's functions, varying the injection frequency. |
| `Greens-nu-z` | Photon-injection Green's functions, varying the injection redshift. |

### Frequency hierarchy

| Mode | Calculation |
|---|---|
| `Freq_hierarchy_sing` | Solves for one wavenumber, set by `FH: ksing`. |
| `Freq_hierarchy_batch` | Sweeps a wavenumber grid and writes transfer-function files. |
| `Freq_hierarchy_batch_k` | Sweeps the wavenumber grid with one state file per wavenumber. |
| `Freq_hierarchy_final_state` | Runs 256 calculations with heating redshifts from 1e7 down to 2e3, keeping the final state of each. |
| `Freq_hierarchy_power_spectrum` | Computes angular power spectra from a wavenumber grid. This mode overrides `FH: kmin`, `FH: kmax`, `FH: zstart` and `FH: zend` with 1e-5, 0.5, 1e7 and 1e-2, respectively. |
| `Freq_hierarchy_spectral_templates` | Writes the spectral basis shapes as a function of frequency; it does not evolve a system. |
| `Freq_hierarchy_HR-Database` | Builds a transfer database in `Transfer_Database/`, with the multipoles `Theta_<ell>.dat` and the polarization `Theta_P0P2.dat` (the sum of its monopole and quadrupole). Refuses to start if the target database directory already exists. |
| `Freq_hierarchy_HR` | Computes heating-rate tables from an existing transfer database (including `Theta_P0P2.dat`), using `FH: tag of TransferDB` and `FH: damping_lmax`. |

The underscore in `Freq_hierarchy_batch` is significant: it names a wavenumber
sweep. The hyphenated `-batch` suffix below instead sweeps the parameter named
by `batch: pcallid`.

### Anisotropy, gravitational waves and second-order terms

| Mode | Calculation |
|---|---|
| `Aniso_sing` | Single-mode anisotropy calculation. |
| `Aniso_heating` | Anisotropy heating calculation. |
| `Aniso_window` | Anisotropy window functions in wavenumber. |
| `Aniso_approx` | Analytic anisotropy approximations. |
| `Aniso_bulk` | Multiple-mode anisotropy calculation. |
| `scalar-Windows` | Scalar distortion window functions in wavenumber. |
| `GW_transfer`, `GW_transfer_today`, `GW_transfer_grid`, `GW_transfer_gstar`, `GW_transfer_damping`, `GW_fnu0` | Gravitational-wave transfer-function calculations and outputs. |
| `T2_approx` | Second-order temperature/tensor approximation. |

### Parameter scans: `-batch` and `-loop`

- **`-batch`** uses the `batch:` settings to generate runs for different parameter
  values. For example, `default-batch` and `Freq_hierarchy_sing-batch` sweep
  `batch: pcallid` for the corresponding base mode. `visibility-batch` is handled
  separately.
- **`default-loop`** uses the `loop:` settings to run a sequential parameter scan
  with the thermalization solver and its analysis. The dispatcher accepts other
  names ending in `-loop`, but sends all of them to this same thermalization loop;
  a name such as `Freq_hierarchy_sing-loop` does not run an FH scan.

The batch implementation can also assign a thermalization loop to each generated
run. That combination is supported only for the `default` base mode.

### Legacy names

`Aniso`, `Aniso_fast`, `Aniso_ampl` and `Aniso_regs` are old names no longer
accepted by the current mode dispatch. They may appear in historical runfiles.

## Frequency grid and redshift range

The thermalization solver uses $x=h\nu/(k_{\rm B}T_{\rm ref})$ and stores
$\Delta n(x)=n(\nu)-n_{\rm Pl}(x)$. **The grid temperature is `Tg`.**
The blackbody with the same photon number as the radiation can have a different temperature.

| Temperature | CosmoTherm name | Meaning |
|---|---|---|
| $T_z$ | `Tz` | Cosmological CMB temperature $T_0(1+z)$ |
| $T_{\rm ref}$ | `Tg` | Internal reference for the frequency grid and the stored distortion |
| $T_N$ | `Tg_N`, `Get_Tg_eff_N()` | Blackbody with the current photon number density |
| $T_\rho$ | `Tg_rho`, `Get_Tg_eff_rho()` | Blackbody with the current photon energy density |
| $T_C$ | `Theta_C` gives $T_C/T_{\rm ref}-1$ | Compton equilibrium temperature of the photon spectrum, to first order |
| $T_e$ | `Te` | Electron temperature |

In the notation of CS2012 and DCpack, the grid reference is called $T_z$.
Use CosmoTherm's `Tg` for that argument. The code uses the local name `Tref`
when setting or resetting the grid.

When the solver shifts its reference, it sets `Tg` to the current $T_N$ and
re-expresses the spectrum on the new grid. Between shifts, `Tg` scales as
$1+z$ while photon production or absorption can change $T_N/T_{\rm ref}$.
A change of reference alone leaves the physical spectrum unchanged.

`xmin`, `xmax` and `npts` (`solver.xmin`, `solver.xmax`, `solver.npts`) set the frequency grid. The reference file keeps the
recommended ranges and resolutions beside these settings.

For `PDE` and `PDE-non-linear`, the **Solver** section of the runfile selects
how the logarithmic wings join the uniformly spaced interval from
$x=0.1$ to $x=15$.

| Runfile setting | Python setting | Grid |
|---|---|---|
| `solver smooth frequency grid = 1` | `heating.smooth_PDE_grid = True` | Smooth transitions (default, also when omitted) |
| `solver smooth frequency grid = 0` | `heating.smooth_PDE_grid = False` | Original abrupt transitions for reproducing earlier calculations |

The smooth grid gradually changes the density of points below $x=0.1$ and
above $x=15$. For the standard range, the transitions span $0.02$ to $0.1$
and $15$ to $18$. The spacing in the linear interval stays the same.
This reduces abrupt changes in the spacing that can give negative integration
weights. Very coarse grids can still have negative weights.

Use `0 < xmin < 0.1` and `xmax > 15` for the smooth grid. The grid builder
requires `npts >= 16`. For PDE calculations we recommend at least 2,000.
The final point count depends on the high-frequency wing. For example,
with `xmin = 1e-5`, `xmax = 150` and `npts = 6000`, the smooth grid has
5,464 points and the original has 5,190. Use the frequencies in the output
or `result.get_x()` when comparing spectra.

Both `exact` and `exact-Msc` use a fixed grid uniformly spaced in $\ln x$,
independently of `solver smooth frequency grid`. A temperature reset remaps the
spectrum onto the same dimensionless frequencies. Monochromatic injection
(`Heating mode = 7`) adds points around the injected line.
For continuous photon injection from decays,
`photon injection: HFdens` still controls the extension above $x=150$.

`zstart` and `zend` (`solver.zs`  and `solver.ze`) are the boundaries of the evolution.
Below `zlate`, the low-redshift Compton approximation drops the costly frequency-redistribution part of the
operator and retains the source from the electron–photon temperature difference,
with the electron temperature set by Compton equilibrium. Above `zlate`, the
full treatment is used. The code default, `-1`, disables this switch; `0` has
the same practical effect. In Python, set `solver.zlate`; the wrapper uses it for
both late source integration and late scattering treatment, just like the runfile.

## Cosmology and common evolution settings

`T0`, `Yp`, `h100`, `Omega_m`, `Omega_b`, `Omega_L`, `Omega_k`, `Fb`,
`sigma_b` and `N_eff` keep the same names on `cosmology`, e.g. `cosmology.N_eff`.

Density parameters written as `omega` include the reduced Hubble parameter:
`omega = Omega * h100^2`. Supply either `omega_b` or `Omega_b`. To specify the
cold-dark-matter density instead of the total matter density, use `omega_cdm`;
the code then computes `Omega_m = omega_cdm/h100^2 + Omega_b`. A non-positive
`Omega_L` is computed from the other cosmological parameters. For direct Python
inputs, use `cosmology.Omega_b = omega_b / cosmology.h100**2` and the equivalent
`cosmology.Omega_m` conversion above; there are no `omega_b`/`omega_cdm` attributes.

`Reionization model` (`cosmology.reion_model`) selects no reionization (`0`), the Poulin et al. model
(`1`), the JC model (`2`), or the custom models used for 21cm calculations
(`3`: complete reionization; `4`: slow reionization), or the tanh model (`5`).

`include Hubble cooling` (`heating.include_Hubble`) accounts for adiabatic electron cooling from expansion,
which draws energy from the photons through Compton scattering. It defaults to
`1` but is automatically disabled for heating modes 6, 7 and 9.

### Double Compton and bremsstrahlung treatments

Use `DC treatment` and `BR treatment` to control double Compton (DC) and
bremsstrahlung (BR) independently in thermalization. Each setting overrides
only its own part of the legacy numeric preset. The order of the lines
does not matter. With all three settings omitted, CosmoTherm uses legacy
mode `0`, with both DC corrections (`G0_rel+H_rel`) and relativistic
bremsstrahlung (`BR_rel`).

**For DCpack, we recommend `DCpack:emissivity_Y`.** It uses the Compton
equilibrium temperature for detailed balance. A compensating Y distortion
conserves photon energy without direct DC energy exchange with the electrons.
To keep the default bremsstrahlung, set only

```ini
DC treatment = DCpack:emissivity_Y
```

Choose `DCpack:full_Y` when the calculation also needs thermal energy
exchange between photons and electrons through DC.

#### Legacy presets

The numeric `emission/absorption mode` sets both initial choices at startup.
The solver receives the two resulting treatment names. The example runfiles
leave both overrides commented so the numeric preset works on its own.

| `emission/absorption mode` | DC treatment | BR treatment |
|---|---|---|
| Negative | `off` | `off` |
| `0` (default) | `G0_rel+H_rel` | `BR_rel` |
| `1` | `G0_rel+H_rel` | `off` |
| `2` | `off` | `BR_rel` |
| `3` | `off` | `BRpack` |
| `4` | `G0_rel+H_rel` | `BRpack` |

For example, setting only `DC treatment = off` with preset `4` keeps
`BRpack` active. With a negative preset, `BR treatment = BR` enables
bremsstrahlung alone. Use the treatment keys for names, including `off`.

#### Double Compton

| `DC treatment` | Effect |
|---|---|
| `off` | Disable DC emission and absorption. |
| `G0` | Use the nonrelativistic soft photon coefficient. |
| `G0_rel` | Apply only the temperature correction to the normalization. |
| `H_rel` | Apply only the frequency correction to the soft photon coefficient. |
| `G0_rel+H_rel` | Apply both corrections, reproducing legacy built-in DC. |
| `DCpack:DC-equivalent` | Replace only the DC coefficient. Use detailed balance at $T_e$ and exchange energy with the electrons. |
| `DCpack:emissivity_only` | Use balance at $T_C$ without DC electron heating or hard photon redistribution. |
| `DCpack:emissivity_Y` | Add a compensating Y distortion to the preceding rate to conserve photon energy. |
| `DCpack:gould` | Use thermal emissivity with cold pair redistribution. Photons supply all DC energy. |
| `DCpack:full_Y` | Include thermal electron exchange and a compensating Y distortion. |
| `DCpack:full` | Include thermal electron exchange and thermal pair redistribution. |

The built-in temperature correction divides the normalization by
$1+14.16\,\theta_e$, with $\theta_e=kT_e/(m_e c^2)$. The frequency
correction multiplies the Gaunt factor by
$e^{-x}(1+3x/2+29x^2/24+11x^3/16+5x^4/12)$. The common emission term
already supplies $e^{-x_e}$. All four built-in choices retain the same
electron detailed balance and energy exchange. The parser also accepts
`G0_rel + H_rel` with spaces around the plus sign.

**`DCpack:DC-equivalent` is the closest match to built-in DC.** The
electrons supply the energy for DC emission and regain it in absorption.
To migrate a development runfile that used mode `5` and `DCpack: treatment`,
remove those two entries and prefix the old treatment name with `DCpack:`.
For example, to keep the original bremsstrahlung setting, use

```ini
DC treatment = DCpack:DC-equivalent
BR treatment = BR_rel
```

#### Bremsstrahlung

| `BR treatment` | Effect |
|---|---|
| `off` | Disable bremsstrahlung emission and absorption. |
| `BR` | Use the nonrelativistic Draine fit throughout. |
| `BR_rel` | Use the Itoh fit for $T_e>500\,\mathrm{K}$ and $10^{-4}<x_e<20$, with Draine elsewhere. This reproduces legacy built-in BR. |
| `BRpack` | Interpolate the tabulated thermal Gaunt factors for the ion charges. |

Any BR treatment can be paired with any DC treatment. Names are case-sensitive.
The frequency hierarchy has separate settings.

Ground-state collisional
processes require `evolve Xe` (`heating.evolve_Xe`) to be enabled. `branching ratios = CK4` uses the
Chen & Kamionkowski treatment; `heating` assigns all the deposited energy to heat.

For the built-in DC treatment, `solve DC emission integral = 1` (`heating.solve_Idc_integral`) uses the blackbody value of
`int x^4 n(1+n) dx`, as assumed by the DC Gaunt factor. Setting it to `0` adds
an evolution equation for the true integral.

### DCpack temperature convention

In DCpack's `H_DC_Tz`, the reference temperature argument is CosmoTherm's
`Tg`, and the thermal blackbody temperature is `Tg_N`. The existing photon
number integral gives the ratio

$$
r=\frac{T_N}{T_{\rm ref}}
 =\left(1+\frac{\int x^2\Delta n(x)\,dx}{2\zeta(3)}\right)^{1/3},
\qquad y=\frac{x}{r}.
$$

With $\theta=k_{\rm B}T/(m_ec^2)$, the emission coefficient on the grid is

$$
\Lambda_{\rm DC}(x)=\frac{4\alpha}{3\pi}\theta_{\rm ref}^2
 I_4^{\rm Pl}\,r^5 H_{\rm DC}(y,\theta_N).
$$

The factor $r^5$ comes from $x^4\,dx=r^5y^4\,dy$ and is included once by
`H_DC_Tz`. At fixed physical frequency,
$\theta_{\rm ref}^2 r^5/x^3=\theta_N^2/y^3$.
DCpack ignores `solve DC emission integral`. It uses the number-matched
blackbody integral $I_{\rm DC}=r^5 I_4^{\rm Pl}$, with $I_4^{\rm Pl}=4\pi^4/15$.

#### Electron balance in `DC-equivalent`

With $x_e=xT_{\rm ref}/T_e$ and $n_i=n_{\rm Pl}(x_i)+\Delta n_i$, the DC rate is

$$
\left.\frac{\partial n_i}{\partial\tau}\right|_{\rm DC}
=\frac{\Lambda_{\rm DC}(x_i)}{x_i^3}
 \left[1-n_i\left(e^{x_{e,i}}-1\right)\right].
$$

The built-in Gaunt convention factors out $e^{-x_e}$. The solver passes
$e^{x_e}\Lambda_{\rm DC}$ into that expression because `H_DC_Tz` already
contains the spectral suppression. A Planck spectrum at $T_e$ gives zero
net emission. The electron equation uses the same energy integral as
built-in DC, including the DC term with the opposite energy change.

#### Soft photon balance in `emissivity_only` and `emissivity_Y`

For both treatments, $T_N$ sets the blackbody emissivity. The soft photons
approach the **Compton equilibrium temperature** $T_C$ of the radiation.
The solver uses the stored distortion $\Delta n(x)=n-n_{\rm Pl}(x)$ on the
reference grid, with $G(x)=x n_{\rm Pl}(x)[1+n_{\rm Pl}(x)]$.

$$
\Theta_C=\frac{T_C-T_{\rm ref}}{T_{\rm ref}}
=\frac{1}{I_4^{\rm Pl}}\int x^3
  [x\coth(x/2)-4]\,\Delta n(x)\,dx ,
$$

$$
\left.\frac{\partial n_i}{\partial\tau}\right|_{\rm DC}
=\frac{\Lambda_{\rm DC}(x_i)}{x_i^2(1-e^{-x_i})}
  \left[\Theta_C-\frac{\Delta n_i}{G_i}\right].
$$

These equations are linear in the imbalance. A pure temperature shift
$\Delta n_i=G_i\Theta_C$ cancels. This approximation uses the soft limit
for the effect of the hard photons. Neither treatment directly heats or
cools the electrons through DC. When enabled, bremsstrahlung uses $T_e$ and
contributes to the electron equation.

#### Compensating Y source in `emissivity_Y`

`emissivity_only` leaves the net energy of the soft source uncompensated.
To supply that energy from the radiation, use

```ini
DC treatment = DCpack:emissivity_Y
```

Let $S_i$ be the net soft rate above, including absorption, and let $w_i$
be the quadrature weight for $dx$ on the active grid. The solver adds a
negative Y distortion for net emission and reverses the sign for net
absorption.

$$
E_{\rm soft}=\sum_j w_j x_j^3 S_j,\qquad
\left.\frac{\partial n_i}{\partial\tau}\right|_{\rm DC}
=S_i-E_{\rm soft}\,P_i .
$$

The solver uses the same reference grid as the linearized imbalance.
It subtracts the residual photon number of the sampled Y shape along $G$
and normalizes the remaining shape to unit energy.

$$
Y_i=G_i[x_i\coth(x_i/2)-4],\qquad
b=\frac{\sum_j w_j x_j^2Y_j}{\sum_j w_j x_j^2G_j},\qquad
P_i=\frac{Y_i-bG_i}{\sum_j w_j x_j^3(Y_j-bG_j)} .
$$

Thus the DC term conserves total photon energy and changes photon number
by exactly the amount from the soft source. The frequency grid should
cover both lobes of the Y distortion. This treatment omits the full
two-photon redistribution kernel.

#### Photon pair redistribution in `gould`

```ini
DC treatment = DCpack:gould
```

DCpack uses the cold Gould distribution for the two hard frequencies
$v$ and $u=v+s$, with $s\le v$. It retains the thermal emission coefficient
at $T_N$. A net emission moves a hard photon from $u$ to $v$ and creates
a photon at $s$. Absorption reverses the transfer. The hard photons
supply all the energy. There is no direct DC term in the electron
equation. Ordinary Compton scattering and bremsstrahlung are unchanged.

Both hard frequencies enter the imbalance, so there is no prescribed
$T_C$ or $T_e$ in the pair term. On the thermal grid $y_i=x_i/r$,
use the residual relative to the number-matched blackbody,

$$
\Delta n_{N,i}=\Delta n(x_i)-[n_{\rm Pl}(y_i)-n_{\rm Pl}(x_i)].
$$

For DCpack's thermal-grid Gould matrix $M$, the rate is

$$
\left.\frac{\partial n_i}{\partial\tau}\right|_{\rm DC}
=\frac{4\alpha}{3\pi}\frac{\theta_{\rm ref}^2 I_4^{\rm Pl} r^5}{x_i^3}
\sum_{j\ne i} M_{ij}
\left[\frac{\Delta n_{N,j}}{G(y_j)}-\frac{\Delta n_{N,i}}{G(y_i)}\right].
$$

A common perturbation $\Delta n_{N,i}/G(y_i)$ cancels. The net rates
on the active solver grid obey
$\sum_i w_i x_i^3\,\partial_\tau n_i|_{\rm DC}=0$ and
$\sum_i w_i x_i^2\,\partial_\tau n_i|_{\rm hard}=0$.
Only the soft term changes photon number.

#### Electron exchange in `full_Y` and `full`

```ini
DC treatment = DCpack:full_Y
```

Switch to `DCpack:full` to resolve the hard photon response with DCpack's thermal
pair matrix. Both settings use the same thermal soft source. They also
give the same electron heating or cooling for a given spectrum and electron
temperature. The ordinary Compton solver is selected independently.

Write $r=T_N/T_{\rm ref}$ and
$\Theta_e=(T_e-T_N)/T_N=(\mathrm{Drho}-\Theta_N)/r$.
In the expression for the Gould rate above, use the thermal matrix and
add $E_i[\Theta_e-\Delta n_{N,i}/G(y_i)]$ to the matrix sum before multiplying by the prefactor.
Here $E_i$ is DCpack's temperature column for the complete photon response.
With $w_i$ integrating $dx$ and
$\kappa_{\rm ref}=4\alpha\theta_{\rm ref}^2 I_4^{\rm Pl}/(3\pi)$,
the total photon energy gain per unit Thomson depth is

$$
Q_\gamma=\sum_i w_i x_i^3\left.\frac{\partial n_i}{\partial\tau}\right|_{\rm DC}
=\kappa_{\rm ref}r^5\sum_i w_i E_i
\left[\Theta_e-\frac{\Delta n_{N,i}}{G(y_i)}\right].
$$

The electron equation receives the opposite energy change, converted to
temperature using the matter heat capacity. The heating output includes
this contribution. If $Q_{\rm soft}$ is the energy moment of the soft
source, the hard response must supply $Q_\gamma-Q_{\rm soft}$.
In `full_Y` this multiplies the number-conserving Y shape of unit energy.
In `full` DCpack supplies the frequency dependence directly. In both cases
only the soft source changes photon number. The net DC source vanishes for
a blackbody at $T_N=T_e$, including after a reference temperature shift.

#### Numerical treatment of the three pair settings

CosmoTherm evaluates local absorption and the thermal $H_{\rm DC}$
at every active solver frequency. For up to 512 active bins with positive
weights it uses those bins directly for DCpack. Otherwise it interpolates
the nonlocal response on a logarithmic grid of at most 512 bins. Both
transfers use cubic interpolation in $\ln x$. For `gould` and `full` the
solver uses $G$ and $Y$ to correct residual number and energy errors
from interpolation on its own quadrature. The energy target is zero in
`gould` and $Q_\gamma$ in `full`.

The solver caches four neighboring matrices and interpolates their
response in $\theta_N$ and $\ln r$. The banded PDE solver keeps local
absorption in its Newton matrix and evaluates the full pair response
at each trial spectrum. The thermal settings retain the complete electron
row in the banded solve. This row is integrated once per temperature update.
A full photon Jacobian also includes the off-diagonal derivatives. This treatment targets smooth,
nearly thermal spectra. Check the pair resolution before using it for
narrow injection lines.

#### Coupling to the spectrum

All six DCpack treatments use an algebraic constraint for $T_N/T_{\rm ref}-1$.
Both emissivity treatments also use $\Theta_C$ from the Compton heating
loop. For `emissivity_Y` a third scalar constraint tracks $E_{\rm soft}$
in units of the DC prefactor. Its derivatives include the local photon
imbalance and both temperature moments. The three treatments without pair
redistribution keep the DC photon block diagonal through these constraints.
The three pair treatments use only the number constraint. The Jacobian includes
the variation of $r^5 H_{\rm DC}(x/r,r\theta_{\rm ref})$ in the photon
equation. In `DC-equivalent`, `full_Y` and `full` it also includes the
dependence of the electron heating rate on the number temperature. The solver
reinitializes the active constraints after each reference temperature shift.

With DCpack, columns 21–23 of the `Temperatures` file give
$\theta_{\rm ref}^2 I_4^{\rm Pl}$, $\theta_{\rm ref}^2 I_{\rm DC}$ and
the fractional change $r^5-1$.

### Common evolution settings in Python

| Runfile key | Python attribute |
|---|---|
| `emission/absorption mode` | `heating.emission_mode` |
| `DC treatment` | `heating.DC_treatment` |
| `BR treatment` | `heating.BR_treatment` |
| `switch off CMB background` | `heating.exclude_CMB` |
| `include Lyc absorption` | `heating.include_Lyc_absorption` |
| `include collisions` | `heating.include_collisions` |
| `branching ratios` | `heating.branching_ratios` |

Python uses the same names and precedence rules. Reading either attribute returns
the effective treatment. Assign `""` to restore that process to the legacy preset.

## Solver choices

`solver selection` (`solver.solver`) chooses the Compton scattering treatment:

| Value | Treatment |
|---|---|
| `PDE` | Linear Kompaneets operator. |
| `PDE-non-linear` | Includes the Bose-stimulated nonlinear terms. |
| `exact` | Full CSpack Compton kernel (Sarkar, Chluba & Lee 2019). |
| `exact-Msc` | CSpack matrices interpolated in the reference photon temperature and the ratio of electron to reference photon temperature. |

With `exact-Msc`, each temperature sample stores only the occupied part of
each row. The photon block of the Jacobian follows the current kernel width
as the plasma cools or heats. Electron and other coupled equations retain
their full frequency coverage. DCpack pair redistribution can couple distant
frequencies and keeps the full photon block. No extra solver setting is required.

`solver setup` determines whether to perform one solve or compare several
(Python currently supports only `single`):

| Value | Calculation |
|---|---|
| `single` | One solve using `solver selection` (default). |
| `PDE_lin_nonlin` | Compares `PDE` and `PDE-non-linear`. |
| `PDE_kernel` | Compares `PDE` and `exact-Msc`. |
| `PDE_treatments` | The linear/nonlinear comparison at four times the frequency resolution. |
| `convergence` | Repeats the selected solver at 1, 2 and 4 times the frequency resolution. |
| `DC_comparison` | Compares built-in DC with DCpack on the same grid using the same BR treatment. |

For a live double Compton comparison, build with Grace and use
the following settings in a thermalization runfile.

```ini
solver setup = DC_comparison
show video = 1
Grace: plot type = DIx
```

This comparison starts from legacy preset `0` and respects explicit treatment
settings. By default it compares `G0_rel+H_rel` with `DCpack:emissivity_Y`.
An explicit `DC treatment` replaces the corresponding side. For example,
`DC treatment = DCpack:DC-equivalent` compares the two coefficients with
the same electron detailed balance and heating. DC must be enabled for
the comparison. Both solutions share the same `BR treatment` (including `off`),
Compton solver and output redshifts. Grace overlays the spectra as they evolve.

The built-in solution determines the step sizes and when both runs reset their
reference temperature. A standalone DCpack run may reset at a different redshift.
Compare `DI_N` at matched physical frequencies when checking against a standalone
run, since the same grid index can then represent a different frequency.

With `write output = 2`, the spectra and temperature histories go into separate
folders named `<solver>-DC-BR` and `<solver>-DCpack-BR`. Set `show video = 0`
to run the same comparison without a display.

The expert solver settings apply to the `default` run mode. Heating mode 7
and other run modes override them, and some are adjusted internally at runtime.
Temperature shifting improves the precision of the distortion solution;
`solver do T shift` maps to `solver.do_temperature_shift`.
`solver T shift eps T` (`solver.eps_thresh`) sets the shifting threshold; values of 0.2–0.75 are
usually suitable. `solver T shift eps dis` (`solver.eps_dis`) stops shifting once the distortion
energy falls below a threshold, saving work after thermalization; `0` disables
that threshold. The careful-initial-part option slows the start to resolve the
initial evolution (`solver careful initial part`: `solver.do_fine_start`).
Overshooting can speed up stepping at the cost of accuracy
(`solver overshooting`: `solver.overshoot`).

`solver implicit order` (Python `solver.implicit_solver_order`) sets the
**maximum time integration order** of the adaptive implicit scheme.
The default is 5. For example, `solver implicit order = 3` lets the solver
use orders 1 through 3. This setting leaves the frequency discretization
unchanged.

The runfile reader and Python setter clamp the requested value to 1–6.
Set `solver implicit order = 6` to allow sixth-order steps once the solver
has enough history. With Lyman-continuum absorption enabled, the maximum
drops to 4 below redshift 100,000, to 3 below 10,000 and to 2 below 5,000.
A lower user setting still applies.

## Heating mechanisms

`Heating mode` (`heating.heating_mode`) selects the thermalization heating mechanism. Parameters for
unselected heating mechanisms are not read by that setup. The frequency
hierarchy has its own heating and photon-source selectors, described below.
In Python, `f_ann`, `f_X`, `z_X`, `f_h`, `z_h` and `treatment` keep their names
on `heating`. `decay: include Hubble change` maps to
`heating.include_hubble_change`. `decay: Drho/rho_CMB` maps to `heating.Drho_rho`;
for `decay: Drho/rho_initial = d`, the corresponding Python value is `d/(1+d)`.
With nonzero `Drho_rho`, C++ determines the decay amplitude; the returned
`result.f_X` contains that calculated amplitude.

| Mode | Mechanism and parameters |
|---|---|
| `0` | No extra heating; standard adiabatic cooling. |
| `1` | Constant-efficiency particle annihilation, with rate proportional to `f_ann * N_H * (1+z)^3` in the CS2012 parametrization. |
| `2` | Particle decay, with rate proportional to `f_X * Gamma_X * N_H * exp(-Gamma_X * t)`. `z_X` sets the lifetime through `Gamma_X = 1/t(z_X)`. The fractional-energy settings `decay: Drho/rho_CMB` and `decay: Drho/rho_initial` set the normalization in place of `f_X`. |
| `3` | Quasi-instantaneous energy release: a narrow Gaussian centred at `z_h`, in cosmic time or redshift according to `delta: variable` (`heating.variable`). `f_h` is the total fractional energy release. |
| `4` | Acoustic (Silk) damping using the `CKS` (CKS2012) or `Hu` (Hu et al. 1996) approximation. The power-spectrum parameters `amplitude of scalar perturbation A0` (`heating.A0`), `pivot scale k0` (`heating.k0`), `spectral index nS` (`heating.nS`) and `running of spectral index nrun` (`heating.nrun`) are also read by the frequency hierarchy. |
| `5` | Tabulated heating from `file with heating rate` (`heating.heating_file_name`); the redshift table must cover the evolution range. |
| `6` | A constant chemical-potential distortion at `zstart`, set by `initial mu-parameter` (`heating.mu_in`). |
| `7` | Photon injection at `zstart`, specified by `injection frequency xinj` (`heating.xinj`) and `fractional DN/N around xinj` (`heating.DN_N`) (Chluba 2015). |
| `8` | Soft-photon emission and heating (Acharya, Cyr & Chluba 2023). `soft emission: model` (`heating.soft_model`) selects an exponential decay, power law, or single injection in redshift. The spectral model `M1` is proportional to `exp(-x/xav)/x^gamma`; `M2` uses `1/x^gamma` below its cutoff. Keep `gamma < 4`. |
| `9` | Cosmic strings (Cyr, Chluba & Acharya 2023). |
| `10` | Resonant conversion of CMB photons into dark photons or axions. The particle mass determines the conversion redshift. For the FH dark-photon source (`FH: source_mode = Dp_p_conversion`), `photon-conversion: Drho_rho_d` specifies the total fractional energy change as an alternative to `gamma_X`/`eps_X`. `photon-conversion: Xe_evol` controls ionization evolution during conversion. |

### Soft emission names

| Key after `soft emission:` | Python attribute |
|---|---|
| `model` | `heating.soft_model` |
| `fdm` | `heating.soft_fdm` |
| `Drho_rho` | `heating.soft_Drho_rho` |
| `eps_soft` | `heating.soft_eps_soft` |
| `gamma` | `heating.soft_gamma` |
| `Gamma_inj` | `heating.soft_Gamma_inj` |
| `emission model` | `heating.soft_emission_model` |
| `cutoff frequency xinj0` | `heating.soft_xinj` |
| `ion-exc-heat` | `heating.soft_ion_exc_heat` |
| `f(z) power-law index` | `heating.soft_power` |
| `f(z) zinj` | `heating.soft_zinj` |

### Cosmic-string names

| Key after `cosmic-string:` | Python attribute |
|---|---|
| `Gmu` | `heating.cs_Gmu` |
| `cur` | `heating.cs_cur` |
| `alpha` | `heating.cs_alpha` |
| `gamma_grav` | `heating.cs_gamma_grav` |
| `gamma_gamma` | `heating.cs_gamma_gamma` |
| `add_matter_CS` | `heating.cs_add_matter_CS` |
| `ion-exc-heat` | `heating.cs_ion_exc_heat` |

### Photon-conversion names

For thermalization mode 10:

| Key after `photon-conversion:` | Python attribute |
|---|---|
| `case` | `heating.conversion_case` |
| `m_X` | `heating.conversion_m_X` |
| `eps_X` | `heating.conversion_eps_X` |
| `gamma_X` | `heating.conversion_gamma_X` |
| `zcon_crit` | `heating.conversion_zcon_crit` |
| `shift G2` | `heating.conversion_shift_G2` |

Conversion redshift is determined from `m_X`; conversion width uses the native
default. Conversion diagnostics follow the solve function's `verbosity` argument,
matching the runfile's `verbosity level CosmoTherm`. These have no separate
Python heating parameters.

For FH `source_mode="Dp_p_conversion"`, use these `FHParameters` attributes:

| Key after `photon-conversion:` | Attribute |
|---|---|
| `m_X` | `conversion_m_X` |
| `eps_X` | `conversion_eps_X` |
| `gamma_X` | `conversion_gamma_X` |
| `zcon` | `conversion_zcon` |
| `Drho_rho_d` | `conversion_Drho_rho_d` |
| `Xe_evol` | `conversion_Xe_evol` |

For FH dark-photon conversion, `FH: relative_width_heat` (Python:
`fh.relative_width_heat`) sets the Gaussian smoothing width in redshift:
`sigma_z = relative_width_heat * zcon`. For example, `1e-2` gives a standard
deviation of 1% of the conversion redshift. The code represents the conversion
event with a normalized Gaussian centred on `zcon`; the same profile enters
the background and perturbed sources. The width also controls the suggested
solver step size near conversion. Use a positive value and check convergence
by reducing it while resolving the narrower event. The example value is not
a demonstrated convergence threshold.

The key is shared with `Gaussian_heating`, where
`sigma_z = relative_width_heat * z_heat`. Pure `Decay_heating` does not use a
Gaussian width; an independently selected photon source can still use it.

A positive mass takes precedence over `conversion_zcon`; native setup determines
the other value.
The FH branch does not read `case`, `zcon_crit` or `shift G2`.

## Atomic transitions and continuous photon injection

The `atomic trans:` settings control atomic emission, grid resolution, shell
count, and the included transitions. Jens Chluba's separate
[Hydrogenic-demo](https://github.com/CMBSPEC/Hydrogenic-demo) documents the
underlying hydrogenic atom.

| Runfile key | Python attribute |
|---|---|
| `atomic trans: include Atomic emission terms` | `heating.include_Atomic_Source_term` |
| `atomic trans: Atomic frequency points` | `heating.nptsx` |
| `atomic trans: number of Shells` | `heating.nShells` |
| `atomic trans: include bound-bound transitions` | `heating.bb_trans` |
| `atomic trans: include free-bound transitions` | `heating.fb_trans` |
| `atomic trans: include helium II` | `heating.include_HeII` |

The historical spelling `Atomic Trans: include helium II` is also accepted.
If both spellings are present, the lowercase `atomic trans:` key takes precedence.

Continuous photon injection (main author Boris Bolliet) has its own switch,
`include photon injection from decaying particle` (`heating.include_photon_injection_decay`),
and can accompany any `Heating mode`. When enabled, the frequency grid above
`x > 150` is extended to accommodate `photon injection: x_dec` at redshift zero.
`HFdens` controls the additional points per unit `ln(x)` in that region.

| Key after `photon injection:` | Python attribute |
|---|---|
| `x_dec` | `heating.x_dec` |
| `HFdens` | `heating.HFdens` |
| `f_dec` | `heating.f_dec` |
| `DN_N_dec` | `heating.DN_N_dec` |
| `Drho_rho_dec` | `heating.Drho_rho_dec` |
| `Gamma_dec` | `heating.Gamma_dec` |
| `sig_dec` | `heating.sig_dec` |
| `stimulated` | `heating.stimulated` |
| `energy norm` | `heating.pi_energy_norm` |

To normalize with `photon injection: DN_N_dec`, set `photon injection: f_dec`
to zero. To normalize with `photon injection: Drho_rho_dec`, set both `f_dec`
and `DN_N_dec` to zero. The alternative `mX_dec_in_eV` input is converted by
`read_parameter_file`; direct Python inputs use `heating.x_dec`.

## Anisotropy settings

These workflows and their dedicated settings are not yet exposed in Python.

`Anisotropy: mode` selects the initial perturbation:

| Value | Initial perturbation |
|---|---|
| `0` | Adiabatic (AD). |
| `1` | Baryon isocurvature (BI). |
| `2` | Cold-dark-matter isocurvature (CI). |
| `3` | Neutrino density isocurvature (NDI). |
| `4` | Neutrino velocity isocurvature (NVI). |
| `5` | Compensated CDM/baryon isocurvature (CIP). |

The code also accepts the special mode `6`; values outside 0–6 are rejected.

## Frequency-hierarchy settings

The Python FH interface supports `Freq_hierarchy_sing` with `yn_system` or
`yn_T_aniso_system`,
`no_source` / `Inject_T_shift` / `Dp_p_conversion`, and no/Gaussian/decay heating. Use `FHParameters`,
`read_parameter_file` and `solve_frequency_hierarchy`; see the
FH example in `example_notebooks/frequency_hierarchy_tutorial.ipynb` in your local
folder. Scalar angular power spectra use `solve_frequency_hierarchy_power_spectrum`
with `yn_T_aniso_system`, as shown in the same tutorial. Other FH workflows
remain unexposed. Python returns result objects with the available arrays. `state_file`, `spectrum_file` and
`power_spectrum_file` independently select the native disk files.

### Evolution system

| `FH: ode_def` | System evolved |
|---|---|
| `aniso_system` | Standard anisotropy Boltzmann-like hierarchy. |
| `aniso_system_tensor` | Native tensor (gravitational-wave) anisotropy hierarchy, including temperature and polarization. Not exposed by the Python solver. |
| `aniso_system_deltae` | Extended anisotropy system including free-electron-density fluctuations, expanded in moments. |
| `yn_system` | Background distortion evolution using the yn/y/mu basis. |
| `yn_aniso_system` | Obsolete; use `yn_T_aniso_system`. Rejected by the Python interface. |
| `yn_T_aniso_system` | Improved FH treatment of `yn_aniso_system`. |

### Heating and photon sources

| `FH: heating_mode` | Mechanism |
|---|---|
| `no_heating` | No additional heating at background or perturbation level; standard adiabatic cooling. |
| `Gaussian_heating` | Gaussian in redshift, normalized to `FH: Drho_rho`, with width `FH: relative_width_heat * FH: z_heat`. Its perturbed contribution is the background rate multiplied by the metric potential `psi` (a timing correction). |
| `Decay_heating` | Exponential decay in cosmic time of a dark-matter-like component. `FH: fdm` is the decaying dark-matter fraction and `FH: Gamma_X` is the inverse lifetime. Its perturbed contribution is the background rate multiplied by `delta_cdm + psi`, combining the CDM overdensity and timing correction. |

`Approx_acoustic_heating` is not accepted by the native heating factory.

| `FH: source_mode` | Photon source |
|---|---|
| `no_source` | No extra photons at background or perturbation level. |
| `Dp_p_conversion` | Conversion into dark photons removes energy from the CMB. Reads the `photon-conversion:` parameters. |
| `Inject_T_shift` | Injection of an average temperature change; reads the `FH: T injection` settings. |
| `Acoustic_heating` | Native acoustic-dissipation source implemented by `Anisotropic_dissipation`, using `Heater_mixing` and transfer data from `Transfer_Database/`. Not exposed by the Python interface. |

For native `Acoustic_heating`, `FH: dissipation mode` selects `isotropic` or
`anisotropic`; the combined `isotropic+anisotropic` mode is currently rejected
by the source implementation.

For `Inject_T_shift`, the additional `FHParameters` mappings are:

| Runfile key | Attribute |
|---|---|
| `FH: T injection model` | `model` (`delta`, `delta-initial`, `power-law`) |
| `FH: T injection beta` | `beta` |
| `FH: T injection zstart` | `zstart` (source switch; solver start is `zs`) |

`FH: z_heat`, `FH: relative_width_heat`, `FH: Drho_rho` and
`FH: initial distortion` use `z_heat`, `relative_width_heat`, `Drho_rho` and
`initial_distortion`. Set `initial_distortion=True` for `delta-initial`.
The power-law rate uses `beta`, not `Drho_rho`; native initialization still
requires nonzero `Drho_rho` (or its `normalize_Dlnrho` default).

### Thermalization and resolution

`FH: xc treatment` selects the critical-frequency treatment: DC only (`xc_dc`),
relativistically corrected DC (`xc_dc_rel`), BR only (`xc_br`), both
(`xc_dc_br`), the visibility-calibrated effective turnover (`xc_corr`;
Evangelista, Chluba & Pace, [arXiv:2501.12822](https://arxiv.org/abs/2501.12822),
Section 4.3), or no DC/BR emission (`no_emission`).
`FH: M treatment` uses an analytical mu shape or a tabulated, splined shape.

`FH: correct gauge xc = 1` enables the additional emission gauge corrections
in `yn_T_aniso_system` when `FH: perturbed therm em = 1`. It defaults to `1`;
set it to `0` to recover the original scalar-clock emission perturbation. It leaves the
selected background `FH: xc treatment` unchanged. The Python attribute is
`FHParameters.correct_gauge_xc`.

When enabled, the temperature perturbation shifts the emission operator's
input and output frequencies through the commutator and changes the local
rate factor multiplying the background emission term. DC-only choices use
the corresponding nonrelativistic or relativistic DC response; `xc_dc_br`
uses the weighted DC + BR response, and `xc_br` uses the BR response. The BR
fit uses the baryon perturbation for the ion-density response at fixed
ionization and composition and is intended for efficient Compton
redistribution. For now, `xc_corr` uses the nonrelativistic DC-only gauge
response with its existing homogeneous rate; a dedicated response will be
added later. `no_emission` remains unaffected.

The evolution equations, analytic Jacobian and full LOS source include these
corrections consistently. The approximate LOS option uses the scattering-limit
source.

The three `FH: ell_max_...` values set the highest multipoles retained for
neutrinos, temperature and distortions. Values below 4 are raised to 4.
The single-wavenumber mode uses `FH: ksing`; the two FH batch modes use
`FH: kmin`, `FH: kmax` and `FH: kpts`. See the run-mode table above for
power-spectrum overrides.

### Electron-density fluctuations

These models are read by `aniso_system` and `aniso_system_deltae`.
`FH: delta_e_model` selects which parameters are used; other model parameters
are ignored. The `_r` suffix denotes a value at recombination (`z = 1100`).

| Model | Parameters (with the `FH:` prefix) |
|---|---|
| `tau_c-power` | `tau_r`, `sigma_r`, `gamma` |
| `tau_c-sigma_e`, `tau_c-sigma_e-const` | `tau_r`, `sigma_r` |
| `zeta_e-Deta_c` | `zeta_r`, `Deta_r` |
| `zeta_e-tau_c` | `zeta_r`, `tau_r` |
| `zeta_e-sigma_e` | `zeta_r`, `sigma_r` |
| `zeta_e-Deta_c_rs` | `zeta_r`, `Deta_r_rs` |
| `s2e_model-<db><w>` | `Deta_r` and a precomputed history from `Ne-models/` |

For the tabulated models, `<db>` is `Planck` or `high-H0`, and `<w>` is
`St`, `0.25`, `0.5`, `1.0` or `2.0`; examples are `s2e_model-PlanckSt` and
`s2e_model-high-H01.0`.

`FH: stat_model` chooses Gaussian or log-normal statistics. `FH: moment_model`
selects kappa variables (`X`) or mu variables (`deltaX`). `FH: p_max_moments`
is read only by `aniso_system_deltae`.

### Curvature power spectrum

`curvature PS model M` determines which power-spectrum parameters are read:

| Model | Parameters |
|---|---|
| `LCDM` | The shared `A0`, `k0`, `nS` and `nrun` settings in the acoustic-heating section of the reference file. |
| `M1` | `curvature PS model Ap`, `kp`, `np` and `kc`. |
| `Box` | None of these model parameters. |
| `LCDM+M1`, `LCDM+Box` | The corresponding combined models. |
| `fNL2+M1`, `fNL2+Box` | Also use `curvature PS model fNL`. |

Setting `curvature PS model M = fNL2+LCDM` stops the code with an error:
this model combination is not supported.

For a tensor power-spectrum calculation, use
`runmode = Freq_hierarchy_power_spectrum` with `FH: ode_def = aniso_system_tensor`.
Here, `tensor to scalar ratio r` sets the tensor amplitude relative to the scalar
amplitude at the pivot scale, and `tensor to scalar index nT` sets its spectral
index. These two settings do not affect the scalar power-spectrum calculation.

## Green's functions and visibility settings

These workflows and their dedicated settings are not yet exposed in Python.

The `Greens:` settings define a scan of delta-function energy injections over
redshift. At each injection redshift, the calculation injects `Greens: Drho/rho`
and evolves to `Greens: run ending redshift`, building the distortion Green's
function.

The visibility is the fraction of injected energy still visible as a distortion
at the end of the evolution. Its settings likewise define a scan of injection
redshifts. For accuracy, use the nonlinear PDE solver with temperature shifting.

| `visibility: scenario` | Injection |
|---|---|
| `decay` | Decaying particles. |
| `delta-t` | Quasi-instantaneous in cosmic time at `tcos(z_h)`. |
| `delta-z` | Quasi-instantaneous in redshift at `z_h`. |
| `const-mu` | Initial mu distortion with `mu = 1.401 Drho/rho`. |

## Global 21cm settings

`Model 21cm signal` (`cosmology.model_21cm`) enables the global signal.

| Key after `21cm modelling:` | Python attribute |
|---|---|
| `f_star` | `cosmology.f_star_21cm` |
| `N_ion` | `cosmology.N_ion_21cm` |
| `f_esc` | `cosmology.f_esc_21cm` |
| `f_X` | `cosmology.f_X_21cm` |
| `f_alpha` | `cosmology.f_alpha_21cm` |

The global 21cm model (Jiten Dhandha, 2021) can run with or without reionization.
When including it, use reionization model 3 or 4 for consistency. Keep the
cosmology consistent with the collapsed-matter-fraction table `dFcoll_dz.dat`;
changing cosmology requires regenerating that table with the corresponding
Python script. The `21cm modelling:` parameters in the reference file apply
when reionization model 3 or 4 is enabled.

## Batch and loop parameters

These workflows and their dedicated settings are not yet exposed in Python.

Batch calculations distribute runs across cores. Combining batch and loop
settings performs a two-dimensional scan, subject to the run-mode restrictions
above. Explicit `batch: pvals` or `loop: pvals` take priority over the generated
range. `pcallid` names the runfile key to vary; `pname` labels the outputs.

## Output settings

`write output` (`solver.write_outputs`) selects progressively more
standard output: negative values disable main output, `0` writes the parameter
report, `1` adds initial/final spectra, `2` adds temperature/heating information,
`3` adds Xi and energy information, and `4` or above adds the remaining standard
tables. Python defaults to `-1`; the native default is `2`. The decay-energy
normalization can still write `temp/test_Hubble.dat` independently of this setting.
`path for output` is `solver.path`; `addition to filename at end` is `solver.addname`.

`special outputs = Greens` writes the final distortion spectrum and visibility
for the single energy injection at `z_h`. It produces the same kind of output
as the `Greens` run mode for one run instead of a redshift scan. `Greens-nu`
does the corresponding photon-injection output; `none` skips special outputs.
Python preserves this setting when reading a runfile, but exposes no
`special_outputs` property. Grace controls also have no Python properties.

The FH output switches control state and spectrum files separately.
`FH: requested outputs` accepts raw state names and basis-qualified names:

```ini
FH: state_file = 1
FH: requested outputs = theta_0 scattering:mu_2 observer:r1_0
```

This writes full state output plus the selected custom-state columns and native
redshift diagnostics. `state_file=0` disables those state files but does not remove
state tables from Python results. Unqualified names refer to raw state columns.
Prefixes are `scattering:` and `observer:`; converted components are `theta`,
`y`, `mu`, and `r1` through the basis's available residual modes. Use `_bg` for
backgrounds or `_<ell>` for multipoles, e.g. `observer:y_bg`.
The same strings work in Python's `fh.custom_outputs` and remain the column names
in the returned/saved custom table. The custom table contains the requested columns alongside the full-state tables.
Python includes original theta in converted columns; native text multipole theta
keeps only the conversion contribution, consistent with the existing basis files.
`FH: spectrum_file` controls native frequency-spectrum files. The separate
`FH: power_spectrum_file` switch controls the angular `power_spectra` file.
Neither switch removes its table from Python results. For compatibility, a
runfile which omits `power_spectrum_file` inherits the value of `spectrum_file`.

Grace's temporary spectrum and image files go under `temp/Sol` and `temp/JPEG`
in the chosen output directory. `Grace: plot type = DIx` shows the distortion;
`Ix` shows the total intensity.

`verbosity level CosmoTherm` controls terminal messages: `-1` is silent, `0`
is normal, `1` also echoes keys as they are read, `2` also prints parameters,
and `3` also prints PDE settings. In Python, pass `verbosity=...` to
`ct.solve_thermalization_problem(...)`.

## Maintaining runfiles

Whenever you add or change a runfile key, update `runfiles/parameters-ref.ini`
and the maintained example files that use the affected feature. Update the
explanations in this guide, the short comments and option lists in the reference,
and any affected settings or comments in those examples. Saved paper runfiles remain unchanged as records of the original runs.
Keep reference-file comments to short descriptions, option lists and useful
range or resolution recommendations. Use section titles and division bars
without empty comment lines; put longer explanations in this guide.

The curated examples should each demonstrate one calculation and carry only the
comments needed to understand that setup.

For research runs:

- Create a folder for each paper under `runfiles/Project-runfiles/`. Keep shared examples
  in `runfiles/` or `runfiles/FH-examples/`. Leave saved paper runfiles unchanged.
- We recommend keeping an exact copy of the runfiles you use, including
  exploratory runs, with a distinct name for each configuration. A short note
  connecting the filename to a figure, table or investigation can help you find
  it again later.
- Start from a reference or example file and remove sections that do not apply
  to your run. Omitting a key uses the code's default or derived setting; it does
  not necessarily disable that feature. Keep important choices explicit.

You can also keep a base configuration and repeat scalar keys near the end of
the same file to collect the changes for a particular run. For scalar values
(a number or a single string), the last valid assignment is used. For example:

```ini
npts = 2000

# Settings for this run
npts = 4000
```

This run uses `npts = 4000`. Label such overrides clearly. For a curated example,
prefer one active assignment per key so the chosen value is easy to find.
List-valued keys are different: repeated lines contribute entries to the list
rather than replacing the earlier list. Use one line for the intended list.
