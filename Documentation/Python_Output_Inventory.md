# Python output inventory

**Audited:** 15 September 2026 · **Scope:** supported thermalization solvers, heating modes 0–10; excludes FH/other drivers.

| Python status | Meaning |
|---|---|
| **Yes** | Available through a current member/getter |
| **Derived** | Calculate from returned arrays; no dedicated getter |
| **No** | Not exposed; may require native calculations or missing state |
| **Native final** | C++ final result, now exposed directly in Python (section 6) |

**Column numbers below follow actual writes, not stale comments.** Quantities listed here are outputs, not an input-parameter audit.

## 1. What each output level writes

Levels are cumulative. Filenames below omit the heating suffix and `addname`.
Default location: `<path>/<solver-mode>/`.

| `write_outputs` | Files added |
|---|---|
| Python `<=0` | Main outputs off; internally uses native `-1` |
| Native `<0` | Main outputs and parameter report off |
| Native `0` | `<path>/run_info/parameter_info`; creates output directories |
| `1` | `Dn_initial`, `Dn_final`, parameter report |
| `2` | `Temperatures`, `ye`, `Heating_rates` |
| `3` | `Energies`, `Xi` |
| `>3` | `functions_z`; `<path>/energetics` if ordinary preliminary solve runs |

Defaults: **Python 0**, **native 2**. All integers >3 use the same branch.

### Conditional files — at every positive level

| Condition | Files added |
|---|---|
| `evolve_Xe` | `Xe_Xp_etc` |
| `include_Lyc_absorption` | `Lyc_Info` |
| `model_21cm` | `Global_21cm_modelling`, `21cm_z` |
| Heating mode 9 | `Cosmic_string_info` |

### Separate controls / exceptions

| File | Trigger |
|---|---|
| `temp/Sol/sol.<count><suffix>` | `Grace_file_save`; initial + step spectra; **not** enabled by level >3 alone |
| `./temp/test_Hubble.dat` | Preliminary solve enabled + heating mode 2 + nonzero startup `Drho_rho`; **ignores output level**, including Python 0 |
| Grace images/video | Separate flags + Grace-enabled build |

## 2. What Python already provides

Main arrays are collected regardless of the main file-output level.

| Member | Getter | Contents |
|---|---|---|
| `z` | `get_z()` | Main redshift grid, Nz values |
| `x` | `get_x()` | Dimensionless frequency grid, Nx values |
| `Dnx` | `get_Dnx()` | Full occupation-number distortion history, Nz × Nx |
| `Tz` | `get_Tz()` | Background temperature T0(1+z), K |
| `Tg` | `get_Tg()` | Reference blackbody temperature, K |
| `Te` | `get_Te()` | Evolved electron temperature, K |
| `Xe` | `get_Xe()` | Ne/NH |
| `XHI` | `get_XHI()` | NHI/NH |
| `XHII` | `get_XHII()` | NHII/NH; native `Xp` |
| `XHeI` | `get_XHeI()` | NHeI/NH |
| `XHeII` | `get_XHeII()` | NHeII/NH |
| `XHeIII` | `get_XHeIII()` | NHeIII/NH |
| `Drho` | `get_Drho()` | Member preserves native Drho; existing getter computes Te/Tg−1 |
| No stored member | `get_DIx()` | Computes reference-relative intensity, Jy/sr |
| No exposed member | `get_21cm()` | Dictionary: z, TR, TM, TS, dTb; own z<1000 grid |

### Additional native histories

Read-only attributes; each returns a Python list aligned with `result.z`.
Use `np.asarray(result.Tg_N)` for NumPy operations. No new interpolation getters.

| Members | Contents |
|---|---|
| `Tg_N`, `Tg_rho` | Effective number/energy temperatures, K |
| `DTg_Tg_N`, `DTg_Tg_rho` | Accurate effective-temperature shifts relative to Tg |
| `ye`, `Dye`, `yg` | Accumulated Compton y quantities |
| `DG21_G21`, `DG31_G31` | Native number/energy distortion moments |
| `DT_Tg_shift_tot`, `DTg_Tz_rho_in`, `DTg_Tz_N_in` | Native shift bookkeeping |
| `drhodlnz_external`, `drhodlnz_Hubble`, `drhodlnz_CS`, `drhodlnz_em`, `drhodlnz_Lyc`, `drhodlnz_reion`, `drhodlnz_low`, `drhodlnz_high_heat` | All eight Heating_rates columns |
| `Te_bg`, `Xe_bg`, `Te_Tg_bg` | Native background comparison histories |
| `Idc` | Native double-Compton emission integral |
| `dXHI1s_dz_phot`, `dXHeI1s_dz_phot`, `dXHeII1s_dz_phot` | Net photoionization contributions; zero with Ly-c absorption disabled |

27 extra doubles per redshift (216 bytes), independent of file-output level.
Existing text exporter does not include these new histories.

- Temperature/fraction/Drho getters also accept `z`.
- Dnx/DIx getters also accept `z` or `(z,x)`.
- Raw getters return stored samples; queried histories require positive z and ≥2 samples.
- Spectral interpolation requires ≥2 redshifts and frequencies.
- 21cm has no interpolation; empty when disabled/no eligible steps.
- **Drho is a temperature ratio, not radiation energy density.** Helium fractions are normalized to NH.

## 3. Standard file columns

### `Dn_initial`, `Dn_final` — level ≥1

**14 columns · one row per frequency · intensity in Jy/sr.**
Python coverage below is for stored epochs/final spectrum. **Initial spectrum: missing.**

Notation: `d=Dnx`, `npl(x)=1/(exp(x)-1)`, `r=Tg/Tz`, `Tref0=Tg/(1+z)`,
`F=2*h/c²*(Tref0/(h/kB))³*1e23`.

| # | Column | Python |
|---|---|---|
| 1 | `x` | Yes: `get_x()` |
| 2 | `x^3 * d` | Derived |
| 3 | `x^3 * (d + npl(x))` | Derived |
| 4 | `(T-TCMB)/TCMB [header label]` | No; see header notes |
| 5 | `DI = F*x^3*d` | Yes: `get_DIx()[-1]` |
| 6 | `DI_N` | Yes: `get_DI_N()` |
| 7 | `DI_G` | Yes: `get_DI_G()` |
| 8 | `DI_GD` | Yes: `get_DI_GD()` |
| 9 | `nu [GHz]` | Derived; also native final `.nu` |
| 10 | `I_CMB = F*x^3*npl(x*r)` | Derived |
| 11 | `I = F*x^3*(d+npl(x))` | Derived |
| 12 | `DI_CMB = F*x^3*(d+npl(x)-npl(x*r))` | Derived; also native final `.DI` |
| 13 | `DI_MY` | Yes: `get_DI_MY()` |
| 14 | `DI_GMY` | Yes: `get_DI_GMY()` |

| Header data | Contents |
|---|---|
| Always | Code version, z, yg, three decomposition coefficients |
| Decay photon injection | x_dec, m_X [eV], Gamma_dec, f_dec, f_dm, stimulated-decay flag |

- `nu=x*Tref0/(h/kB)/1e9` GHz; `m_X=2*x_dec*kB*T0/e` eV.
- Header says `D_T, y, mu`; **actual coefficient order is `D_T, mu, y`**.
- Column 4 actually writes `compute_DTg_x(x,d,r)` for `x*r<150`, otherwise 0; no explicit addition of `r-1`.
- **`DI_CMB` differs from Python `get_DIx()`**, which is relative to Tg.

### `Temperatures` — level ≥2

**23 columns · history · temperatures in K.**

| # | Column | Python |
|---|---|---|
| 1 | `z` | Yes |
| 2 | `Tz` | Yes |
| 3 | `Te` | Yes |
| 4 | `Tg` | Yes |
| 5 | `Tg_rho` | Yes |
| 6 | `Tg_N` | Yes |
| 7 | `Te/Tz-1` | Derived |
| 8 | `abs(Te/Tz-1)` | Derived |
| 9 | `Tg_rho/Tz-1` | Derived |
| 10 | `abs(Tg_rho/Tz-1)` | Derived |
| 11 | `Tg_N/Tz-1` | Derived |
| 12 | `abs(Tg_N/Tz-1)` | Derived |
| 13 | `Te/Tg-1` | Yes: `get_Drho()` |
| 14 | `abs(Te/Tg-1)` | Derived |
| 15 | `Tg_rho/Tg-1` | Derived |
| 16 | `abs(Tg_rho/Tg-1)` | Derived |
| 17 | `Tg_N/Tg-1` | Derived |
| 18 | `abs(Tg_N/Tg-1)` | Derived |
| 19 | `cosm->Te(z)` | Yes: `Te_bg` |
| 20 | `cosm->TCMB(z)` | Yes: Tz at matching z |
| 21 | `Th_z^2*I4_Int_pl` | Derived + native constants |
| 22 | `Th_g^2*Idc` | Derived using `Idc` |
| 23 | `(Th_g/Th_z)^2*Idc/I4_Int_pl-1` | Derived using `Idc` |

| Quantity | Native definition |
|---|---|
| `Tg_rho` | `Tg*(1+DG31/G31_Int_pl)^(1/4)` |
| `Tg_N` | `Tg*(1+DG21/G21_Int_pl)^(1/3)` |
| `Th_z` | `kB*Tz/(me*c²)` |

Normalized native moments and effective temperatures are now returned directly; no reintegration needed.

### `ye` — level ≥2

**4 columns · accumulated y histories.**

| # | Column | Python |
|---|---|---|
| 1 | `z` | Yes |
| 2 | `ye` | Yes: electron y |
| 3 | `Dye` | Yes: y difference |
| 4 | `yg` | Yes: reference-radiation y |

### `Heating_rates` — level ≥2

**9 columns · history.** Actual values are `(1+z)*drhodz_*`, despite the `drhodlnz_*` labels.

| # | Column | Python |
|---|---|---|
| 1 | `z` | Yes |
| 2 | `drhodlnz_external` | Yes: external heating |
| 3 | `drhodlnz_Hubble` | Yes: Hubble |
| 4 | `drhodlnz_CS` | Yes: Compton scattering |
| 5 | `drhodlnz_em` | Yes: free-free/double Compton |
| 6 | `drhodlnz_Lyc` | Yes: Lyman continuum |
| 7 | `drhodlnz_reion` | Yes: reionization |
| 8 | `drhodlnz_low` | Yes: low-frequency sources |
| 9 | `drhodlnz_high_heat` | Yes: high-frequency heating |

Rates concern Te/Tg evolution. Native sign convention: negative net rate means heating. `CS` here means Compton scattering, not cosmic strings.

### `Energies` — level ≥3

**6 columns · history.**

| # | Column | Python |
|---|---|---|
| 1 | `z` | Yes |
| 2 | `Get_DG21_G21()` | Yes: photon-number moment |
| 3 | `Get_DG31_G31()` | Yes: energy moment |
| 4 | `Get_DT_Tg_shift_tot()` | Yes: cumulative temperature shift |
| 5 | `Get_DTg_Tz_rho_in()` | Yes: initial energy-based offset |
| 6 | `Get_DTg_Tz_N_in()` | Yes: initial number-based offset |

### `Xi` — level ≥3

**5 columns · history.**

| # | Column | Python |
|---|---|---|
| 1 | `z` | Yes |
| 2 | `Get_Xe()` | Yes: `get_Xe()` |
| 3 | `Get_Te_Tg()` | Derived: Te/Tg |
| 4 | `cosm->Xe(z)` | Yes: `Xe_bg` |
| 5 | `cosm->Te_Tg(z)` | Yes: `Te_Tg_bg` |

### `functions_z` — level >3

**26 columns · separate 1,000-point grid · entire table missing from Python.**
Computed before the main evolution. Background fractions are not the evolved fractions.

| # | Column |
|---|---|
| 1 | `z` |
| 2 | `cosm.H(z)` |
| 3 | `DH_H = compute_DHz_Hz(DEF,0,z)` |
| 4 | `abs(DH_H)` |
| 5 | `cosm.rho_g_g_cm3(z)` |
| 6 | `Dr_r = compute_Drho_rho(DEF,0,z)` |
| 7 | `abs(Dr_r)` |
| 8 | `Tz = cosm.TCMB(z)` |
| 9 | `Teff/Tz-1; Teff=Tz*(1-Dr_r)^0.25` |
| 10 | `abs(Teff/Tz-1)` |
| 11 | `Te_Rec/Tz-1` |
| 12 | `abs(Te_Rec/Tz-1)` |
| 13 | `cosm.N1s(z)/NH` |
| 14 | `cosm.NHeI(z)/NH` |
| 15 | `cosm.NHeII(z)/NH` |
| 16 | `cosm.NHeIII(z)/NH` |
| 17 | `cosm.Xe(z)` |
| 18 | `cosm.X1s(z)` |
| 19 | `cosm.XHeI1s(z)` |
| 20 | `cosm.XHeII1s(z)` |
| 21 | `cosm.XeSaha_corr(z)` |
| 22 | `cosm.Xe(z)+cosm.XeSaha_corr(z)` |
| 23 | `cosm.omega_Plasma_eV(z)` |
| 24 | `cosm.x_Plasma(z)` |
| 25 | `cosm.m_gamma_eV(z)` |
| 26 | `cosm.x_gamma(z)` |

Units: `rho_g_g_cm3` in g/cm³; `*_eV` in eV; `x_*` dimensionless. `Te_Rec=cosm.Te(z)`.

## 4. Conditional file columns

### `Xe_Xp_etc` — `evolve_Xe`

**Mixed text/numbers, no header.** Tokens in order:

| Tokens | Contents | Python |
|---|---|---|
| 1–7 | z, XHI, Xp, XHeI, XHeII, XHeIII, Xe | Yes; Xp = XHII |
| 8 | cosm→Xe(z) | Yes: `Xe_bg` |
| 9–10 | Te, Te/Tg | Yes / Derived |
| 11 | Literal `Drho=` | Text |
| 12 | Te/Tg−1 | Yes: get_Drho() |
| 13 | Literal `Ly-c:` | Text |
| 14–16 | dXHI1s_dz_phot, dXHeI1s_dz_phot, dXHeII1s_dz_phot | Yes |

### `Lyc_Info` — `include_Lyc_absorption`

**12 columns · no header.**

| # | Column | Python |
|---|---|---|
| 1 | `z` | Yes |
| 2 | `muc_HI` | No |
| 3 | `muc_HI+xec_HI = L_HI` | No |
| 4 | `muc_HeI` | No |
| 5 | `muc_HeI+xec_HeI = L_HeI` | No |
| 6 | `muc_HeII` | No |
| 7 | `muc_HeII+xec_HeII = L_HeII` | No |
| 8 | `XHI+Xp` | Derived |
| 9 | `XHeI+XHeII+XHeIII` | Derived |
| 10 | `XHeI` | Yes |
| 11 | `XHeII` | Yes |
| 12 | `XHeIII` | Yes |

Definitions for each species s: `xec_s=(h/kB)*nu_ion_s/Te`, `L_s=log(N_s,1s/N_s,1s,eq)`, `muc_s=L_s-xec_s`.
Equilibrium densities: `Ne*Np*gHI1s_eq(Te)`, `Ne*NHeII*gHeI1s_eq(Te)`, `Ne*NHeIII*gHeII1s_eq(Te)`.

### `Global_21cm_modelling` — `model_21cm`

**11 columns · file z<200 · Python 21cm grid z<1000.**

| # | Column | Python |
|---|---|---|
| 1 | `z` | Yes: 21cm dictionary |
| 2 | `TR [K]` | Yes: 21cm dictionary |
| 3 | `TM [K]` | Yes: 21cm dictionary |
| 4 | `TS [K]` | Yes: 21cm dictionary |
| 5 | `dTb [mK]` | Yes: 21cm dictionary |
| 6 | `xe` | Yes on main history grid; not in 21cm dictionary |
| 7 | `xHI` | Yes on main history grid; not in 21cm dictionary |
| 8 | `xHII` | Yes on main history grid; not in 21cm dictionary |
| 9 | `xHeI` | Yes on main history grid; not in 21cm dictionary |
| 10 | `xHeII` | Yes on main history grid; not in 21cm dictionary |
| 11 | `xHeIII` | Yes on main history grid; not in 21cm dictionary |

TR is the radiation temperature at the line, not simply Tg. Match ionization values by redshift; grids can differ.

### `21cm_z` — `model_21cm`

**7 columns · no header · z<50.**
`j` = last index with `x[j] < (1.4/56.75)/(1+z)`; defaults to 0. No frequency interpolation.

| # | Column | Python |
|---|---|---|
| 1 | `z` | Yes |
| 2 | `j` | Derived |
| 3 | `Dnx[j]*x[j]^3` | Derived |
| 4 | `npl(x[j])*x[j]^3` | Derived |
| 5 | `abs(Dnx[j]/npl(x[j]))` | Derived |
| 6 | `x[j]` | Derived |
| 7 | `abs(Dnx[j])` | Derived |

### `Cosmic_string_info` — heating mode 9

**8 columns · source contributions multiplied by −(1+z), not accumulated energies.**
`r` = radiation contribution; `t` = total with matter-era sources added.

| # | Column | Python |
|---|---|---|
| 1 | `z` | Yes |
| 2 | `Cosmic_Strings_xabs(z)` | No |
| 3 | `Drho_rho_r` | No |
| 4 | `Drho_rho_t-Drho_rho_r` | No |
| 5 | `Drho_rho_t` | No |
| 6 | `DN_N_r` | No |
| 7 | `DN_N_t-DN_N_r` | No |
| 8 | `DN_N_t` | No |

## 5. Other outputs

### `<path>/energetics<suffix>`

**19 columns · no header · separate preliminary grid · all missing from Python.**

| Control | Value |
|---|---|
| Required | Level >3 + `RP.solve_g_energetics` + ordinary preliminary branch |
| Disabled preliminary solve | Heating modes 6, 7, 8, 10 |
| Alternative branch | Mode 2 + nonzero startup Drho_rho → test_Hubble.dat |
| Step | `dz=-5e-4*z`, with final-step adjustment |

`s0…s5 = Sz_e.y[0…5]` in the preliminary solver. Source meanings: comoving particle/energy variables, temperature ratio, logarithmic particle abundances and integrated energy release.

| # | Column |
|---|---|
| 1 | `z` |
| 2 | `abs(s0)` |
| 3 | `const_me_gr*abs(s0)*(1+z)^3` |
| 4 | `s1` |
| 5 | `abs(s1)` |
| 6 | `const_me_gr*s1*(1+z)^4` |
| 7 | `const_me_gr*abs(s1)*(1+z)^4` |
| 8 | `s2` |
| 9 | `abs(s2)` |
| 10 | `compute_Drho_rho(DEF,z,zs)*cosm.rho_g_1_cm3(0)` |
| 11 | `NXa3 = exp(s3)` |
| 12 | `NXa3stim = exp(s4)` |
| 13 | `-s3/Gamma_dec` |
| 14 | `cosm.t(z)` |
| 15 | `-s4/Gamma_dec` |
| 16 | `PIpars.t_dec_stim(z,cosm)` |
| 17 | `fac*NXa3` |
| 18 | `fac*(1+2*ninj)*NXa3stim` |
| 19 | `s5` |

```text
xav  = PIpars.x_dec/(1+z)
ninj = exp(-xav)/(1-exp(-xav))
fac  = (G21_Int_pl/G31_Int_pl)*xav*Gamma_dec/cosm.H(z)
       * exp(-((1+z)/1.98e6)^2.5)
```

Decay-related columns are always written inside this file's output block; zero rates can give nonfinite values.

### `./temp/test_Hubble.dat`

**9 columns · no header · separate preliminary grid · all missing from Python.**
Trigger: preliminary solve enabled, heating mode 2, nonzero startup Drho_rho. Ignores output level.
Starts at `min(z_X*1e5,1e13)`; path is relative to the working directory.

| # | Column |
|---|---|
| 1 | `z = exp(D.lza[k])` |
| 2 | `D.ta[k]` |
| 3 | `D.DH_H[k]` |
| 4 | `H = D.H[k]` |
| 5 | `Hz = cosm.H(z)` |
| 6 | `H/Hz` |
| 7 | `D.rho_X[k]` |
| 8 | `D.Drho_g[k]` |
| 9 | `D.Dlnrho_CMB[k]` |

`D.rho_X` and `D.Drho_g` are comoving preliminary-solve variables.

### `parameter_info` report

| Group | Contents | Retained in CTSolution? |
|---|---|---|
| Cosmology / recombination | Native settings summaries | No |
| Solver | Frequency/redshift limits, output level/path/suffix, Grace flags | No |
| Heating / sources | Heating and nested injection/emission/string/conversion settings | No |
| Derived setup | sig_h, t_h, dz_h, t_X, Gamma_X, Drho_rho_inj, sig_inj, t_cosmic_in, t_cosmic_end, finj, f_dm, Dlnrho_finj1, RF settings | No |

Human-readable report, not a complete serialized configuration. Caller input objects exist separately; setup modifies copies, so they may differ from effective settings.

### Other switches

| Output | Current behavior |
|---|---|
| Grace spectral snapshots | Same 14 columns as Dn_final; default off; no direct Python flag property |
| Grace flags from Python runfile reading | Cleared by temporary native level −1 during conversion |
| Analytic-comparison snapshots | Writer returns immediately; no file |
| Greens / Greens-nu | Separate special outputs, outside this inventory |

## 6. Native final results — now exposed in Python

**Final quantities, not histories.** Access directly as `result.solver_mode`, `result.Jmu`, `result.nu`, etc. Read-only scalar properties; nu and DI return owning NumPy arrays. The wrapper moves the native arrays without retaining a duplicate result object.

| C++ field | Meaning / assignment |
|---|---|
| `solver_mode` | Actual solver-mode string |
| `Drho_rho_inj` | Total injected fractional energy from derived settings |
| `Drho_rho_d` | Final distortion energy, `Get_Drho_rho_d()` |
| `f_X` | Set from derived setup for heating mode 2; initialized to zero otherwise |
| `Jmu` | Final `compute_mu(x10,Dnx10,Tg,Te)/ASD.mu_x10` |
| `Jd` | Final distortion energy divided by injected fractional energy |
| `JN` | Final `Get_DN_N_tot()/initial.DN_N` |
| `Jrho` | Final `Get_Drho_rho_tot()/Drho_rho_inj` |
| `JrhoN` | Final `(Get_Drho_rho_tot()-(4/3)*Get_DN_N_tot())/Drho_rho_inj` |
| `Tg_Tz` | Final Tg/Tz; also derivable from returned temperatures |
| `Te_Tg` | Final Te/Tg; also derivable from returned temperatures |
| `nu` | Final physical frequency grid in GHz |
| `DI` | Final intensity **relative to the CMB**, corresponding to spectral DI_CMB, not get_DIx() |

Zero-normalization ratios can be nonfinite.

## 7. Existing Python text exporter

| Item | Current behavior |
|---|---|
| Call | `ct.save_solution(result, filename, ids=-1)` |
| Selection | `ids` selects spectra; default last spectrum |
| First row per spectrum | z, x, Dnx, Tz, Tg, Te, Drho, Xe, XHI, XHII, XHeI, XHeII, XHeIII |
| Remaining rows | x, Dnx only |
| Precision | 8 significant digits |
| Drho | Uses stored native array |
| Independent full histories | Not exported |
| Native output levels | Not implemented by this exporter |
| Matching loader | None |

### NPZ archive — implemented

| Item | Behavior |
|---|---|
| Save | `ct.save_results(result, "run.npz", write_outputs=2, spectra="final")` |
| Load | `ct.load_results("run.npz")` → same getter names |
| Always | Reference histories z/Tz/Tg/DTg_Tg_N; x; selected raw Dnx; native final nu/DI and scalar summaries |
| Level 2 adds | Te/Drho, effective temperatures/shifts, Te_bg, Idc, ye/Dye/yg, eight heating rates |
| Level 3 adds | Energy/number bookkeeping, Xe/Xe_bg/Te_Tg_bg |
| Levels >3 | Same available data as 3; missing special tables recorded in coverage metadata |
| Conditional, all levels | Evolved ionization histories if enabled; photoionization rates if evolved with Ly-c; nonempty 21cm histories |
| Default spectrum | One final Dnx row, copied directly from native memory |
| Full spectra | Explicit `spectra="all"`; no separate duplicate final Dnx row |
| Derived spectra | Recomputed using the existing getters after loading |
| Grids after loading | `get_z()` for full histories; `spectrum_z` for saved spectra and GMY fits |
| Metadata | JSON: format/package/native versions, saved level, spectrum choice, units/reference conventions and coverage |
| Limitations | Initial spectrum, special tables and complete input configuration absent; no solver restart |
| File representation | Compressed NPZ; no pickled objects; standard NumPy can inspect it |

Loaded results retain the native final `.nu`/`.DI` exactly. These are separate from
raw Dnx and its reference grid, preserving both existing native representations.
Unavailable quantities raise AttributeError; final-only archives do not support
spectral interpolation. Returned arrays own their data after the archive closes.

Verified: levels 1–4, final/all spectral selection, native final and derived values,
thermal interpolation and conditional ionization roundtrips in the existing check;
21cm roundtrip in a short z=35→34 run. Malformed spectral dimensions are rejected.

## 8. Comparison notes

| Issue | Consequence |
|---|---|
| Python collection starts after first step | `Dnx[0]` is not Dn_initial |
| First invocation writes only a header: Temperatures, ye, Heating_rates, Energies, Xi, Cosmic_string_info | Numeric rows can omit the first Python sample |
| Extra final native update; no extra main history append | Verify final values by quantity; don't assume exact correspondence |
| Extra final update also collects 21cm | Final redshift can occur twice |
| x copied once; Tg can change | Physical frequencies require epoch-specific reference temperature |
| Xe_Xp_etc and Cosmic_string_info use local string streams | Default precision, despite file streams configured for 16 digits |

**New collection checked:** compiled and passed the existing installation check: no-file
array access and a short level-3 PDE-non-linear run with nonzero mu and Ly-c enabled.
Compared temperature, y, heating, energy, background, Idc and photoionization columns.
Other solvers/heating regimes remain unverified.

**Earlier reference files checked:** Dn_initial/final each 3690×14; Temperatures 2244×23; Heating_rates 2244×9; ye 2244×4. Other cases traced in source, not newly run.

## 9. Availability gaps at a glance

| Group | Missing from current Python results |
|---|---|
| Spectra | Initial spectrum; brightness-temperature diagnostic (column 4) |
| Histories | Main ye, Heating_rates, Energies and Xi quantities are now retained |
| Background / integrals | Separate functions_z table |
| Conditional diagnostics | Ly-continuum chemical potentials; cosmic-string diagnostics |
| Preliminary solves | energetics, test_Hubble tables |
| Already in C++ | **Now exposed:** all final fields in section 6 |
| Metadata | Full configuration snapshot, effective derived settings and remaining header diagnostics; NPZ records package/native versions |

## 10. Requested quantities: can they be derived?

**Implemented:** native temperature histories plus on-demand spectral getters.

| Getter | Returns |
|---|---|
| `get_DI_N()` | Spectrum relative to the number-temperature blackbody |
| `get_DI_G()` | Spectrum minus the linear number-temperature G shift |
| `get_DI_GD()` | Spectrum minus the fitted G component |
| `get_DI_MY()` | Fitted mu + y spectrum |
| `get_DI_GMY()` | Fitted G + mu + y spectrum |
| `get_GMY()` | Dictionary: `D_T`, `mu`, `y`, each an Nz array |

Spectra are owning NumPy arrays of shape `(Nz, Nx)`, in present-day Jy/sr,
matching `get_DIx()`. Use `[-1]` for the final spectrum. These getters calculate
all stored epochs on request; no interpolation arguments, cache or extra stored
spectral histories. The fit uses the full stored frequency grid. Coefficients are
dimensionless; fitted `D_T` is relative to Tg and fitted `y` is distinct from
integrated `ye`, `Dye`, `yg`.

```python
DI_N_final = result.get_DI_N()[-1]
fit = result.get_GMY()
mu_final = fit["mu"][-1]
```

`Tg_N`/`Tg_rho` are already stored attributes. Simple temperature ratios and
absolute-value columns remain ordinary calculations from the returned arrays.

| Quantity | Needed | Derivation / existing native routine |
|---|---|---|
| `T_N` (native `Tg_N`) | Native `DG21_G21`, Tg | Already returned as `Tg_N` |
| `T_rho` (native `Tg_rho`) | Native `DG31_G31`, Tg | Already returned as `Tg_rho` |
| `DI_N` | Spectrum + number-temperature shift | `F*x^3*(Dnx-temperature_shift_pre(x,delta_T_N))` |
| `DI_G` | Spectrum + number-temperature shift | `F*x^3*(Dnx-nG_func(x)*delta_T_N)` |
| `D_T`, mu, y | x, Dnx | Existing `decompose_GMY(x,Dnx)`; fits occupation-number G/M/Y shapes with x^6 weights |
| `DI_GD` | D_T, spectrum | `F*x^3*(Dnx-D_T*nG_func(x))` |
| `DI_MY` | mu, y | `F*x^3*(mu*nM_func(x)+y*nY_func(x))` |
| `DI_GMY` | D_T, mu, y | `F*x^3*(D_T*nG_func(x)+mu*nM_func(x)+y*nY_func(x))` |

- `delta_N=DG21/G21_Int_pl`, `delta_rho=DG31/G31_Int_pl`.
- If reintegrating independently, rebuild native weights with `compute_all_Lagrange_Polynomial_weights(5,x,...,weight_func)`, where `weight_func=x^3`; then use `compute_DGi_Integrals` with the native boundary exclusion (current `buf=1`). This needs numerical integration, not just a temperature ratio.
- Use native `special_func_photon_integrals(delta_N,1/3)` for `delta_T_N`; subtracting 1 from a rounded temperature ratio loses precision for tiny distortions.
- Native moments, temperatures and precise shifts are collected directly in `Solution_History`; derived spectra need no extra spectral storage.
- Independent least-squares reconstruction from the supplied final-spectrum file reproduced DI_GD/DI_MY/DI_GMY with maximum error below **2.1e-14 of each column's peak amplitude**. One file checked; this is not validation across every solver/model.
- The wrapper calls native `temperature_shift_pre`, G/M/Y shapes and `decompose_GMY`; it does not duplicate the native fit or reintegrate photon moments.
- Verified in the existing installation check: all five final derived spectra and fit coefficients against native output (short PDE-non-linear nonzero-mu run); synthetic signed G/M/Y mixtures and zero spectra across multiple epochs. This does not validate every physical regime.

## Sources

| Topic | Code |
|---|---|
| Output levels, sampling, final returns | [Solve_PDE.cpp](../Thermalization_Module/Solve_PDE.cpp) |
| Files and columns | [Solve_PDE_outputs.cpp](../Thermalization_Module/Solve_PDE_Plugins/Solve_PDE_outputs.cpp) |
| Native result structures | [Solve_PDE.h](../Thermalization_Module/Solve_PDE.h) |
| Python getters and exporter | [CT_python_bindings_output.h](../python/CT_python_bindings_output.h) |
| NPZ save/load and loaded getters | [results.py](../python/cosmotherm/results.py) |
| Python return construction | [CT_python_bindings_eval.h](../python/CT_python_bindings_eval.h) |
| Module functions | [CT_python_bindings.cpp](../python/CT_python_bindings.cpp) |
| Preliminary energetics | [Solve_PDE_energetics.cpp](../Thermalization_Module/Solve_PDE_Plugins/Solve_PDE_energetics.cpp) |
| Lyman continuum | [define_PDE_Ly_continuua.cpp](../Thermalization_Module/define_PDE_Plugins/define_PDE_Ly_continuua.cpp) |
| Global 21cm | [solution_21cm_modelling.cpp](../Tools/Global_21cm_modelling/solution_21cm_modelling.cpp) |
| Brightness-temperature formula | [analytic_solutions.cpp](../Thermalization_Module/Thermalization_Tools/analytic_solutions.cpp) |
