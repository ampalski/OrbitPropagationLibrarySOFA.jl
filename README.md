# OrbitPropagationLibrarySOFA

[![Build Status](https://github.com/ampalski/OrbitPropagationLibrarySOFA.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/ampalski/OrbitPropagationLibrarySOFA.jl/actions/workflows/CI.yml?query=branch%3Amain)

## Overview

A pure Julia implementation of the IAU timing and coordinate transformation functions, as published in the SOFA routines with supplemental material derived from Vallado.

This package is intended to be used as the timing and coordinate backbone for an Earth orbit propagation library rather than as a general astronomy toolkit like SOFA. As such, some function signatures differ from SOFA and may evolve as additional functionality is added (see [Future Plans](#future-plans)). To maintain compatibility with USSF standards, the current implementation focuses on IAU-76/FK-5 and TEME models.

### Capabilities

- **Two-Part Julian Dates & Calendar Utilities**
  - `JDate` and `MJDate` types (subtypes of `JulianDate{T<:Real}`) using the SOFA two-part epoch convention to preserve sub-millisecond timing precision, with conversion (`jdate_to_mjdate`, `mjdate_to_jdate`) and ordering (`<`) support.
  - Calendar date-vector (`[year, month, day, hour, minute, seconds]`) conversions (`datevec2jdate`, `jdate2datevec`), date normalization (`fixdatevec`), and Julian centuries since J2000.0 (`juliancentury`).
- **Time Scales, EOP Lookups & Sidereal Time**
  - Conversions between `:UTC`, `:UT1`, `:TAI`, `:TT`, and `:TDB` via `convert_jd` (conversion *from* `:TDB` is not yet supported).
  - Leap-second ($\Delta\text{AT} = \text{TAI} - \text{UTC}$) and bundled Earth Orientation Parameter ($\Delta\text{UT1} = \text{UT1} - \text{UTC}$, polar motion $x_p, y_p$, and length-of-day $\text{LOD}$) lookups via `dat`, `dat_datevec`, and `dut1`.
  - Greenwich Mean Sidereal Time (`gmst`, supporting IAU-1982, 2000, and 2006 models) and Greenwich Apparent Sidereal Time (`gast`, 1994 model), in radians.
- **Coordinate Frame Transformations**
  - Supported frames: `:ITRF`, `:PEF`, `:TOD`, `:TEME`, `:MOD`, and `:J2000`.
  - High-level multi-step API (`convert_pos`, `convert_vel`, `convert_posvel`, `convert_state`) that transforms between any two supported frames, automatically handling intermediate time-scale conversions and Earth-rotation velocity terms ($\boldsymbol{\omega} \times \mathbf{r}$ using EOP $\text{LOD}$).
  - Low-level pairwise IAU-76/FK-5 and TEME vector transforms and passive $3 \times 3$ rotation matrices for each step in the chain (`ITRF ↔ PEF ↔ TOD ↔ MOD ↔ J2000`, plus `TEME ↔ TOD`), including velocity transforms (`pef2tod76_vel`, `tod2pef76_vel`).
- **Performance & Automatic Differentiation**
  - Built on `StaticArrays` (`SVector`/`SMatrix`) to avoid unnecessary allocations in tight propagation loops.
  - Parameterized over `<:Real` types for automatic differentiation compatibility (e.g., `ForwardDiff.jl`) with respect to both states and epochs.

## Usage Examples

### Timing, Calendar & Sidereal Time

```julia
using OrbitPropagationLibrarySOFA

# Convert a UTC date vector [yr, mon, day, hr, min, sec] to two-part JDate and MJDate
date = [2014.0, 8, 28, 6, 46, 24.461]
jd_utc, mjd_utc = datevec2jdate(date; system = :UTC)

# Convert between time scales (:UTC, :UT1, :TAI, :TT, :TDB)
jd_ut1 = convert_jd(jd_utc, :UT1)
jd_tai = convert_jd(jd_utc, :TAI)
jd_tt  = convert_jd(jd_utc, :TT)
jd_tdb = convert_jd(jd_tt, :TDB)

# Convert back to a calendar date vector or normalize out-of-bounds dates
dv = jdate2datevec(jd_utc)
dv_norm = fixdatevec([2024.0, 5, 32, 25, 0, 0])  # [2024.0, 6.0, 2.0, 1.0, 0.0, 0.0]

# Query leap seconds, dUT1 (seconds), and sidereal time (radians)
ΔAT  = dat(mjd_utc)
ΔUT1 = dut1(jd_utc)
θ_gmst = gmst(jd_ut1; model = 82)   # model: 82 (default), 00, or 06
θ_gast = gast(jd_ut1; model = 94)
```

### High-Level Frame Conversions

The high-level functions (`convert_pos`, `convert_vel`, `convert_posvel`, and `convert_state`) accept any `JulianDate` and automatically convert the epoch to the time scale required by each intermediate rotation (`:UTC`, `:UT1`, or `:TT`). Any consistent length and length-per-second units (e.g., km and km/s, or m and m/s) may be used.

```julia
using OrbitPropagationLibrarySOFA
using StaticArrays

jd_utc, _ = datevec2jdate([2004.0, 4, 6, 7, 51, 28.386009]; system = :UTC)

r_itrf = SA[-1033.479383, 7901.2952754, 6380.3565958]  # km
v_itrf = SA[-3.22563652, -2.87245145, 5.531924446]     # km/s
state_itrf = vcat(r_itrf, v_itrf)

# Convert position, velocity, or full 6-element state between any supported frames
r_j2000 = convert_pos(r_itrf, :ITRF, :J2000, jd_utc)
v_j2000 = convert_vel(r_itrf, v_itrf, :ITRF, :J2000, jd_utc)
r_j2000, v_j2000 = convert_posvel(r_itrf, v_itrf, :ITRF, :J2000, jd_utc)
state_j2000 = convert_state(state_itrf, :ITRF, :J2000, jd_utc)

# Convert between TEME (e.g., SGP4 output) and J2000 (standard Vectors also work)
state_teme = convert_state(Vector(state_j2000), :J2000, :TEME, jd_utc)
```

### Pairwise Transforms & Rotation Matrices

For direct control over individual reduction steps—or to form a reusable $3 \times 3$ rotation matrix—use the pairwise functions with the appropriate time scale at each step (`:TT` for `J2000 ↔ MOD ↔ TOD ↔ TEME`, `:UT1` for `TOD ↔ PEF`, and `:UTC` for `PEF ↔ ITRF`). Pairwise vector transforms expect `SVector{3}` inputs.

```julia
using OrbitPropagationLibrarySOFA
using StaticArrays

jd_utc, _ = datevec2jdate([2014.0, 8, 28, 6, 46, 24.461]; system = :UTC)
jd_ut1 = convert_jd(jd_utc, :UT1)
jd_tt  = convert_jd(jd_ut1, :TT)

# Step-by-step position transformation: J2000 -> MOD -> TOD -> PEF -> ITRF
r_j2000 = SA[23141.52, 35279.3, -5.05699]
r_mod   = j20002mod76(r_j2000, jd_tt)
r_tod   = mod2tod76(r_mod, jd_tt)
r_pef   = tod2pef76(r_tod, jd_ut1)
r_itrf  = pef2itrf76(r_pef, jd_utc)

# Or compose the passive 3x3 rotation matrices directly (ITRF -> J2000)
W = itrf2pef76_matrix(jd_utc)
R = pef2tod76_matrix(jd_ut1)
N = tod2mod76_matrix(jd_tt)
P = mod2j200076_matrix(jd_tt)
Q_itrf2j2000 = P * N * R * W
```

## Future Plans
- Support for GCRF (vice the current J2000)
- User defined EOP values, particularly for date values beyond what is included.
- More complete leap second handling

## License Note

This package uses routines and computations derived from software provided by SOFA under license (see the LICENSE); and does not itself constitute software provided by and/or endorsed by SOFA.
