# DC Motor Identification Pipeline

## Overview

This document describes the full parameter identification pipeline for a brushed DC motor
with gearbox, developed as part of a Furuta (rotary inverted) pendulum project.
All data is real experimental data — acquired from a physical motor bench using an
STM32H755 microcontroller. No simulation, no synthetic data.

The goal is to extract a complete parameter set from hardware experiments, which then feeds
a nonlinear grey-box model and an Unscented Kalman Filter (UKF) for state estimation.

---

## Hardware Setup

| Component | Details |
|-----------|---------|
| Microcontroller | STM32H755 (dual-core) |
| Motor | Brushed DC motor with gearbox, N = 13.7335 |
| Motor driver | MD10C (PWM-controlled H-bridge) |
| Current sensor | INA240 — differential, 100nF filter cap across inputs |
| Encoder | 64 PPR, on motor shaft |
| Sampling rate | 20 kHz (Ts = 50 µs) |
| PWM scheme | Center-aligned, ADC triggered at midpoint (avoids switching noise) |
| Data storage | Binary `.bin` files on SD card via FatFS/SDMMC 4-bit DMA |

All signals (duty cycle U, terminal voltages Va/Vb, current, encoder ticks) are logged
simultaneously at 20 kHz and stored in a structured binary format with a magic number
header (`0xABCD1234`) for integrity checking.

---

## Electrical Model

The motor is modelled as a series R-L circuit with a back-EMF source:

```
V = R·I + L·dI/dt + Ke·ω
```

At steady state (dI/dt = 0):

```
V = R·I + Ke·ω
```

Motor terminal voltage is computed from the two measured terminal voltages:

```
V_motor = Vb - Va
```

---

## Mechanical Model

The mechanical side uses a Stribeck friction model:

```
J · dω/dt = Kt·I − B·ω − τc·sgn(ω) − (τs − τc)·exp(−(ω/ωs)²)·sgn(ω)
```

Where:
- `J` — rotor inertia (output shaft)
- `B` — viscous friction coefficient
- `τc` — Coulomb friction torque
- `τs` — static friction torque
- `ωs` — Stribeck velocity
- `Kt ≈ Ke` (valid for brushed DC motors)

---

## Identification Pipeline

Parameters are identified sequentially. Each step builds on the results of the previous one —
order matters.

```
Step 1 — R          (locked rotor, steady state)
    ↓
Step 2 — L          (locked rotor, transient fit)
    ↓
Step 3 — Ke         (free spinning, steady state)
    ↓
Step 4 — B/J, τc/J  (coastdown, idgrey fit)
    ↓
Step 5 — Full model (nlgreyest, all params simultaneously)
```

---

### Step 1 — Resistance R

**Experiment:** Motor shaft physically locked. Short voltage pulses (1.5 s period, ~10 s total).

**Method:** At steady state of each pulse, back-EMF is zero (no rotation), so:
```
R = V / I
```
Measurement window is 25–30 ms into each pulse — past the L/R electrical transient (~3 ms)
but before thermal drift sets in. First pulse excluded due to capacitor charge-up artifact.
R averaged over pulses k=2..6, across multiple experiment files.

**Result:** R = 1.438907 Ω

---

### Step 2 — Inductance L

**Experiment:** Same locked-rotor files as Step 1.

**Method:** Instead of steady state, fits the rising edge of the current transient:
```
I(t) = I_ss · (1 − exp(−t/τ))   →   L = τ · R
```
Filter cutoff raised to 3 kHz (vs 400 Hz for R) to preserve the fast transient shape.
A tail-trimming loop detects and removes drooping window ends before fitting, which would
otherwise corrupt the τ estimate by making it look larger than it is.

**Result:** L = 0.415 mH

---

### Step 3 — Back-EMF Constant Ke

**Experiment:** Motor spinning freely under constant voltage (no mechanical load), steady state.

**Method:** At steady state with dI/dt = 0:
```
Ke = (V − R·I) / ω
```
Identified directly in output shaft frame (Ke_out = Ke_motor · N).
Both rotation directions tested (EXP_94–100 clockwise, EXP_101–105 counter-clockwise)
as a consistency check. abs(ω) used so Ke is always positive.

**Result:** Ke = 0.133 V·rad/s (output shaft)

---

### Step 4 — Friction Parameters B/J and τc/J

**Experiment:** Two identical motors mechanically coupled on the same shaft. Motor 2 terminals
open — acts as pure inertia and friction load. Motor driven to steady state, then voltage cut.
Speed decays under friction only (coastdown).

**Method:** `idgrey` fits the coastdown ODE:
```
dω/dt = −(B/J)·ω − (τc/J)
```
A dummy constant input carries the Coulomb term. Results weighted by fit percentage across
experiment files. Parameters identified in motor shaft frame, then converted to output shaft
(B/J invariant under frame change; τc/J divided by N).

**Results:** B/J and τc/J in both motor and output shaft frames

---

### Step 5 — Full Nonlinear Grey-Box Model

**Experiment:** Motor under PRBS/step voltage excitation, free spinning (EXP_150–164).

**Method:** `nlgreyest` fits the complete nonlinear ODE system simultaneously:
```
dω/dt = (Kt/J)·I − (B/J)·ω − friction(ω) / J
dI/dt = (V − R·I − Ke·ω) / L
```
R, L, Ke, J fixed from Steps 1–3. Only friction parameters (tcJ, tsJ, ws) estimated here.
Input: motor voltage V. Outputs: speed ω and current I (two-output fit).
Decimated from 20 kHz → 1 kHz before estimation to keep runtime manageable.
Output weights set to [1, 20] to balance ω and I fit quality.

**Result:** Validated full parameter set

---

## Reference Frame Rules

All parameters are expressed in output shaft frame for the controller. Conversion:

| Parameter | Conversion |
|-----------|-----------|
| R, L | No conversion — purely electrical, gearbox is downstream |
| Ke | Ke_out = Ke_motor · N |
| B/J | Invariant — Nx² cancels in B_eff/J_eff |
| τc/J | (τc/J)_out = (τc/J)_motor / N |
| J | J_out = J_motor · N² |

---

## Final Parameter Set

| Parameter | Value | Unit |
|-----------|-------|------|
| R | 1.438907 | Ω |
| L | 0.415 | mH |
| Ke | 0.133 | V·rad/s (output shaft) |
| Kt | ≈ Ke | N·m/A |
| J | 1.263e-4 | kg·m² (output shaft) |
| N | 13.7335 | — |

---

## Signal Processing Notes

- **Current filter:** 2nd-order Butterworth at 150 Hz for grey-box estimation.
  Higher cutoff (400–3000 Hz) used for R/L identification to preserve transient shape.
- **Speed:** Differentiated encoder ticks, filtered at 5–15 Hz depending on experiment.
- **Voltage:** Vb − Va, filtered at 150 Hz for estimation. PWM switching noise at ~20 kHz
  is well above filter cutoffs and does not affect identification.
- **ADC trigger:** Center of PWM period — minimizes switching noise at the sample point.
- **Current noise:** Characterized separately (Noise Correlation Study) to design
  speed-dependent measurement noise R(ω) for the UKF.
