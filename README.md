# Analog Feedback and Stability | LTspice

![Root locus and Bode plot of the RS-550 drive](images/motor_rs550.png)

## Overview

This repository collects three small LTspice experiments about feedback in analog circuits. In each one the same circuit is run with a parameter that moves it from a slow and stable response, through the best setting, to the edge of instability. The predictions come from the loop gain or the characteristic equation, and every one of them is compared with the simulation.

The first experiment is a photodiode transimpedance amplifier and the capacitor that keeps it from ringing. The second is a complementary push-pull stage, where negative feedback removes the crossover distortion that diodes only reduce. The third is a DC motor drive with IR compensation, which is positive feedback, and it is taken from an ideal model to an op-amp circuit with a potentiometer and then to a real RS-550 motor with a linear power stage.

## 1. Transimpedance amplifier

A photodiode behaves as a current source controlled by light. The op-amp holds its inverting input at virtual ground, so the photodiode always sees 0 V and all of its current flows through Rf. The output is Vout = Iph·Rf, which is 1 V for 1 µA with Rf = 1 MΩ.

![TIA schematic](images/schematics/tia_step.png)

The photodiode is modelled as a pulsed current source with a 1 nA dark current, a 100 MΩ shunt resistance and a 100 pF junction capacitance. The op-amp in `tia.lib` has a gain-bandwidth product of 1 MHz and a second pole at 2 MHz. Cj and Rf put a pole into the feedback path at 1.6 kHz, and together with the dominant pole of the op-amp this leaves almost no phase margin. A small capacitor Cf across Rf adds a zero that gives the margin back.

| Cf | Phase margin | Overshoot | Settling to 1 % | Gain peak | Bandwidth |
|---|---|---|---|---|---|
| none | 1° | 97 % | rings for the whole 1.5 ms window | +33 dB | 62 kHz |
| 1 pF | 15° | 65 % | 130 µs | +11 dB | 62 kHz |
| 2 pF | 29° | 43 % | 69 µs | +6 dB | 59 kHz |
| 4 pF | 52° | 16 % | 35 µs | +1 dB | 50 kHz |
| 10 pF | 79° | 0 % | 39 µs | 0 dB | 19 kHz |
| 33 pF | 82° | 0 % | 150 µs | 0 dB | 5 kHz |

![Step response, transimpedance gain and phase margin](images/tia_compensation.png)

The best value follows from Cf = √(Cj / (2π·Rf·GBW)), which gives 4 pF. Larger values are stable but limit the bandwidth to 1/(2π·Rf·Cf). With no light the output sits at exactly 1.000 mV, which is the dark current times Rf and sets the weakest signal the circuit can see.

## 2. Push-pull stage and crossover distortion

An NPN and a PNP emitter follower with their bases tied together form a complementary push-pull stage. Each transistor needs about 0.6 V between base and emitter before it conducts, so for small inputs both are off and the output stays at zero. The schematic runs three versions side by side with a 1 kHz, 4 V peak input and a 100 Ω load.

![Push-pull schematic](images/schematics/push_pull_crossover.png)

| Stage | THD | Output peak (input 4 V) |
|---|---|---|
| Class B, bases tied | 10.9 % | 3.06 V |
| Class AB, two diodes between the bases | 0.99 % | 3.82 V |
| Class B inside an op-amp loop | 0.008 % | 4.00 V |

![Output, transfer curve and harmonics](images/push_pull_crossover.png)

The diodes remove the flat dead zone in the transfer curve, and what remains comes from the exponential characteristic of the transistors. The op-amp does not remove the dead zone at all. When the output starts to lag behind the input, the op-amp output jumps by about 1.2 V and steps over the gap, so the distortion drops by roughly the loop gain.

## 3. DC motor with IR compensation

The speed of a DC motor drops under load because the armature current flows through the armature resistance.

```
w = (V - R·Ia) / ke
```

IR compensation measures the current and raises the drive voltage to V = V0 + K·Ia. With K = R the speed no longer depends on the load. The mechanical side is drawn as an electrical analog, with voltage for speed, current for torque, a capacitor for the inertia and a resistor for the friction, so the whole drive runs in LTspice.

### a) Ideal drive

`a_ideal_drive.asc` uses a 24 V motor with Ra = 1 Ω, La = 2 mH, ke = 0.05 V·s/rad and J = 100 µkg·m², and a drive that is limited to 0 to 48 V. A load torque of 0.2 N·m is applied at t = 1 s.

The characteristic equation of the loop is

```
La·J·s² + [(R - K)·J + La·B]·s + [(R - K)·B + ke·kt] = 0
```

and the middle coefficient changes sign at K = R + La·B/J = 1.0102 Ω. Above this value the damping is negative and the motor turns into an oscillator.

| K | Damping ratio | Speed change under load | Behaviour |
|---|---|---|---|
| 0 | 2.25 | −16.9 % | slow and overdamped |
| 0.5 Ω | 1.14 | −8.5 % | fast, no overshoot |
| 0.9 Ω | 0.25 | −1.8 % | small overshoot |
| 1.0 Ω | 0.02 | −0.2 % | rings for a long time |
| 1.05 Ω | −0.09 | 3400 to 5550 rpm | sustained oscillation at about 18 Hz |

![Speed, current and drive voltage of the ideal drive](images/motor_ideal_drive.png)

At K = 1.05 Ω the oscillation grows until the drive hits 0 V and 48 V, and these limits set its final amplitude. Before the load step the speed stays perfectly flat even at this setting. The simulation starts exactly at the equilibrium point and nothing disturbs it, so an unstable equilibrium can sit still until the first disturbance arrives.

### b) K set by a potentiometer

`b_pot_controlled.asc` builds K from op-amps. A 10 mΩ shunt measures the current, an inverting amplifier with a 10 kΩ linear pot as its feedback rheostat sets the gain, and a difference amplifier adds the speed reference. The power stage is an averaged chopper with a gain of 10.

```
K = 10 · Rs · Rpot / Rg = Rpot / 8200 Ω
```

Since the gain of an inverting amplifier is proportional to its feedback resistance, K is linear in the angle of the pot, from 0 to 1.22 Ω. The limit is reached at 83 % of its travel.

![Root locus and Bode plot of the pot-controlled drive](images/motor_pot_root_locus_bode.png)

The loop gain is L(s) = K·Y(s), where Y = Ia/V is the input admittance of the motor. Y has a resonant peak at 17.85 Hz, where the inductance and the inertia cancel and the motor looks like its resistance alone. The peak is 0.9899 S against 1/R = 0.9901 S, and its phase is 0°. In positive feedback the critical point is 0 dB at 0°, so the loop becomes unstable exactly when K exceeds R. The root locus shows the same thing, with the two poles crossing the imaginary axis at ±112 rad/s, and the LTspice AC analysis agrees with the model within 0.1 %.

### c) RS-550 motor and a linear power stage

![RS-550 drive schematic](images/schematics/c_rs550_real_parts.png)

The last version uses a Mabuchi RS-550PH-6427F, a 12 V motor used in cordless drills. Its parameters come from the datasheet.

| Datasheet value | Result |
|---|---|
| Stall at 12 V, 77 A and 4500 g·cm | Ra = 0.156 Ω, kt = 5.845 mN·m/A |
| No load at 12 V, 19300 rpm and 1.5 A | ke = 5.822 mV·s/rad, B = 4.34 µN·m·s |

The armature inductance (150 µH) and the rotor inertia (8 × 10⁻⁶ kg·m²) are not in the datasheet and are estimates. A second RS-550 on the same shaft works as a generator, and a 1 Ω resistor is connected to it at t = 0.5 s. This gives a load torque proportional to speed, T = ke²·ω/(Ra + RL). The power stage is an op-amp with a 2N2222 and 2N3055 Darlington inside its feedback loop, with a gain of 4. With K = Rpot/37500 Ω the stability limit is K = 0.166 Ω, at 62 % of the pot.

| Pot | K | No load | Loaded | Change |
|---|---|---|---|---|
| 0 | 0 | 9439 rpm | 8292 rpm | −12.2 % |
| 0.30 | 0.080 Ω | 9627 rpm | 8969 rpm | −6.8 % |
| 0.525 | 0.140 Ω | 9774 rpm | 9553 rpm | −2.3 % |
| 0.60 | 0.160 Ω | 9823 rpm | 9766 rpm | −0.6 % |
| 0.656 | 0.175 Ω | 9861 rpm | 9821 to 9985 rpm | oscillates |

The admittance peak is 6.02 S at 20.6 Hz in the model and 5.98 S in the LTspice AC analysis, against 1/(Ra + Rs) = 6.03 S, so the rule from part b holds with real values. The oscillation at K = 0.175 Ω stays small because the motor current hits a ceiling of about 8.2 A, which is set by the headroom of the power stage.

Two problems came up while designing this stage. With a 1 kΩ base resistor the op-amp saturated as soon as the load was applied. The current gain of the 2N3055 falls to 15 or 20 at a few amperes, and the Darlington did not get enough base current until the resistor was reduced to 220 Ω, which is still inside the output current of a TL072. The op-amp also cannot go above about 13 V, and the two base-emitter drops and the internal base resistance of the 2N3055 take another 4 V, so the motor could not get more than 8.1 V and the compensation had no effect. Lowering the speed reference to 6 V at no load gave the loop enough room. Under load the 2N3055 dissipates about 47 W, so a real build needs a large heatsink, or a PWM power stage for anything longer than short tests.

## Files

| File | Description | Schematic |
|---|---|---|
| `01_transimpedance_amplifier/tia_step.asc` | Step response for six values of Cf | [view](images/schematics/tia_step.png) |
| `01_transimpedance_amplifier/tia_ac.asc` | Transimpedance gain for the same values | |
| `01_transimpedance_amplifier/tia.lib` | Two-pole op-amp model (1 MHz, second pole at 2 MHz) | |
| `02_push_pull_crossover/push_pull_crossover.asc` | Class B, class AB and class B inside an op-amp loop | [view](images/schematics/push_pull_crossover.png) |
| `03_dc_motor_ir_compensation/a_ideal_drive.asc` | Ideal drive, K = 0 to 1.05 Ω | [view](images/schematics/a_ideal_drive.png) |
| `03_dc_motor_ir_compensation/b_pot_controlled.asc` | K set by a pot, with an op-amp current amplifier | [view](images/schematics/b_pot_controlled.png) |
| `03_dc_motor_ir_compensation/b_pot_controlled_ac.asc` | AC analysis of the motor admittance | |
| `03_dc_motor_ir_compensation/c_rs550_real_parts.asc` | RS-550 motor, generator load and 2N3055 power stage | [view](images/schematics/c_rs550_real_parts.png) |
| `03_dc_motor_ir_compensation/c_rs550_real_parts_ac.asc` | AC analysis of the RS-550 drive | |
| `oa.lib` (in folders 02 and 03) | Op-amp models (10 MHz, ±13 V output, optional 13 V/µs slew rate) | |
| `*_analysis.py` | Read the `.raw` files, print the results and draw the figures in `images/` | |

Each analysis script reads the `.raw` files from its own folder, so the schematics have to be run in LTspice first. The scripts need Python 3 with NumPy and Matplotlib.

## Related work

These experiments continue my [Oscillators, Function Generator and PLL](https://github.com/1337leets/Oscillators-Function-Generator-PLL-LTspice) series, where the same tools are used to design oscillators and phase-locked loops. A PI speed loop for a permanent magnet DC motor is in [PMDC-Motor-PI-Control-ngspice](https://github.com/1337leets/PMDC-Motor-PI-Control-ngspice).

## Status

All circuits have been simulated. The inductance and inertia of the RS-550 still have to be measured on a real motor before the drive is built.

## Tools

LTspice 26.0.1, Python 3 with NumPy and Matplotlib

## License

The schematics, scripts, documentation and my own models are released under the Apache License 2.0, which is given in `LICENSE`. The transistor and diode models belong to the LTspice library of Analog Devices.
