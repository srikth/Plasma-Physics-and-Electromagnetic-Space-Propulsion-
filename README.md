# Plasma Physics and Electromagnetic Space Propulsion

A compact Python study linking basic plasma physics to electric spacecraft propulsion: plasma parameters, charged-particle motion in crossed fields, and the performance of an argon magnetoplasmadynamic (MPD) thruster.

![Proton trajectory, MPD thrust and specific impulse](794bb4d7-197a-46b7-b8b7-843a048dabf8.png)

## What it does

- **Plasma parameters:** Debye length, plasma frequency, electron gyrofrequency and number of particles in a Debye sphere.
- **Particle motion:** a Boris pusher tracks a proton starting at rest in crossed E and B fields, and checks the E×B drift against theory.
- **MPD thruster:** electromagnetic thrust from the Maecker relation, with exhaust velocity, specific impulse and jet power.
- **Onset estimate:** the current at which exhaust velocity reaches Alfvén's critical ionisation velocity for argon.

The thrust model is

$$T = \frac{\mu_0 I^2}{4\pi}\left(\ln\frac{r_a}{r_c} + \frac{3}{4}\right)$$

where $I$ is the discharge current, and $r_a$ and $r_c$ are the anode and cathode radii.

## Run it

```bash
pip install numpy matplotlib
python main.py
```

The script prints the results, saves `plasma_propulsion_results.png` and opens the plot.

## Inputs

| Parameter | Value |
|---|---|
| Electron density | 1×10¹⁹ m⁻³ |
| Electron temperature | 3 eV |
| Magnetic field | 0.1 T |
| Electric field (drift test) | 1000 V/m |
| Argon mass flow rate | 2 g/s |
| Anode / cathode radius | 50 mm / 10 mm |
| Discharge current | 1 to 12 kA |

## Results

| Quantity | Value |
|---|---|
| Debye length | 4.07 µm |
| Plasma frequency | 28.4 GHz |
| Electron gyrofrequency | 2.80 GHz |
| Particles in Debye sphere | 2.83×10³ |
| E×B drift (simulated / theory) | 10000.8 / 10000.0 m/s |
| Thrust at 8 kA | 15.10 N |
| Exhaust velocity at 8 kA | 7.55 km/s |
| Specific impulse at 8 kA | 770 s |
| Jet power at 8 kA | 57.0 kW |
| Critical velocity, argon | 8.73 km/s, reached at 8.60 kA |

## Limitations

- Electromagnetic thrust only; electrothermal thrust is neglected, which matters most at low current.
- Jet power is not electrical input power, so thruster efficiency is not estimated.
- The critical velocity is a rough guide to onset, not a prediction. Results above it should be treated with caution.
- The particle simulation uses uniform fields and one particle, with no collisions or self-consistent effects.
