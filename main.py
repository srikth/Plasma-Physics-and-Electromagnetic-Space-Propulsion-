
import numpy as np
import matplotlib.pyplot as plt

# Physical constants (SI)
E_CH = 1.602176634e-19
M_E = 9.1093837e-31
M_P = 1.67262192e-27
EPS0 = 8.8541878e-12
MU0 = 4e-7 * np.pi
G0 = 9.80665
M_AR = 39.948 * 1.66053907e-27   # argon ion mass, kg
ION_EV_AR = 15.76                # argon first ionisation energy, eV


def plasma_parameters(n_e, t_e_ev, b):
    """n_e in m^-3, electron temperature in eV, B in tesla."""
    debye = np.sqrt(EPS0 * t_e_ev / (n_e * E_CH))
    return {
        "Debye length (m)": debye,
        "Plasma frequency (Hz)": np.sqrt(n_e * E_CH**2 / (EPS0 * M_E)) / (2 * np.pi),
        "Electron gyrofrequency (Hz)": E_CH * b / (2 * np.pi * M_E),
        "Particles in Debye sphere": n_e * 4 / 3 * np.pi * debye**3,
    }


def boris(q, m, e_field, b_field, v0, dt, steps):
    """Push one charged particle through uniform E and B fields."""
    x = np.zeros((steps + 1, 3))
    v = np.array(v0, dtype=float)
    t = q * b_field * dt / (2 * m)
    s = 2 * t / (1 + t @ t)
    half_kick = q * e_field * dt / (2 * m)
    for i in range(steps):
        v_minus = v + half_kick
        v_prime = v_minus + np.cross(v_minus, t)
        v = v_minus + np.cross(v_prime, s) + half_kick
        x[i + 1] = x[i] + v * dt
    return x


def mpd_thruster(current, mdot, r_anode, r_cathode):
    """Electromagnetic thrust only: T = (mu0 I^2 / 4 pi)(ln(ra/rc) + 3/4)."""
    thrust = MU0 * current**2 / (4 * np.pi) * (np.log(r_anode / r_cathode) + 0.75)
    u_e = thrust / mdot
    return thrust, u_e, u_e / G0, thrust**2 / (2 * mdot)


def main():
    print("--- Plasma parameters (n=1e19 m^-3, Te=3 eV, B=0.1 T) ---")
    for name, value in plasma_parameters(1e19, 3.0, 0.1).items():
        print(f"{name:30s} {value:.3e}")

    # Crossed fields: proton starting at rest
    e_field = np.array([0.0, 1000.0, 0.0])
    b_field = np.array([0.0, 0.0, 0.1])
    period = 2 * np.pi * M_P / (E_CH * 0.1)
    dt, steps = period / 200, 1000          # 5 gyroperiods
    path = boris(E_CH, M_P, e_field, b_field, [0, 0, 0], dt, steps)
    drift_num = path[-1, 0] / (dt * steps)
    drift_th = np.cross(e_field, b_field)[0] / (b_field @ b_field)
    print(f"\nE x B drift: simulated {drift_num:.1f} m/s, theory {drift_th:.1f} m/s")

    # MPD thruster on argon
    mdot, ra, rc = 2e-3, 0.05, 0.01          # kg/s, m, m
    current = np.linspace(1e3, 12e3, 200)    # A
    thrust, u_e, isp, p_jet = mpd_thruster(current, mdot, ra, rc)
    t8, u8, isp8, p8 = mpd_thruster(8e3, mdot, ra, rc)
    print(f"\nMPD at 8 kA: thrust {t8:.2f} N, exhaust {u8/1e3:.2f} km/s, "
          f"Isp {isp8:.0f} s, jet power {p8/1e3:.1f} kW")

    # Alfven critical ionisation velocity: a rough guide to where onset appears
    v_ci = np.sqrt(2 * E_CH * ION_EV_AR / M_AR)
    b = mpd_thruster(1.0, mdot, ra, rc)[0]
    i_ci = np.sqrt(mdot * v_ci / b)
    print(f"Critical velocity {v_ci/1e3:.2f} km/s, reached at {i_ci/1e3:.2f} kA")

    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    ax[0].plot(path[:, 0] * 1e3, path[:, 1] * 1e3)
    ax[0].set(title="Proton in crossed E and B", xlabel="x (mm)", ylabel="y (mm)")
    ax[1].plot(current / 1e3, thrust)
    ax[1].set(title="MPD thrust", xlabel="Current (kA)", ylabel="Thrust (N)")
    ax[2].plot(current / 1e3, isp)
    ax[2].axvline(i_ci / 1e3, ls="--", color="red", label="critical velocity")
    ax[2].set(title="Specific impulse", xlabel="Current (kA)", ylabel="Isp (s)")
    ax[2].legend()
    fig.tight_layout()
    fig.savefig("plasma_propulsion_results.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main()
