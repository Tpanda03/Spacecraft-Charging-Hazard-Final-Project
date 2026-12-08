"""Order-of-magnitude numbers behind the background section. Inputs are illustrative values,
not measured data, and no data files are read.

Run: python background_calcs.py
"""
import numpy as np

E = 1.602e-19     # C
EPS0 = 8.854e-12  # F/m


def obrien_mcpherron_const(V, Bz, hours=6.0, dt=0.1, dst0=0.0):
    """Dst* for a constant V (km/s) and Bz (nT, negative = southward) held for `hours`."""
    vbs = V * max(-Bz, 0.0) * 1e-3                     # mV/m
    q = -4.4 * (vbs - 0.49) if vbs > 0.49 else 0.0     # nT/h
    tau = 2.40 * np.exp(9.74 / (4.69 + vbs))           # h
    t = np.arange(0, hours + dt, dt)
    dst = np.empty_like(t)
    dst[0] = dst0
    for i in range(1, len(t)):
        dst[i] = dst[i - 1] + dt * (q - dst[i - 1] / tau)
    return vbs, q, tau, q * tau, dst[-1]


def debye_length(T_eV, n_m3):
    return np.sqrt(EPS0 * T_eV * E / (n_m3 * E ** 2))


def current_density(pfu):
    """A/m^2 onto a flat surface from an isotropic flux in pfu (cm^-2 s^-1 sr^-1), integrated over
    a hemisphere (factor pi). Assumes every electron is deposited, so this is an upper bound."""
    return np.pi * pfu * E * 1e4


print("== Dst* from sustained southward Bz ==")
for V, Bz, h in [(450, -5, 6), (600, -10, 6), (800, -20, 6), (800, -20, 3), (500, -15, 6)]:
    vbs, q, tau, eq, end = obrien_mcpherron_const(V, Bz, h)
    print(f"V={V} Bz={Bz} {h}h: VBs={vbs:.2f} mV/m Q={q:.1f} nT/h tau={tau:.2f} h "
          f"Dst*_eq={eq:.0f} nT Dst*({h}h)={end:.0f} nT")

print("\n== Debye length (surface charging) ==")
for T, n in [(1, 1e7), (1e3, 1e6), (1e4, 1e6), (1e4, 1e5)]:
    print(f"T={T:g} eV n={n:g} m^-3 -> lambda_D = {debye_length(T, n):.1f} m")

print("\n== Deep-dielectric charging ==")
DIELECTRICS = [("FR4", 1e12, 4.5), ("Kapton", 1e15, 3.4), ("Teflon", 1e16, 2.1)]  # textbook rho (ohm m), eps_r
for pfu in [1e3, 1e4, 1e5]:
    J = current_density(pfu)
    print(f"j(>2MeV)={pfu:g} pfu -> J = {J:.2e} A/m^2 = {J * 1e-4 * 1e12:.2e} pA/cm^2")
    for name, rho, er in DIELECTRICS:
        tau = EPS0 * er * rho
        E_eq = J * rho
        print(f"   {name}: rho={rho:g} ohm m  tau_relax={tau / 3600:.2f} h  E_eq=J*rho={E_eq:.2e} V/m"
              f"  ({E_eq / 1e7 * 100:.3g}% of 1e7 V/m)")

print("   pfu needed for E=1e7 V/m (upper bound, full deposition):")
for name, rho, _ in DIELECTRICS:
    J = 1e7 / rho
    print(f"   {name}: J={J:.2e} A/m^2 -> {J / (np.pi * E * 1e4):.2e} pfu")

# a perfect insulator charges without leakage: t = eps0 * eps_r * E_breakdown / J
J = current_density(1e4)
print(f"   perfect insulator, 1e4 pfu: time to 1e7 V/m = {EPS0 * 3 * 1e7 / J / 3600:.1f} h")

print("\n== Timing ==")
AU, L1 = 1.496e8, 1.5e6  # km
for V in [350, 450, 600, 800]:
    print(f"V={V}: Sun-L1 ~{(AU - L1) / V / 86400:.2f} d, L1->Earth ~{L1 / V / 60:.0f} min")
print("Synodic rotation (recurrence) ~27.27 d; sidereal 25.38 d")
