"""Background calculations for the MMAE 552 project.
Inputs here are illustrative values, not measured data.
Run: python background_calcs.py"""
import numpy as np

# ---------- 1. Burton / O'Brien-McPherron (2000) Dst* budget ----------
def omcpherron(V, Bz, hours=6.0, dt=0.1, dst0=0.0):
    """V km/s, Bz nT (negative = southward). Constant driving for `hours`."""
    VBs = V * max(-Bz, 0.0) * 1e-3           # mV/m
    Q = -4.4 * (VBs - 0.49) if VBs > 0.49 else 0.0   # nT/hr
    tau = 2.40 * np.exp(9.74 / (4.69 + VBs))          # hr
    t = np.arange(0, hours + dt, dt)
    dst = np.empty_like(t); dst[0] = dst0
    for i in range(1, len(t)):
        dst[i] = dst[i-1] + dt * (Q - dst[i-1] / tau)
    return VBs, Q, tau, Q * tau, dst[-1]

print("== Dst* from sustained southward Bz ==")
for V, Bz, h in [(450, -5, 6), (600, -10, 6), (800, -20, 6), (800, -20, 3), (500, -15, 6)]:
    VBs, Q, tau, eq, end = omcpherron(V, Bz, h)
    print(f"V={V} Bz={Bz} {h}h: VBs={VBs:.2f} mV/m Q={Q:.1f} nT/h tau={tau:.2f} h "
          f"Dst*_eq={eq:.0f} nT Dst*({h}h)={end:.0f} nT")

# ---------- 2. Surface charging: Debye length at GEO ----------
print("\n== Debye length ==")
def debye(T_eV, n_m3):
    return np.sqrt(8.854e-12 * T_eV * 1.602e-19 / (n_m3 * (1.602e-19)**2))
for T, n in [(1, 1e7), (1e3, 1e6), (1e4, 1e6), (1e4, 1e5)]:
    print(f"T={T:g} eV n={n:g} m^-3 -> lambda_D = {debye(T, n):.1f} m")

# ---------- 3. Deep-dielectric charging ----------
print("\n== Deep-dielectric charging ==")
e = 1.602e-19
def J_from_pfu(pfu):
    """pfu = cm^-2 s^-1 sr^-1. Isotropic over a hemisphere onto a flat surface: flux = pi * j.
    Returns A/m^2, assuming ALL such electrons are deposited (upper bound)."""
    return np.pi * pfu * e * 1e4
eps0 = 8.854e-12
for pfu in [1e3, 1e4, 1e5]:
    J = J_from_pfu(pfu)
    print(f"j(>2MeV)={pfu:g} pfu -> J = {J:.2e} A/m^2 = {J*1e-4*1e12:.2e} pA/cm^2")
    for name, rho, er in [("FR4", 1e12, 4.5), ("Kapton", 1e15, 3.4), ("Teflon", 1e16, 2.1)]:
        tau = eps0 * er * rho
        E_eq = J * rho
        print(f"   {name}: rho={rho:g} ohm m  tau_relax={tau/3600:.2f} h  E_eq=J*rho={E_eq:.2e} V/m"
              f"  ({E_eq/1e7*100:.3g}% of 1e7 V/m)")
# Flux required to reach 1e7 V/m for each dielectric
print("   pfu needed for E=1e7 V/m (upper bound, full deposition):")
for name, rho in [("FR4", 1e12), ("Kapton", 1e15), ("Teflon", 1e16)]:
    J = 1e7 / rho
    print(f"   {name}: J={J:.2e} A/m^2 -> {J/(np.pi*e*1e4):.2e} pfu")
# charge build-up time for a perfect insulator: t = eps0 er * Ebd / J
J = J_from_pfu(1e4)
print(f"   perfect insulator, 1e4 pfu: time to 1e7 V/m = {eps0*3*1e7/J/3600:.1f} h")

# ---------- 4. LEO drag ----------
print("\n== LEO drag ==")
mu = 3.986004418e14; Re = 6.378137e6
def drag(alt_km, rho, CdAm):
    a = Re + alt_km * 1e3
    v = np.sqrt(mu / a)
    acc = 0.5 * rho * v**2 * CdAm
    dadt = -CdAm * rho * np.sqrt(mu * a)       # m/s (circular orbit)
    return v, acc, dadt * 86400 / 1e3          # km/day
CdAm = 2.2 * 0.03   # Cd=2.2, A/m = 0.03 m^2/kg (assumed Starlink-like)
for alt, rho in [(400, 3e-12), (400, 9e-12), (210, 5e-10)]:
    v, acc, dd = drag(alt, rho, CdAm)
    print(f"alt={alt} km rho={rho:g} kg/m^3 v={v/1e3:.2f} km/s a_drag={acc:.2e} m/s^2 decay={dd:.2f} km/day")

# ---------- 5. Transit / recurrence timing ----------
print("\n== Timing ==")
AU = 1.496e8; L1 = 1.5e6
for V in [350, 450, 600, 800]:
    print(f"V={V}: Sun-L1 ~{(AU-L1)/V/86400:.2f} d, L1->Earth ~{L1/V/60:.0f} min")
print(f"Synodic rotation (recurrence) ~27.27 d; sidereal 25.38 d")
