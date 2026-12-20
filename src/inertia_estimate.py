"""Rough inertia tensor of Spektr-R from its mass budget, and the wobble period it predicts.

Published: launch mass 3,660 kg = payload 2,500 kg (10-m reflector, focal container, instrument containers) + Navigator
bus 1,160 kg.  The split inside the payload and every position are ASSUMED (no published mass properties were found);
the ranges below scan the two least certain numbers.  Axes: X dish boresight, Y solar-wing axis, origin at the dish vertex.

For a body turning about a principal axis with small wobble, the wobble (polhode) period seen in the light curve is
P2 = P1 / sqrt((I3 - I1)(I3 - I2) / (I1 I2)), with I3 the moment about the turning axis.
"""
import itertools
import numpy as np

P1, P2_OBS = 107.804, 718.5


def tensor(m_refl=1400.0, m_focal=300.0, x_focal=4.65, m_inst=650.0, x_inst=-1.0, m_bus=1080.0, x_bus=-2.6, m_wing=40.0, y_wing=3.4):
    parts = []          # mass, position, own inertia (diag, about its centre)
    R = 5.0
    parts.append((m_refl, (0.74, 0, 0), (0.5 * m_refl * R**2, 0.25 * m_refl * R**2, 0.25 * m_refl * R**2)))      # uniform disc
    parts.append((m_focal, (x_focal, 0, 0), (0.5 * m_focal * 0.65**2,) + (m_focal * (0.65**2 / 4 + 1.3**2 / 12),) * 2))
    parts.append((m_inst, (x_inst, 0, 0), (0.5 * m_inst * 1.0**2,) + (m_inst * (1.0**2 / 4 + 1.2**2 / 12),) * 2))
    parts.append((m_bus, (x_bus, 0, 0), (0.5 * m_bus * 1.25**2,) + (m_bus * (1.25**2 / 4 + 2.0**2 / 12),) * 2))
    for sy in (1, -1):
        parts.append((m_wing, (-2.2, sy * y_wing, 0), (m_wing * 3.6**2 / 12, m_wing * 1.7**2 / 12, m_wing * 3.6**2 / 12)))
    M = sum(p[0] for p in parts)
    c = sum(p[0] * np.array(p[1]) for p in parts) / M
    I = np.zeros((3, 3))
    for m, r, d in parts:
        r = np.array(r) - c
        I += np.diag(d) + m * ((r @ r) * np.eye(3) - np.outer(r, r))
    return M, c, I


def wobble(I):
    """Wobble period for a turn about the axis of largest and of smallest moment (s)."""
    Ix, Iy, Iz = np.diag(I)
    out = {}
    for name, (a, b, c3) in (("about Z (largest)", (Ix, Iy, Iz)), ("about Y", (Ix, Iz, Iy)), ("about X (dish axis)", (Iy, Iz, Ix))):
        k = (c3 - a) * (c3 - b) / (a * b)
        out[name] = P1 / np.sqrt(k) if k > 0 else np.nan          # nan: the middle axis, no steady turn
    return out


if __name__ == "__main__":
    M, c, I = tensor()
    print(f"mass {M:.0f} kg, centre of mass x = {c[0]:+.2f} m from the dish vertex")
    print("moments about X (dish axis), Y (wing axis), Z: %.0f, %.0f, %.0f kg m^2" % tuple(np.diag(I)))
    print("ratios Ix/Iz %.3f  Iy/Iz %.3f" % (I[0, 0] / I[2, 2], I[1, 1] / I[2, 2]))
    for k, v in wobble(I).items():
        print(f"  turn {k:22s}: wobble period {v:7.0f} s" if np.isfinite(v) else f"  turn {k:22s}: middle axis, unstable")
    print(f"observed: P2 = {P2_OBS} s, P2/P1 = {P2_OBS / P1:.2f}")
    print("\nscan of the reflector mass and the focal-container mass (kg): wobble period for a turn about Z, and which axis is largest")
    for mr, mf in itertools.product((1100, 1400, 1700), (200, 300, 400)):
        M, c, I = tensor(m_refl=mr, m_focal=mf, m_inst=2500 - mr - mf - 150)
        d = np.diag(I); w = wobble(I)
        print(f"  reflector {mr}, focal {mf}: Ix {d[0]:6.0f} Iy {d[1]:6.0f} Iz {d[2]:6.0f}  largest {'XYZ'[int(np.argmax(d))]}  "
              f"P2(about Z) {w['about Z (largest)']:6.0f} s  P2(about X) {w['about X (dish axis)']:6.0f} s")
