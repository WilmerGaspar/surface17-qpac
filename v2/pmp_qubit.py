"""Pontryagin's maximum principle, minimum-time case, applied to one qubit.

Equations used (Pontryagin et al., Section 2, Eqs. 13-17):
    H(psi, x, u) = (psi, f(x, u))
    dpsi_i/dt    = - sum_j psi_j  d f^j(x, u) / d x^i          (15)
    H(psi(t), x(t), u(t)) = M(psi(t), x(t)) = const >= 0        (16)-(17)

The qubit:
    x  = Bloch vector (a point on the sphere S^2 in 3-D)
    u  = control field (rotation rate), with |u| <= Omega
    f(x, u) = u x x            (the state turns around the axis u)

Then
    H      = psi . (u x x) = u . (x x psi)
    dpsi/dt = u x psi                      (from Eq. 15)
    u*     = Omega (x x psi) / |x x psi|   (the u that maximizes H)
and one can show d/dt (x x psi) = 0 along the optimal path, so the rotation
axis never changes: the fastest way between two states is one rotation about a
fixed axis at full strength, a great circle (geodesic) on the Bloch sphere,
taking time = angle / Omega.

The gate itself (not just the state) is an SU(2) matrix, which is a unit
quaternion q = (q0, q1, q2, q3) with q0^2 + q1^2 + q2^2 + q3^2 = 1: a point on
the 3-sphere S^3 in 4-D. The optimal path is a great circle of S^3 too.

This script checks all of that numerically and draws the result.
"""
import sys
import numpy as np

OMEGA = 1.0  # maximum rotation rate (time unit = 1/Omega)


def f(x, u):
    return np.cross(u, x)


def H(psi, x, u):
    return psi @ f(x, u)


def costate_rhs(psi, x, u, h=1e-6):
    """Eq. (15) evaluated literally with finite differences of f."""
    out = np.zeros(3)
    for i in range(3):
        dx = np.zeros(3)
        dx[i] = h
        df_dxi = (f(x + dx, u) - f(x - dx, u)) / (2 * h)  # column: d f^j / d x^i
        out[i] = -psi @ df_dxi
    return out


def u_star(x, psi):
    w = np.cross(x, psi)
    n = np.linalg.norm(w)
    return OMEGA * w / n if n > 0 else np.zeros(3)


def integrate_pmp(x0, psi0, T, steps=4000):
    dt = T / steps
    x, psi = x0.copy(), psi0.copy()
    xs, Hs, axes = [x.copy()], [], []
    for _ in range(steps):
        def rhs(state):
            xx, pp = state[:3], state[3:]
            uu = u_star(xx, pp)
            return np.concatenate([f(xx, uu), costate_rhs(pp, xx, uu)])
        s = np.concatenate([x, psi])
        k1 = rhs(s); k2 = rhs(s + dt / 2 * k1); k3 = rhs(s + dt / 2 * k2); k4 = rhs(s + dt * k3)
        s = s + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        x, psi = s[:3], s[3:]
        u = u_star(x, psi)
        Hs.append(H(psi, x, u))
        axes.append(u / OMEGA)
        xs.append(x.copy())
    return np.array(xs), np.array(Hs), np.array(axes)


def rot(axis, ang, v):
    axis = axis / np.linalg.norm(axis)
    return (v * np.cos(ang) + np.cross(axis, v) * np.sin(ang)
            + axis * (axis @ v) * (1 - np.cos(ang)))


def quaternion_path(axis, T, steps=200):
    """Unit quaternion of U(t) = exp(-i Omega t n.sigma / 2)."""
    n = axis / np.linalg.norm(axis)
    t = np.linspace(0, T, steps)
    return np.column_stack([np.cos(OMEGA * t / 2), *(-np.sin(OMEGA * t / 2) * n[k] for k in range(3))])


def main(out_png=None):
    x0 = np.array([0.0, 0.0, 1.0])                       # |0>
    xT = np.array([np.sin(2.0) * np.cos(0.6),            # some target state
                   np.sin(2.0) * np.sin(0.6), np.cos(2.0)])
    angle = np.arccos(np.clip(x0 @ xT, -1, 1))
    n = np.cross(x0, xT); n /= np.linalg.norm(n)
    psi0 = np.cross(n, x0)                               # gives u*(0) = Omega n
    T_opt = angle / OMEGA

    xs, Hs, axes = integrate_pmp(x0, psi0, T_opt)
    print(f"target angle            : {angle:.4f} rad -> minimum time {T_opt:.4f} / Omega")
    print(f"end-point error         : {np.linalg.norm(xs[-1] - xT):.2e}")
    print(f"H(t): min {Hs.min():.6f}  max {Hs.max():.6f}  (constant and >= 0: Eq. 16-17)")
    print(f"rotation axis drift     : {np.max(np.linalg.norm(axes - axes[0], axis=1)):.2e}")
    # check Eq. (15) equals the closed form u x psi
    u = u_star(x0, psi0)
    print(f"Eq.15 vs u x psi        : {np.linalg.norm(costate_rhs(psi0, x0, u) - np.cross(u, psi0)):.2e}")

    # a common two-pulse route: rotate about x, then about z (Euler style)
    th = angle                                           # polar part: x0 -> (0, sin th, cos th)
    ph = 0.6 - np.pi / 2                                 # azimuthal part: turn to the target's azimuth
    end = rot(np.array([0, 0, 1.0]), ph, rot(np.array([1.0, 0, 0]), -th, x0))
    assert np.linalg.norm(end - xT) < 1e-9, "two-pulse route misses the target"
    T_two = (abs(th) + abs(ph)) / OMEGA
    print(f"two-pulse route (x then z) time: {T_two:.4f} / Omega  -> optimal is {T_two / T_opt:.2f}x faster")

    q = quaternion_path(n, T_opt)
    print(f"quaternion |q| range    : {np.abs(np.linalg.norm(q, axis=1) - 1).max():.1e} from 1 (stays on S^3)")
    sv = np.linalg.svd(q, compute_uv=False)
    print(f"quaternion path rank    : singular values {np.round(sv, 6)} -> lies in a 2-D plane = great circle of S^3")

    if out_png:
        draw(out_png, xs, x0, xT, th, ph, Hs, T_opt, T_two)


def draw(path, xs, x0, xT, th, ph, Hs, T_opt, T_two):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    BLUE, ORANGE, INK, MUTED, GRID = "#257de0", "#f47230", "#1f2328", "#5a606b", "#d5d9df"
    fig = plt.figure(figsize=(11, 5.0), dpi=200)

    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1])
    ax = fig.add_subplot(gs[0], projection="3d")
    uu, vv = np.mgrid[0:2 * np.pi:60j, 0:np.pi:30j]
    ax.plot_wireframe(np.cos(uu) * np.sin(vv), np.sin(uu) * np.sin(vv), np.cos(vv),
                      color=GRID, lw=0.4, alpha=0.6)
    # two-pulse route
    seg1 = np.array([rot(np.array([1.0, 0, 0]), -a, x0) for a in np.linspace(0, th, 100)])
    mid = seg1[-1]
    seg2 = np.array([rot(np.array([0, 0, 1.0]), a, mid) for a in np.linspace(0, ph, 100)])  # ph may be negative
    two = np.vstack([seg1, seg2])
    ax.plot(*two.T, color=ORANGE, lw=2, ls=(0, (4, 2)))
    ax.plot(*xs.T, color=BLUE, lw=2.6)
    ax.scatter(*x0, s=60, color=INK, depthshade=False)
    ax.scatter(*xT, s=60, color=INK, depthshade=False)
    ax.text(*(x0 * 1.15), "start |0>", color=INK, fontsize=9)
    ax.text(*(xT * 1.25 + np.array([0, 0, -0.12])), "target", color=INK, fontsize=9, ha="right")
    from matplotlib.lines import Line2D
    ax.legend(handles=[
        Line2D([], [], color=BLUE, lw=2.6, label=f"PMP: one fixed axis, {T_opt:.2f}/Omega"),
        Line2D([], [], color=ORANGE, lw=2, ls=(0, (4, 2)), label=f"two pulses (x, then z), {T_two:.2f}/Omega")],
        loc="lower center", bbox_to_anchor=(0.5, -0.02), frameon=False, fontsize=9)
    ax.set_box_aspect((1, 1, 1)); ax.set_axis_off()
    ax.view_init(elev=18, azim=115)
    ax.set_title("Fastest route on the Bloch sphere", fontsize=11, color=INK)

    ax2 = fig.add_subplot(gs[1])
    t = np.linspace(0, T_opt, len(Hs))
    ax2.plot(t, Hs, color=BLUE, lw=2)
    ax2.set_ylim(0, 1.2)
    ax2.set_xlabel("time (1/Omega)", color=MUTED)
    ax2.set_ylabel("H(psi(t), x(t), u(t))", color=MUTED)
    ax2.text(t[len(t) // 2], Hs[0] + 0.06, f"H = M = {Hs[0]:.3f} = const >= 0  (Eq. 16-17)",
             ha="center", color=INK, fontsize=9)
    for s in ("top", "right"):
        ax2.spines[s].set_visible(False)
    ax2.spines["left"].set_color(GRID); ax2.spines["bottom"].set_color(GRID)
    ax2.tick_params(colors=MUTED)
    ax2.grid(axis="y", color=GRID, lw=0.6)
    ax2.set_title("Along the optimal path the Hamiltonian stays constant", fontsize=11, color=INK)
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight", facecolor="white")
    print("saved", path)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
