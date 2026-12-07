"""Ví dụ 2 (slide 5-12): con lắc đơn, RK4 so với Velocity Verlet, k = 0.5, t đến 10 000.

Tái hiện các con số trong slide:
  - RK4: biên độ gần t = 10 000 chỉ còn ~0.11 rad; năng lượng H tụt từ 0.2929 xuống ~0.006
  - Verlet: biên độ vẫn 0.785 rad; H luôn trong [0.275; 0.293]
  - Verlet bị lệch pha: chu kỳ ~6.47 so với chính xác ~6.53
"""
from _common import save, plt
import numpy as np
from scipy.special import ellipk
from ivp import integrate_rk4, integrate_verlet
from ivp.models import make_pendulum_rhs, make_pendulum_force, pendulum_hamiltonian

ALPHA, THETA0, K, T_END = 1.0, np.pi / 4, 0.5, 10_000


def mean_period(t, theta):
    """Chu kỳ trung bình, đo bằng các lần θ đi qua 0 theo chiều giảm (nội suy tuyến tính)."""
    i = np.where((theta[:-1] > 0) & (theta[1:] <= 0))[0]
    tc = t[i] + (t[1] - t[0]) * theta[i] / (theta[i] - theta[i + 1])
    return np.diff(tc).mean()


def main():
    t, Y = integrate_rk4(make_pendulum_rhs(ALPHA), np.array([THETA0, 0.0]), 0, T_END, K)
    th_rk, v_rk = Y[:, 0], Y[:, 1]
    _, Yv, Vv = integrate_verlet(make_pendulum_force(ALPHA), [THETA0], [0.0], 0, T_END, K)
    th_v, v_v = Yv[:, 0], Vv[:, 0]

    H_rk = pendulum_hamiltonian(th_rk, v_rk)
    H_v = pendulum_hamiltonian(th_v, v_v)
    H_exact = 1 - np.cos(THETA0)
    T_exact = 4 * ellipk(np.sin(THETA0 / 2) ** 2) / np.sqrt(ALPHA)

    last = slice(-int(40 / K), None)  # ~40 đơn vị thời gian cuối
    t_last = t[last]
    print(f"H chính xác               = {H_exact:.4f}")
    print(f"RK4     biên độ cuối      = {np.abs(th_rk[last]).max():.3f} rad,  H: {H_rk[0]:.4f} -> {H_rk[-1]:.4f}")
    print(f"Verlet  biên độ cuối      = {np.abs(th_v[last]).max():.3f} rad,  H trong [{H_v.min():.3f}; {H_v.max():.3f}]")
    print(f"Chu kỳ chính xác          = {T_exact:.3f}")
    print(f"Chu kỳ Verlet (k = {K})    = {mean_period(t, th_v):.3f}   (sai {100*(mean_period(t, th_v)/T_exact-1):.2f}% mỗi chu kỳ)")

    # --- Hình 1: góc lệch (giống Hình 7.10 và 7.11)
    fig, ax = plt.subplots(1, 3, figsize=(15, 3.8))
    ax[0].plot(t[: int(40 / K)], th_rk[: int(40 / K)], ".-", ms=3, label="RK4")
    ax[0].plot(t[: int(40 / K)], th_v[: int(40 / K)], ".-", ms=3, label="Verlet")
    ax[0].set_title("Đầu: t ∈ [0, 40]")
    ax[1].plot(t_last, th_rk[last], ".-", ms=3, color="tab:blue")
    ax[1].set_title("RK4 gần t = 10 000 (tắt dần)")
    ax[2].plot(t_last, th_v[last], ".-", ms=3, color="tab:orange")
    ax[2].set_title("Verlet gần t = 10 000 (giữ biên độ)")
    for a in ax:
        a.set_xlabel("t"); a.set_ylabel("θ (rad)"); a.grid(alpha=0.3)
    ax[0].legend()
    save(fig, "con_lac_goc_lech.png")

    # --- Hình 2: năng lượng (giống Hình 7.12)
    fig, ax = plt.subplots(figsize=(7, 4))
    sub = slice(None, None, 20)
    ax.plot(t[sub], H_rk[sub], "--", label="RK4")
    ax.plot(t[sub], H_v[sub], color="tab:red", alpha=0.6, label="Velocity Verlet")
    ax.axhline(H_exact, color="k", ls=":", label=f"H chính xác = {H_exact:.4f}")
    ax.set_xlabel("t"); ax.set_ylabel("H"); ax.set_title("Năng lượng con lắc"); ax.legend(); ax.grid(alpha=0.3)
    save(fig, "con_lac_nang_luong.png")


if __name__ == "__main__":
    main()
