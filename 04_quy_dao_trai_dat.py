"""Ví dụ 4 (slide 9-11): quỹ đạo Trái Đất quanh Mặt Trời, bảo toàn năng lượng.

Đời sống: mô phỏng thiên văn / vệ tinh nhân tạo / động lực học phân tử đều là bài toán
m y'' = F(y) chạy rất lâu. Ở đây dùng số liệu thật (GM của Mặt Trời, khoảng cách và vận
tốc Trái Đất ở cận nhật) và so sánh RK4 với Velocity Verlet theo năng lượng riêng
E = v²/2 − GM/r (lý thuyết: không đổi).

Hai chế độ để thấy bức tranh KHÔNG đơn giản:
  1. Bước nhỏ (1 ngày), 100 năm : RK4 (bậc 4) chính xác hơn Verlet. Bậc cao thắng khi dùng bước đủ nhỏ.
  2. Bước lớn (10 ngày), 1000 năm: năng lượng của RK4 trôi ~3% và quỹ đạo co dần; Verlet dao động
     quanh giá trị đúng, không trôi. Đây mới là tình huống slide 9 nói tới.
"""
import numpy as np
from _common import save, plt
from ivp import integrate_rk4, integrate_verlet
from ivp.models import make_gravity_force, kepler_energy

GM_SUN = 1.32712440018e20          # m^3 / s^2
R_PERI = 1.47098e11                # m, khoảng cách cận nhật của Trái Đất
V_PERI = 30.29e3                   # m/s, vận tốc ở cận nhật
YEAR = 365.25636 * 86_400.0        # s

POS0 = np.array([R_PERI, 0.0])
VEL0 = np.array([0.0, V_PERI])
FORCE = make_gravity_force(GM_SUN)


def rhs(t, y):
    return np.concatenate([y[2:], FORCE(y[:2])])


def simulate(dt_days, years):
    k = dt_days * 86_400.0
    t, Yv, Vv = integrate_verlet(FORCE, POS0, VEL0, 0.0, years * YEAR, k)
    E_v = 0.5 * (Vv**2).sum(axis=1) - GM_SUN / np.linalg.norm(Yv, axis=1)
    _, Y = integrate_rk4(rhs, np.concatenate([POS0, VEL0]), 0.0, years * YEAR, k)
    E_r = 0.5 * (Y[:, 2:] ** 2).sum(axis=1) - GM_SUN / np.linalg.norm(Y[:, :2], axis=1)
    E0 = kepler_energy(POS0, VEL0, GM_SUN)
    return t / YEAR, E_v / E0 - 1, E_r / E0 - 1, Yv, Y[:, :2]


def main():
    results = {}
    for dt_days, years in [(1, 100), (10, 1000)]:
        t, dEv, dEr, Yv, Yr = simulate(dt_days, years)
        results[(dt_days, years)] = (t, dEv, dEr, Yv, Yr)
        print(f"\nBước {dt_days} ngày, {years} năm  ({len(t)-1} bước):")
        print(f"  Verlet: |ΔE/E0| lớn nhất = {np.abs(dEv).max():.2e}   (cuối kỳ {dEv[-1]:+.2e})")
        print(f"  RK4   : |ΔE/E0| lớn nhất = {np.abs(dEr).max():.2e}   (cuối kỳ {dEr[-1]:+.2e})")

    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    for ax, key in zip(axes, results):
        t, dEv, dEr, *_ = results[key]
        s = slice(None, None, max(1, len(t) // 4000))
        ax.plot(t[s], dEr[s], label="RK4")
        ax.plot(t[s], dEv[s], label="Verlet", alpha=0.8)
        ax.set_title(f"Bước {key[0]} ngày, {key[1]} năm"); ax.set_xlabel("năm"); ax.set_ylabel("ΔE / E0")
        ax.grid(alpha=0.3); ax.legend()
    save(fig, "quy_dao_trai_dat_nang_luong.png")

    t, dEv, dEr, Yv, Yr = results[(10, 1000)]
    fig, ax = plt.subplots(figsize=(5, 5))
    n = 400
    ax.plot(Yr[-n:, 0] / 1.496e11, Yr[-n:, 1] / 1.496e11, label="RK4 (cuối kỳ)")
    ax.plot(Yv[-n:, 0] / 1.496e11, Yv[-n:, 1] / 1.496e11, label="Verlet (cuối kỳ)")
    ax.plot(0, 0, "yo", ms=10)
    ax.set_aspect("equal"); ax.set_xlabel("AU"); ax.set_ylabel("AU"); ax.legend(); ax.grid(alpha=0.3)
    ax.set_title("Quỹ đạo sau 1000 năm, bước 10 ngày")
    save(fig, "quy_dao_trai_dat_hinh.png")


if __name__ == "__main__":
    main()
