"""Ví dụ 3 (slide 12): sai số PHA của Velocity Verlet, qua bài toán đồng hồ quả lắc.

Đời sống: đồng hồ quả lắc "giây" (seconds pendulum) có chu kỳ ~2 s, nghĩa là mỗi nửa
chu kỳ (1 giây) kim nhích một nấc. Chiều dài thanh lắc ~0.994 m, g = 9.80665 m/s^2.
Nếu bộ mô phỏng có chu kỳ lệch 0.01% thì sau một ngày đồng hồ ảo chạy sai bao nhiêu giây?

Ta đo chu kỳ số trên ~500 s rồi ngoại suy ra độ lệch trong 24 h, và so với chu kỳ
chính xác tính bằng tích phân elliptic.
"""
import numpy as np
from scipy.special import ellipk
from _common import save, plt
from ivp import integrate_rk4, integrate_verlet
from ivp.models import make_pendulum_rhs, make_pendulum_force

G, L = 9.80665, 0.9944
ALPHA = G / L
DAY = 86_400.0


def exact_period(theta0):
    return 4 * ellipk(np.sin(theta0 / 2) ** 2) / np.sqrt(ALPHA)


def mean_period(t, theta):
    i = np.where((theta[:-1] > 0) & (theta[1:] <= 0))[0]
    tc = t[i] + (t[1] - t[0]) * theta[i] / (theta[i] - theta[i + 1])
    return np.diff(tc).mean()


def run(theta0_deg, k, t_end=500.0):
    theta0 = np.radians(theta0_deg)
    t, Y = integrate_rk4(make_pendulum_rhs(ALPHA), np.array([theta0, 0.0]), 0, t_end, k)
    _, Yv, _ = integrate_verlet(make_pendulum_force(ALPHA), [theta0], [0.0], 0, t_end, k)
    T_ex = exact_period(theta0)
    T_rk = mean_period(t, Y[:, 0])
    T_vv = mean_period(t, Yv[:, 0])
    return T_ex, T_rk, T_vv


def main():
    print(f"Chu kỳ góc nhỏ 2π√(l/g) = {2*np.pi/np.sqrt(ALPHA):.5f} s (≈ 2 s: đồng hồ quả lắc giây)\n")
    print("Biên độ 5° (đồng hồ thật thường lắc rất nhỏ), thay đổi bước k:")
    print(f"{'k (s)':>8} {'T chính xác':>12} {'T Verlet':>10} {'lệch/ngày Verlet':>18} {'lệch/ngày RK4':>15}")
    ks, drifts = [], []
    for k in [0.1, 0.05, 0.025, 0.0125]:
        T_ex, T_rk, T_vv = run(5.0, k)
        # Chu kỳ số chậm hơn -> đồng hồ ảo chạy chậm: số giây "mất" mỗi ngày
        d_vv = (T_ex / T_vv - 1) * DAY
        d_rk = (T_ex / T_rk - 1) * DAY
        ks.append(k); drifts.append(abs(d_vv))
        print(f"{k:8.3f} {T_ex:12.6f} {T_vv:10.6f} {d_vv:16.2f} s {d_rk:13.4f} s")

    print("\nQuy luật: giảm k 2 lần thì sai số pha Verlet giảm ~4 lần (bậc 2), RK4 giảm ~16 lần (bậc 4).")
    print("Nhận xét trung thực: ở cùng bước k, RK4 cho PHA chính xác hơn Verlet rất nhiều.")
    print("Lợi thế của Verlet nằm ở NĂNG LƯỢNG/biên độ khi chạy rất lâu và rẻ hơn (1 lần tính lực/bước) – xem ví dụ 2 và 4.")
    C = drifts[-1] / ks[-1] ** 2                  # drift ≈ C·k²
    print(f"Muốn đồng hồ ảo sai < 1 giây/ngày bằng Verlet cần k ≲ {np.sqrt(1.0 / C) * 1000:.1f} ms (ước lượng từ quy luật k²).")

    fig, ax = plt.subplots(figsize=(5.5, 4))
    ax.loglog(ks, drifts, "o-")
    ax.loglog(ks, [drifts[0] * (k / ks[0]) ** 2 for k in ks], "k--", label="∝ k²")
    ax.set_xlabel("bước k (s)"); ax.set_ylabel("|lệch| mỗi ngày (s)")
    ax.set_title("Sai số pha Verlet cho đồng hồ quả lắc 5°"); ax.legend(); ax.grid(alpha=0.3, which="both")
    save(fig, "dong_ho_sai_so_pha.png")


if __name__ == "__main__":
    main()
