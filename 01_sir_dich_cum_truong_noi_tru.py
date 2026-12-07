"""Ví dụ 1 (slide 2, 4): mô hình SIR + RK4 dạng vector trên 3 tình huống đời sống.

Tình huống A – Dịch cúm ở một trường nội trú (763 học sinh, 1 ca đầu tiên).
    Đây là ví dụ kinh điển trong sách Mathematical Biology (J. D. Murray) về dịch
    cúm tại một trường nội trú ở Anh năm 1978. Tham số a, b dưới đây là giá trị
    xấp xỉ thường được trích dẫn; hãy đối chiếu lại với nguồn gốc nếu cần trích dẫn
    chính thức trong báo cáo. Lưu ý: mô hình SIR đơn giản này chỉ là xấp xỉ; hãy đối
    chiếu đỉnh dịch và tổng số ca với số liệu gốc trước khi nói "khớp thực tế".
Tình huống B – Ký túc xá 1000 sinh viên, bệnh lây chậm hơn (tham số GIẢ ĐỊNH để minh họa).
Tình huống C – Bệnh lây yếu (a*S0 < b): dịch tự tắt, không bùng phát.
"""
from _common import save, plt
import numpy as np
from ivp import integrate_rk4
from ivp.models import make_sir

SCENARIOS = {
    # tên: (N, I0, a [1/(người·ngày)], b [1/ngày], số ngày mô phỏng, nhãn)
    "A": (763, 1, 0.00218, 0.44036, 20, "A. Cúm trường nội trú (763 HS)"),
    "B": (1000, 5, 0.00030, 0.10000, 120, "B. Ký túc xá 1000 SV (giả định)"),
    "C": (1000, 5, 0.00005, 0.10000, 120, "C. Bệnh lây yếu (giả định)"),
}


def run(name, k=0.1):
    N, I0, a, b, days, label = SCENARIOS[name]
    y0 = np.array([N - I0, I0, 0.0], dtype=float)
    t, Y = integrate_rk4(make_sir(a, b), y0, 0.0, days, k)
    R0 = a * y0[0] / b  # số lây cơ bản: > 1 thì dịch bùng phát
    peak_i = Y[:, 1].argmax()
    print(f"\n[{label}]")
    print(f"  a = {a}, b = {b}  ->  R0 = a*S0/b = {R0:.2f}  ({'bùng phát' if R0 > 1 else 'tự tắt'})")
    print(f"  Đỉnh dịch: {Y[peak_i, 1]:.0f} người bệnh cùng lúc, vào ngày {t[peak_i]:.1f}")
    print(f"  Cuối kỳ: S = {Y[-1,0]:.0f}, I = {Y[-1,1]:.1f}, R = {Y[-1,2]:.0f}  (tổng bị nhiễm ~ {N - Y[-1,0]:.0f}/{N})")
    drift = np.abs(Y.sum(axis=1) - N).max()
    print(f"  Kiểm tra bảo toàn S+I+R = N: sai lệch lớn nhất = {drift:.2e}")
    return t, Y, label


def main():
    fig, axes = plt.subplots(1, 3, figsize=(14, 4))
    for ax, name in zip(axes, SCENARIOS):
        t, Y, label = run(name)
        for col, lab, c in zip(range(3), ["S (khỏe)", "I (bệnh)", "R (hồi phục)"], ["tab:blue", "tab:red", "tab:green"]):
            ax.plot(t, Y[:, col], label=lab, color=c)
        ax.set_title(label, fontsize=10)
        ax.set_xlabel("ngày")
        ax.set_ylabel("số người")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    save(fig, "sir_3_tinh_huong.png")


if __name__ == "__main__":
    main()
