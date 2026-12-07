"""Hai bộ giải trong slide: RK4 dạng vector (7.81) và Velocity Verlet (7.88)-(7.89).

Quy ước giống slide: k là bước thời gian, y là mảng NumPy (vector nghiệm).
"""
from __future__ import annotations

import numpy as np


# ----------------------------------------------------------------------------
# 7.6.2  Runge–Kutta bậc 4 dạng vector
# ----------------------------------------------------------------------------
def rk4_step(f, t, y, k):
    """Một bước RK4 cho hệ y' = f(t, y). Đúng như đoạn code ở slide 4."""
    k1 = k * f(t, y)
    k2 = k * f(t + k / 2, y + k1 / 2)
    k3 = k * f(t + k / 2, y + k2 / 2)
    k4 = k * f(t + k, y + k3)
    return y + (k1 + 2 * k2 + 2 * k3 + k4) / 6


def integrate_rk4(f, y0, t0, t_end, k):
    """Chạy RK4 từ t0 đến t_end với bước k. Trả về (t, Y) với Y có shape (số_bước+1, n)."""
    n_steps = int(round((t_end - t0) / k))
    t = t0 + k * np.arange(n_steps + 1)
    Y = np.empty((n_steps + 1, len(y0)))
    Y[0] = y0
    y = np.asarray(y0, dtype=float)
    for j in range(n_steps):
        y = rk4_step(f, t[j], y, k)
        Y[j + 1] = y
    return t, Y


# ----------------------------------------------------------------------------
# 7.6.3  Velocity Verlet cho m y'' = F(y)
# ----------------------------------------------------------------------------
def velocity_verlet_step(force, y, v, k, m=1.0, F_y=None):
    """Một bước Velocity Verlet.

    (7.88)  y_{j+1} = y_j + k v_j + k^2/(2m) F(y_j)
    (7.89)  v_{j+1} = v_j + k/(2m) [F(y_j) + F(y_{j+1})]

    F_y là lực đã tính ở bước trước (tái sử dụng) -> mỗi bước chỉ gọi force() MỘT lần,
    đúng ý "RK4 cần 4 lần tính f, Verlet chỉ cần 1" ở slide 8.
    Trả về (y_new, v_new, F_new).
    """
    if F_y is None:
        F_y = force(y)
    y_new = y + k * v + k**2 / (2 * m) * F_y
    F_new = force(y_new)
    v_new = v + k / (2 * m) * (F_y + F_new)
    return y_new, v_new, F_new


def integrate_verlet(force, y0, v0, t0, t_end, k, m=1.0):
    """Chạy Velocity Verlet. Trả về (t, Y, V) với Y, V có shape (số_bước+1, n)."""
    y = np.atleast_1d(np.asarray(y0, dtype=float))
    v = np.atleast_1d(np.asarray(v0, dtype=float))
    n_steps = int(round((t_end - t0) / k))
    t = t0 + k * np.arange(n_steps + 1)
    Y = np.empty((n_steps + 1, y.size))
    V = np.empty((n_steps + 1, v.size))
    Y[0], V[0] = y, v
    F = force(y)
    for j in range(n_steps):
        y, v, F = velocity_verlet_step(force, y, v, k, m, F)
        Y[j + 1], V[j + 1] = y, v
    return t, Y, V
