"""Các mô hình trong slide, viết dưới dạng y' = f(t, y) hoặc m y'' = F(y)."""
from __future__ import annotations

import numpy as np


# ---------------------------------------------------------------- 7.6.1.1 SIR
def make_sir(a, b):
    """Mô hình SIR (slide 2).  y = (S, I, R).

        S' = -a S I
        I' = -b I + a S I
        R' =  b I
    """

    def f(t, y):
        S, I, R = y
        return np.array([-a * S * I, -b * I + a * S * I, b * I])

    return f


# --------------------------------------------------------- 7.6.1.2 / 7.6.2 Con lắc
def make_pendulum_rhs(alpha):
    """Con lắc đơn dạng hệ cấp 1 (7.83)-(7.84).  y = (theta, v), alpha = g / l."""

    def f(t, y):
        theta, v = y
        return np.array([v, -alpha * np.sin(theta)])

    return f


def make_pendulum_force(alpha):
    """Lực/khối lượng cho Verlet: theta'' = F(theta) = -alpha sin(theta) (m = 1)."""

    def F(theta):
        return -alpha * np.sin(theta)

    return F


def pendulum_hamiltonian(theta, v, g=1.0, l=1.0):
    """Hamiltonian trên một đơn vị khối lượng (7.90): H = 1/2 l v^2 + g (1 - cos theta)."""
    return 0.5 * l * v**2 + g * (1.0 - np.cos(theta))


# ------------------------------------------------------- Bài toán hai vật (Kepler)
def make_gravity_force(GM):
    """Lực hấp dẫn/khối lượng của một thiên thể quay quanh vật nặng đặt ở gốc tọa độ.
    y = (x, y) là vị trí (vector 2 chiều).  F(y) = -GM * y / |y|^3.
    """

    def F(pos):
        r = np.linalg.norm(pos)
        return -GM * pos / r**3

    return F


def kepler_energy(pos, vel, GM):
    """Năng lượng riêng (trên một đơn vị khối lượng): 1/2 |v|^2 - GM / |r|."""
    return 0.5 * np.dot(vel, vel) - GM / np.linalg.norm(pos)
