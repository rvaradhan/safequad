"""The integrands of ../published_families in Python, and a reader for the problems."""
import csv
import math

import numpy as np

pi = math.pi
folder = "../published_families/"


def genz1(family, a, u):
    return {
        "oscillatory": lambda x: np.cos(2 * pi * u + a * x),
        "product": lambda x: 1 / (a**-2 + (x - u) ** 2),
        "corner": lambda x: (1 + a * x) ** -2.0,
        "gaussian": lambda x: np.exp(-(a**2) * (x - u) ** 2),
        "c0": lambda x: np.exp(-a * np.abs(x - u)),
        "discontinuous": lambda x: np.where(x > u, 0.0, np.exp(a * x)),
    }[family]


def genz2(family, a, b, u, v):
    return {
        "oscillatory": lambda x, y: np.cos(2 * pi * u + a * x + b * y),
        "product": lambda x, y: 1 / ((a**-2 + (x - u) ** 2) * (b**-2 + (y - v) ** 2)),
        "corner": lambda x, y: (1 + a * x + b * y) ** -3.0,
        "gaussian": lambda x, y: np.exp(-(a**2) * (x - u) ** 2 - b**2 * (y - v) ** 2),
        "c0": lambda x, y: np.exp(-a * np.abs(x - u) - b * np.abs(y - v)),
        "discontinuous": lambda x, y: np.where((x > u) | (y > v), 0.0, np.exp(a * x + b * y)),
    }[family]


def quadpack_book(family, t):
    inf = np.inf
    return {
        "f1": (lambda x: x**t * np.log(1 / x), 0, 1),
        "f2": (lambda x: 4**-t / ((x - pi / 4) ** 2 + 16**-t), 0, 1),
        "f3": (lambda x: np.cos(2**t * np.sin(x)), 0, pi),
        "f7": (lambda x: np.abs(x - 1 / 3) ** t, 0, 1),
        "f8": (lambda x: np.abs(x - pi / 4) ** t, 0, 1),
        "f9": (lambda x: 1 / ((x + 1 + 2**-t) * np.sqrt(1 - x**2)), -1, 1),
        "f10": (lambda x: np.sin(x) ** (t - 1), 0, pi / 2),
        "f11": (lambda x: np.log(1 / x) ** (t - 1), 0, 1),
        "f12": (lambda x: np.exp(20 * (x - 1)) * np.sin(2**t * x), 0, 1),
        "f13": (lambda x: np.cos(2**t * x) / np.sqrt(x * (1 - x)), 0, 1),
        "f15": (lambda x: x**2 * np.exp(-(2**-t) * x), 0, inf),
        "f16": (lambda x: x ** (t - 1) / (1 + 10 * x) ** 2, 0, inf),
    }[family]


def problems(dimension):
    with open(folder + "problems.csv") as file:
        rows = [r for r in csv.DictReader(file) if int(r["dim"]) == dimension]
    for r in rows:
        z = {k: float(r[k]) if r[k] else None for k in ("a1", "a2", "u1", "u2", "alpha")}
        z.update(id=int(r["id"]), set=r["set"], family=r["family"], level=r["level"])
        yield z


def integrand(z, dimension):
    """The integrand and, in one dimension, the limits."""
    if dimension == 2:
        return genz2(z["family"], z["a1"], z["a2"], z["u1"], z["u2"]), 0, 1
    if z["set"] == "genz":
        return genz1(z["family"], z["a1"], z["u1"]), 0, 1
    return quadpack_book(z["family"], z["alpha"])
