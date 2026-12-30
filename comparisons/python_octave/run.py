"""One pass of the Python routines over the problems of ../published_families.

Usage, in this folder: python3 run.py 1 python_1d.csv
                       python3 run.py 2 python_2d.csv
The first argument is the number of dimensions. The second run takes about 30 minutes.
A third argument k runs only every k-th problem.
"""
import csv
import math
import signal
import sys
import time
import warnings

import mpmath
import numpy as np
import scipy
from scipy import integrate

from families import integrand, problems

dimension = int(sys.argv[1])
output = sys.argv[2]
step = int(sys.argv[3]) if len(sys.argv) > 3 else 1

rel_tol = 1e-8
inner_tol = 1e-10
tiny = 1e-300            # quad_vec needs a positive absolute tolerance
limit = 1000             # subintervals, as for integrate() in ../published_families
max_subdivisions = 10000 # the default of scipy.integrate.cubature
time_limit = 60
slack = 1.0001
count = 0
np.seterr(all="ignore")


class TimeLimit(Exception):
    pass


def stop(*args):
    raise TimeLimit("time limit")


def within_tol(value, error):
    return bool(np.isfinite(value) and np.isfinite(error) and error <= slack * rel_tol * abs(value))


def quad(f, a, b):
    value, error = integrate.quad(lambda x: f(np.float64(x)), a, b, epsabs=0, epsrel=rel_tol, limit=limit)
    return value, error, within_tol(value, error)


def quad_vec(f, a, b):
    value, error, info = integrate.quad_vec(lambda x: f(np.float64(x)), a, b, epsabs=tiny, epsrel=rel_tol,
                                            full_output=True)
    return value, error, info.success and within_tol(value, error)


def tanhsinh(f, a, b):
    r = integrate.tanhsinh(f, a, b, atol=0, rtol=rel_tol)
    return float(r.integral), float(r.error), bool(r.success) and within_tol(r.integral, r.error)


def mpmath_quad(f, a, b):
    # the integrand is evaluated in double precision at the points of mpmath
    value, error = mpmath.quad(lambda x: mpmath.mpf(float(f(np.float64(float(x))))), [a, b], error=True)
    return float(value), float(error), within_tol(float(value), float(error))


def nested_quad(f, a, b):
    options = [dict(epsabs=0, epsrel=inner_tol, limit=limit), dict(epsabs=0, epsrel=rel_tol, limit=limit)]
    value, error = integrate.nquad(lambda y, x: f(np.float64(x), np.float64(y)), [[0, 1], [0, 1]], opts=options)
    return value, error, within_tol(value, error)


def cubature(rule):
    def run(f, a, b):
        r = integrate.cubature(lambda p: f(p[:, 0], p[:, 1]), [0, 0], [1, 1], rule=rule, rtol=rel_tol, atol=0,
                               max_subdivisions=max_subdivisions)
        value, error = float(r.estimate), float(r.error)
        return value, error, r.status == "converged" and within_tol(value, error)
    return run


one_dim = {"scipy quad": quad, "scipy quad_vec": quad_vec, "scipy tanhsinh": tanhsinh, "mpmath quad": mpmath_quad}
two_dim = {"nested scipy quad": nested_quad, "scipy cubature gk21": cubature("gk21"),
           "scipy cubature genz-malik": cubature("genz-malik")}
routines = one_dim if dimension == 1 else two_dim

signal.signal(signal.SIGALRM, stop)
print("scipy", scipy.__version__, "mpmath", mpmath.__version__)
with open(output, "w", buffering=1) as file:
    writer = csv.writer(file, lineterminator="\n")
    writer.writerow("id set family level routine value reported ok evals seconds note".split())
    for z in problems(dimension):
        if z["id"] % step != 0:
            continue
        base, a, b = integrand(z, dimension)

        def f(*x):
            global count
            count += np.size(x[0])
            return base(*x)

        for name, routine in routines.items():
            count = 0
            note = ""
            start = time.time()
            signal.alarm(time_limit)
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("error", integrate.IntegrationWarning)
                    value, error, ok = routine(f, a, b)
            except Exception as problem:
                value, error, ok = math.nan, math.nan, False
                note = str(problem)[:80].replace("\n", " ")
            signal.alarm(0)
            writer.writerow([z["id"], z["set"], z["family"], z["level"], name, repr(float(value)), repr(float(error)),
                             int(ok), count, round(time.time() - start, 4), note])
print("finished")
