"""Scores by the rules of ../published_families/PROTOCOL.md. Usage, in this folder: python3 score.py"""
import numpy as np
import pandas as pd

severe = 1e-6
rel_tol = 1e-8
factor = 10
rounding = 1e-14
folder = "../published_families/"
columns = ["id", "family", "routine", "value", "reported", "ok", "evals"]
exact = pd.read_csv(folder + "exact.csv").set_index("id").exact
# a bound for the integral of |f| for the families that change sign
bound = {"oscillatory": 1, "f3": np.pi, "f12": 1 / 20, "f13": np.pi}

pd.set_option("display.width", 160)
pd.set_option("display.max_columns", 20)
for dimension in (1, 2):
    r = pd.read_csv(folder + f"results_{dimension}d.csv")
    r = r[r.routine == "safequad"]
    r["ok"] = r.ok.astype(int)
    others = [pd.read_csv(f"{system}_{dimension}d.csv") for system in ("python", "octave")]
    r = pd.concat([x[columns] for x in [r] + others])
    truth = r.id.map(exact)
    size = np.maximum(truth.abs(), r.family.map(bound).fillna(0))
    actual = (r.value - truth).abs()
    relative = actual / truth.abs()
    ok = r.ok == 1
    r["silent"] = ok & ~(relative <= severe)
    r["too small"] = ok & ~(actual <= factor * r.reported + rounding * size)
    r["flagged"] = ~ok
    r["unnecessary flag"] = ~ok & (relative < rel_tol)
    r["accurate"] = relative <= rel_tol
    groups = r.groupby("routine", sort=False)
    table = groups[["silent", "too small", "flagged", "unnecessary flag", "accurate"]].sum()
    table.insert(0, "n", groups.size())
    table["median evaluations"] = groups.evals.median().astype(int)
    print(f"\nDimension {dimension}\n")
    print(table)
    print("\nSilently wrong, by family\n")
    print(r[r.silent].groupby(["routine", "family"]).size().unstack(fill_value=0))
