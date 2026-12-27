"""Run after export.R. No validation horizon coincides with a censoring."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.metrics import brier_score
from sksurv.util import Surv


def direct(d, day, survival, after=False):
    # Deaths leave the risk set before same-day censorings.
    t, event = d.time.to_numpy(), d.event.to_numpy().astype(bool)
    weight = np.ones(len(t))
    for u in np.unique(t[~event & (t < day)]):
        at_risk = (t >= u).sum() - ((t == u) & event).sum()
        weight[t >= u if after else t > u] /= (
            1 - ((t == u) & ~event).sum() / at_risk
        )
    weight[~event & (t <= day)] = 0
    return np.mean(weight * ((t > day) - survival) ** 2)


def uncensored(train, test, day):
    assert test.loc[test.event == 0, "time"].min() > day
    y = Surv.from_arrays(train.event.astype(bool), train.time)
    fit = CoxPHSurvivalAnalysis(ties="breslow", tol=1e-12)
    fit.fit(train.iloc[:, 2:], y)
    curves = fit.predict_survival_function(test.iloc[:, 2:])
    return np.mean(
        ((test.time > day) - np.array([f(day) for f in curves])) ** 2
    )


def run(folder):
    d = pd.read_csv(folder / "lung.csv")
    s = pd.read_csv(folder / "scores.csv")
    x = d[["age", "sex"]]
    y = Surv.from_arrays(d.event.astype(bool), d.time)
    fit = CoxPHSurvivalAnalysis(ties="breslow", tol=1e-12).fit(x, y)
    np.testing.assert_allclose(fit.coef_, s.loc[0, x.columns], atol=1e-8)
    km = KaplanMeierFitter().fit(d.time, d.event)
    np.testing.assert_allclose(km.predict(s.day.to_numpy()), s.km, atol=1e-12)
    curves = np.array(
        [f(s.day.to_numpy()) for f in fit.predict_survival_function(x)]
    )
    s["python"] = brier_score(y, y, curves, s.day.to_numpy())[1]
    s["direct"] = [direct(d, t, p) for t, p in zip(s.day, curves.T)]
    s["after"] = [direct(d, t, p, after=True) for t, p in zip(s.day, curves.T)]
    np.testing.assert_allclose(s.python, s.after, atol=1e-12, rtol=0)
    s["agrees"] = np.isclose(s.brier, s.direct, atol=1e-8, rtol=0)
    print(s.to_string(index=False))
    s.to_csv(folder / "comparison.csv", index=False)
    c = pd.read_csv(folder / "cohorts.csv")
    m = pd.read_csv(folder / "mortality.csv")
    refs = {
        "lung": uncensored(d, d, 60),
        "holdout": uncensored(d.iloc[:114], d.iloc[114:], 60),
        "filtered": uncensored(m, m, 365),
    }
    refs["split"] = refs["lung"]
    refs["subset"] = refs["filtered"]
    c["python"] = c["case"].map(refs)
    c["agrees"] = np.isclose(c.score, c.python, atol=1e-8, rtol=0)
    print(c.to_string(index=False))
    c.to_csv(folder / "patients.csv", index=False)
    if "--strict" in sys.argv and not (s.agrees.all() and c.agrees.all()):
        raise SystemExit(1)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
