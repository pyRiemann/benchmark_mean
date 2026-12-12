import numpy as np
from benchopt import BaseObjective
from benchopt.stopping_criterion import SufficientProgressCriterion

from benchmark_utils.criteria import criteria


class Objective(BaseObjective):
    name = "Iterative mean of SPD matrices"
    url = "https://github.com/pyRiemann/benchmark_mean"
    min_benchopt_version = "1.11"

    # dist_ref falls to ~1e-15 for convergent means: stop on its plateau
    stopping_criterion = SufficientProgressCriterion(
        eps=1e-14, patience=5, key_to_monitor="monitor"
    )

    def set_data(self, X, masks=None):
        self.X, self.masks = X, masks
        # affine-invariant criteria are undefined on PSD inputs
        self.spd = self.dataset_.kernel == "none"

    def get_objective(self):
        return {"X": self.X, "masks": self.masks}

    def evaluate_result(self, M, M_prev, M_ref, ref_iter, mean, params):
        crit = criteria(
            mean, self.X, M, M_prev, M_ref, self.spd, self.masks, **params
        )
        # benchopt drops the runs whose monitored value is NaN ("diverged"):
        # monitor 0 after a breakdown to keep them, and stop on the plateau
        monitor = crit["dist_ref"] if np.isfinite(crit["dist_ref"]) else 0.0
        return {**crit, "ref_iter": ref_iter, "monitor": monitor}

    def get_one_result(self):
        eye = np.eye(self.X.shape[-1])
        return {
            "M": eye,
            "M_prev": None,
            "M_ref": eye,
            "ref_iter": 0,
            "mean": "riemann",
            "params": {},
        }
