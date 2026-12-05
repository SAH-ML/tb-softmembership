"""Leak-free fuzzy soft-membership grader for an ordered biological axis.
Fit on training data only; apply to held-out or external data.
"""
import numpy as np
from scipy.stats import rankdata


class SoftMembershipGrader:
    def __init__(self, n_genes=150, m=2.0):
        self.n_genes = int(n_genes)
        self.m = float(m)

    def fit(self, X, y):
        """X: (n_samples, n_genes) expression (log2). y: ordinal integer stage labels."""
        X = np.asarray(X, dtype=float)
        y = np.asarray(y)
        # 1. standardisation parameters from TRAINING data only
        self.mu_ = X.mean(axis=0)
        self.sd_ = X.std(axis=0)
        self.sd_[self.sd_ == 0] = 1.0
        Z = (X - self.mu_) / self.sd_
        # 2. supervised gene selection by |Spearman| with the ordinal label.
        #    Vectorised, exactly equivalent to per-gene scipy.stats.spearmanr:
        #    Spearman = Pearson of average ranks (ties handled by rankdata 'average').
        Rz = np.apply_along_axis(rankdata, 0, Z)
        ry = rankdata(y)
        Rz_c = Rz - Rz.mean(axis=0)
        ry_c = ry - ry.mean()
        num = Rz_c.T @ ry_c
        den = np.sqrt((Rz_c ** 2).sum(axis=0) * (ry_c ** 2).sum())
        den[den == 0] = 1.0
        rho = np.nan_to_num(num / den, nan=0.0)
        k = min(self.n_genes, Z.shape[1])
        self.genes_ = np.argsort(-np.abs(rho))[:k]
        self.gene_rho_ = rho[self.genes_]           # signed correlations, for interpretation
        # 3. ordered prototypes from TRAINING data only
        self.levels_ = np.sort(np.unique(y))
        Zs = Z[:, self.genes_]
        self.prototypes_ = np.vstack([Zs[y == lvl].mean(axis=0) for lvl in self.levels_])
        return self

    def _membership(self, Zs):
        d = np.linalg.norm(Zs[:, None, :] - self.prototypes_[None, :, :], axis=2)
        d = np.clip(d, 1e-12, None)
        power = 2.0 / (self.m - 1.0)
        inv = d ** (-power)
        U = inv / inv.sum(axis=1, keepdims=True)
        return U

    def transform(self, X):
        """Returns (score, U). Uses parameters frozen at fit time (no leakage)."""
        X = np.asarray(X, dtype=float)
        Z = (X - self.mu_) / self.sd_
        Zs = Z[:, self.genes_]
        U = self._membership(Zs)
        score = U @ self.levels_.astype(float)
        return score, U

    def fit_transform(self, X, y):
        return self.fit(X, y).transform(X)

    def transform_frozen(self, X_external):
        """Frozen-axis transfer: standardise the external cohort WITHIN ITSELF,
        then apply the frozen gene set and prototypes."""
        X = np.asarray(X_external, dtype=float)
        mu = X.mean(axis=0); sd = X.std(axis=0); sd[sd == 0] = 1.0
        Z = (X - mu) / sd
        Zs = Z[:, self.genes_]
        U = self._membership(Zs)
        score = U @ self.levels_.astype(float)
        return score, U
