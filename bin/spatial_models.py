#!/usr/bin/env python3
"""
Image-to-target models: registry, cross-validation helpers and portable model bundles.

Regression models (targets = genes, abundances):

================  ===========================================================================
``ridge``         ``StandardScaler`` + ``Ridge(alpha)`` (paper default without scaler: ``scale: false``)
``ridgecv``       ``StandardScaler`` + ``RidgeCV`` over ``alphas`` (log grid by default), per target
``hest``          HEST-1k benchmark head: ``StandardScaler`` -> ``PCA(n_components=256)`` ->
                  ``Ridge(alpha = 100 / (n_features * n_targets), solver='lsqr')``. HEST fits without an
                  intercept and only reports Pearson r; that makes R2 meaningless on un-centred targets, so
                  the intercept is on by default (``fit_intercept: false`` reproduces HEST exactly).
``pls``           partial least squares (``n_components``)
``random_forest`` ``RandomForestRegressor`` (non-linear baseline; slower)
``mlp``           ``StandardScaler`` + ``MLPRegressor``
================  ===========================================================================

Classification models (single categorical target): ``ridge`` (``RidgeClassifier``), ``ridgecv``
(``RidgeClassifierCV``), ``logistic``, ``hest`` (``StandardScaler`` -> ``PCA`` -> ``LogisticRegression``,
the HEST linear probe), ``random_forest``, ``mlp``. ``pls`` is regression-only and is skipped for
classification target sets.

Every model is wrapped in a *bundle* (``joblib``) holding the fitted estimator, the feature
transform, the target names and all the metadata needed to reproduce the features on a new
image (extractor spec, histogram layout, patch size, microns per pixel).
"""

from __future__ import annotations

import json

import numpy as np

import lbp_layout as ll

RANDOM_STATE = 42


class UnsupportedModel(ValueError):
    """The model cannot be used for this kind of target (e.g. PLS for classification)."""
BUNDLE_VERSION = 1


# --- model registry --- #

def _pca_class():
    from sklearn.decomposition import PCA

    class CappedPCA(PCA):
        """PCA whose ``n_components`` is capped by the size of the data it is fitted on
        (e.g. a small cross-validation fold)."""

        def fit(self, X, y=None):
            self.n_components = int(min(self.n_components, X.shape[0], X.shape[1]))
            return super().fit(X, y)

        def fit_transform(self, X, y=None):
            self.n_components = int(min(self.n_components, X.shape[0], X.shape[1]))
            return super().fit_transform(X, y)

    CappedPCA.__module__ = __name__
    CappedPCA.__qualname__ = 'CappedPCA'
    return CappedPCA


def __getattr__(name):  # lazy module attribute: keeps sklearn out of the import path until needed
    if name == 'CappedPCA':
        cls = _pca_class()
        globals()['CappedPCA'] = cls
        return cls
    raise AttributeError(name)


def make_model(spec: dict, kind: str, n_features: int, n_targets: int):
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler

    spec = dict(spec or {})
    name = spec.pop('name', 'ridge')
    scale = spec.pop('scale', True)

    def scaled(est):
        return make_pipeline(StandardScaler(), est) if scale else est

    if kind == 'classification':
        if name == 'ridge':
            from sklearn.linear_model import RidgeClassifier
            return scaled(RidgeClassifier(alpha=spec.get('alpha', 1.0), class_weight=spec.get('class_weight')))
        if name == 'ridgecv':
            from sklearn.linear_model import RidgeClassifierCV
            alphas = spec.get('alphas') or list(np.logspace(-2, 5, 15))
            return scaled(RidgeClassifierCV(alphas=alphas, class_weight=spec.get('class_weight')))
        if name == 'hest':
            from sklearn.linear_model import LogisticRegression
            return make_pipeline(StandardScaler(),
                                 __getattr__('CappedPCA')(n_components=min(int(spec.get('n_components', 256)), n_features),
                                                          random_state=RANDOM_STATE),
                                 LogisticRegression(C=spec.get('C', 1.0), max_iter=spec.get('max_iter', 2000),
                                                    class_weight=spec.get('class_weight')))
        if name == 'logistic':
            from sklearn.linear_model import LogisticRegression
            return scaled(LogisticRegression(C=spec.get('C', 1.0), max_iter=spec.get('max_iter', 2000),
                                             class_weight=spec.get('class_weight')))
        if name == 'random_forest':
            from sklearn.ensemble import RandomForestClassifier
            return RandomForestClassifier(n_estimators=spec.get('n_estimators', 300), n_jobs=spec.get('n_jobs', -1),
                                          min_samples_leaf=spec.get('min_samples_leaf', 2),
                                          class_weight=spec.get('class_weight'), random_state=RANDOM_STATE)
        if name == 'mlp':
            from sklearn.neural_network import MLPClassifier
            return scaled(MLPClassifier(hidden_layer_sizes=tuple(spec.get('hidden_layer_sizes', (256,))),
                                        alpha=spec.get('alpha', 1e-3), max_iter=spec.get('max_iter', 500),
                                        early_stopping=True, random_state=RANDOM_STATE))
        raise UnsupportedModel(f'Model {name!r} does not support classification targets')

    if name == 'ridge':
        from sklearn.linear_model import Ridge
        return scaled(Ridge(alpha=spec.get('alpha', 1.0)))
    if name == 'ridgecv':
        from sklearn.linear_model import RidgeCV
        alphas = spec.get('alphas') or list(np.logspace(-2, 5, 15))
        return scaled(RidgeCV(alphas=alphas, alpha_per_target=True))
    if name == 'hest':
        from sklearn.linear_model import Ridge
        n_comp = min(int(spec.get('n_components', 256)), n_features)
        alpha = spec.get('alpha', 100.0 / (n_features * max(1, n_targets)))
        return make_pipeline(StandardScaler(), __getattr__('CappedPCA')(n_components=n_comp, random_state=RANDOM_STATE),
                             Ridge(alpha=alpha, solver='lsqr', fit_intercept=bool(spec.get('fit_intercept', True)),
                                   random_state=RANDOM_STATE))
    if name == 'pls':
        from sklearn.cross_decomposition import PLSRegression
        return scaled(PLSRegression(n_components=min(int(spec.get('n_components', 16)), n_features)))
    if name == 'random_forest':
        from sklearn.ensemble import RandomForestRegressor
        return RandomForestRegressor(n_estimators=spec.get('n_estimators', 300), n_jobs=spec.get('n_jobs', -1),
                                     min_samples_leaf=spec.get('min_samples_leaf', 5),
                                     max_features=spec.get('max_features', 0.3), random_state=RANDOM_STATE)
    if name == 'mlp':
        from sklearn.neural_network import MLPRegressor
        return scaled(MLPRegressor(hidden_layer_sizes=tuple(spec.get('hidden_layer_sizes', (256,))),
                                   alpha=spec.get('alpha', 1e-3), max_iter=spec.get('max_iter', 500),
                                   early_stopping=True, random_state=RANDOM_STATE))
    raise ValueError(f'Unknown regression model {name!r}')


# --- feature preprocessing --- #

class FeatureTransform:
    """Histogram transform + optional radius sub-selection, fixed at training time."""

    def __init__(self, transform: str, layout: list[ll.SubHist] | None, include_last_subhist: bool = True,
                 max_radius: float | None = None):
        self.transform = transform
        self.layout = layout
        self.include_last_subhist = include_last_subhist
        self.max_radius = max_radius
        self.mask = ll.mask_up_to_radius(layout, max_radius) if (layout and max_radius) else None

    def __call__(self, X: np.ndarray) -> np.ndarray:
        Xt = ll.apply_transform(X, self.transform, self.layout, self.include_last_subhist)
        return Xt[:, self.mask] if self.mask is not None else Xt

    def input_indices(self, n_features: int) -> np.ndarray:
        """Index of the raw input feature behind every transformed column."""
        return np.flatnonzero(self.mask) if self.mask is not None else np.arange(n_features)

    def to_dict(self):
        return {'transform': self.transform, 'include_last_subhist': self.include_last_subhist,
                'max_radius': self.max_radius,
                'layout': ll.layout_to_records(self.layout) if self.layout else None}

    @classmethod
    def from_dict(cls, d):
        layout = ll.layout_from_records(d['layout']) if d.get('layout') else None
        return cls(d['transform'], layout, d.get('include_last_subhist', True), d.get('max_radius'))


def transform_from_extractor_meta(meta: dict, transform: str | None = 'auto', include_last_subhist: bool = True,
                                  max_radius: float | None = None) -> FeatureTransform:
    layout = ll.layout_from_records(meta['layout']) if meta.get('layout') else None
    if transform in (None, 'auto'):
        transform = ll.default_transform(bool(layout))
    return FeatureTransform(transform, layout, include_last_subhist, max_radius)


# --- interpretation: effective linear weights --- #

def linear_weights(model, n_features: int):
    """``(W, b, mean)`` such that the decision function is ``(X - mean) @ W.T + b`` (X = transformed features).

    Works for (pipelines of) ``StandardScaler`` / ``PCA`` / linear models. Returns ``None``
    for non-linear models.
    """
    from sklearn.pipeline import Pipeline
    steps = model.steps if isinstance(model, Pipeline) else [('model', model)]
    *pre, (_, est) = steps
    coef = getattr(est, 'coef_', None)
    if coef is None:
        return None
    W = np.atleast_2d(np.asarray(coef, dtype=float))
    if W.shape[1] != getattr(est, 'n_features_in_', W.shape[1]):  # PLS stores (n_features, n_targets)
        W = W.T
    b = np.atleast_1d(np.asarray(getattr(est, 'intercept_', 0.0), dtype=float))
    mean = np.zeros(n_features)
    for _, step in reversed(pre):
        cls = type(step).__name__
        if cls == 'StandardScaler':
            scale = step.scale_ if step.scale_ is not None else np.ones(n_features)
            W = W / scale[None, :]
            mean = step.mean_ if step.mean_ is not None else mean
        elif cls in ('PCA', 'CappedPCA'):
            W = W @ step.components_
            mean = step.mean_
        else:
            return None
    # if the scaler preceded the PCA, PCA.mean_ is ~0 in scaled space; the scaler mean is the input mean
    if pre and type(pre[0][1]).__name__ == 'StandardScaler' and pre[0][1].mean_ is not None:
        mean = pre[0][1].mean_
    return W, b, np.asarray(mean, dtype=float)


def feature_importance(model, X: np.ndarray, Y: np.ndarray | None = None, kind: str = 'regression',
                       n_repeats: int = 3, max_samples: int = 2000):
    """Per-target importance ``(n_targets, n_features)`` + method name.

    * linear models: standardised effective coefficient ``W * std(X)`` (signed);
    * tree ensembles: impurity importances (same for all targets);
    * otherwise: permutation importance on a sub-sample (unsigned).
    """
    lw = linear_weights(model, X.shape[1])
    if lw is not None:
        W, _, _ = lw
        return W * X.std(axis=0)[None, :], 'standardised_coefficient'
    est = model.steps[-1][1] if hasattr(model, 'steps') else model
    if hasattr(est, 'feature_importances_'):
        n_t = 1 if (kind == 'classification' or Y is None or Y.ndim == 1) else Y.shape[1]
        return np.tile(est.feature_importances_[None, :], (n_t, 1)), 'impurity'
    from sklearn.inspection import permutation_importance
    rng = np.random.default_rng(RANDOM_STATE)
    idx = rng.choice(len(X), size=min(max_samples, len(X)), replace=False)
    r = permutation_importance(model, X[idx], Y[idx], n_repeats=n_repeats, random_state=RANDOM_STATE)
    return r.importances_mean[None, :], 'permutation'


# --- bundles --- #

def save_bundle(path: str, model, ftransform: FeatureTransform, target_names, kind, classes,
                extractor_meta: dict, image_info: dict, target_spec: dict, model_spec: dict,
                dataset: str, train_stats: dict, feature_names: list[str] | None = None):
    import joblib
    joblib.dump({
        'version': BUNDLE_VERSION, 'model': model, 'feature_transform': ftransform.to_dict(),
        'target_names': list(target_names), 'kind': kind, 'classes': classes,
        'extractor': extractor_meta, 'image_info': image_info, 'target_spec': target_spec,
        'model_spec': model_spec, 'dataset': dataset, 'train_stats': train_stats,
        'feature_names': feature_names,
    }, path, compress=3)


def load_bundle(path: str) -> dict:
    import joblib
    b = joblib.load(path)
    b['ftransform'] = FeatureTransform.from_dict(b['feature_transform'])
    return b


def predict(bundle: dict, X_raw: np.ndarray) -> np.ndarray:
    """Predictions for raw (untransformed) features: ``(n, n_targets)`` or class labels ``(n,)``."""
    Xt = bundle['ftransform'](X_raw)
    pred = bundle['model'].predict(Xt)
    if bundle['kind'] == 'regression':
        return np.asarray(pred, dtype=np.float32).reshape(len(Xt), -1)
    return np.asarray(pred)


def predict_proba(bundle: dict, X_raw: np.ndarray) -> np.ndarray | None:
    """Class scores for classifiers (probabilities or decision function), else ``None``."""
    if bundle['kind'] != 'classification':
        return None
    Xt = bundle['ftransform'](X_raw)
    m = bundle['model']
    if hasattr(m, 'predict_proba'):
        return m.predict_proba(Xt)
    if hasattr(m, 'decision_function'):
        d = m.decision_function(Xt)
        return d if d.ndim == 2 else np.stack([-d, d], axis=1)
    return None


# --- metrics --- #

def regression_metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict:
    from scipy.stats import pearsonr, spearmanr
    from sklearn.metrics import mean_squared_error, r2_score
    out = {'r2': np.nan, 'pearson_r': np.nan, 'spearman_r': np.nan, 'rmse': np.nan,
           'mean_obs': float(np.mean(y_true)) if len(y_true) else np.nan}
    if len(y_true) < 3:
        return out
    out['rmse'] = float(np.sqrt(mean_squared_error(y_true, y_pred)))
    if np.std(y_true) > 0:
        out['r2'] = float(r2_score(y_true, y_pred))
        if np.std(y_pred) > 0:
            out['pearson_r'] = float(pearsonr(y_true, y_pred)[0])
            out['spearman_r'] = float(spearmanr(y_true, y_pred)[0])
    return out


def classification_metrics(y_true, y_pred, classes) -> dict:
    from sklearn.metrics import accuracy_score, balanced_accuracy_score, confusion_matrix, f1_score
    return {
        'macro_f1': float(f1_score(y_true, y_pred, average='macro', labels=classes, zero_division=0)),
        'balanced_accuracy': float(balanced_accuracy_score(y_true, y_pred)) if len(set(y_true)) > 1 else np.nan,
        'accuracy': float(accuracy_score(y_true, y_pred)),
        'per_class_f1': dict(zip(classes, map(float, f1_score(y_true, y_pred, average=None, labels=classes,
                                                                 zero_division=0)))),
        'confusion_matrix': confusion_matrix(y_true, y_pred, labels=classes).tolist(),
    }


def jsonable(o):
    return json.loads(json.dumps(o, default=lambda x: x.item() if hasattr(x, 'item') else str(x)))
