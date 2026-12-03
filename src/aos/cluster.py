import numpy as np
from joblib import Parallel, delayed
from sklearn.cluster import KMeans


def standardise(X):
    """Rows centred and scaled to unit variance."""
    return (X - X.mean(axis=1, keepdims=True)) / (X.std(axis=1, keepdims=True) + 1e-8)


def elbow(ks, inertias):
    """The k furthest from the line through the first and last (k, inertia)."""
    (x1, y1), (x2, y2) = (ks[0], inertias[0]), (ks[-1], inertias[-1])
    return ks[np.argmax(np.abs((x2 - x1) * (np.asarray(inertias) - y1) - (y2 - y1) * (np.asarray(ks) - x1)))]


def kmeans(X, threads=1, k_max=20):
    """k-means labels of the rows of X, k (2 .. k_max - 1) at the elbow of the inertia. One cluster below 3 rows."""
    if len(X) < 3:
        return np.zeros(len(X), int)
    ks = list(range(2, min(k_max, len(X))))
    fits = Parallel(n_jobs=threads)(delayed(KMeans(k, n_init=50, random_state=1337).fit)(X) for k in ks)
    k = elbow(ks, [f.inertia_ for f in fits])
    print(f"Selected K = {k}")
    return fits[ks.index(k)].labels_
