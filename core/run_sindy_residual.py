"""Per-variable local SINDy for Lorenz-96 residuals.

Usage (called by rsindy_identify_structure.m):
    python run_sindy_residual.py input.mat output.mat

For each grid point i, the residual r_i is regressed by STLSQ on a
polynomial library of the local states x_{i-r}, ..., x_{i+r}. The local
coefficients are written into the columns of the global library.
"""

import re
import sys
import warnings
from collections import defaultdict

import numpy as np
import pysindy as ps
from scipy.io import loadmat, savemat

warnings.filterwarnings('ignore', category=RuntimeWarning, module=r'sklearn\..*')

input_path, output_path = sys.argv[1], sys.argv[2]

data = loadmat(input_path)
x = data['input_x_obs']
residual = data['input_residual']
threshold = float(data['input_threshold'][0, 0])
alpha = float(data['input_alpha'][0, 0])
local_radius = int(data['input_local_radius'][0, 0])
poly_degree = int(data['input_poly_degree'][0, 0])

Nt, Nx = x.shape


def get_local_indices(i, r, n):
    seen = set()
    return [gi for k in range(-r, r + 1)
            for gi in [(i + k) % n]
            if gi not in seen and not seen.add(gi)]


_FEAT_TOKEN_RE = re.compile(r'x(\d+)(?:\^(\d+))?$')


def remap_feature_name(local_name, idx_map):
    """Convert a PySINDy local feature name (e.g. 'x0 x1', 'x2^2', '1')
    into the global feature name by replacing local index k with idx_map[k].
    Tokens are re-sorted and combined to PySINDy's canonical form (indices
    ascending, repeated indices fused into '^p')."""
    if local_name == '1':
        return '1'

    combined = defaultdict(int)
    for token in local_name.split(' '):
        m = _FEAT_TOKEN_RE.match(token)
        if m is None:
            raise ValueError(f'Unexpected feature token: {token!r}')
        local_i = int(m.group(1))
        power   = int(m.group(2)) if m.group(2) else 1
        combined[idx_map[local_i]] += power

    parts = []
    for gi, pw in sorted(combined.items()):
        parts.append(f'x{gi}' if pw == 1 else f'x{gi}^{pw}')
    return ' '.join(parts)


# Global feature list (MATLAB output format)
global_lib = ps.PolynomialLibrary(degree=poly_degree)
global_lib.fit(x)
global_features = global_lib.get_feature_names()
feat_to_col = {name: j for j, name in enumerate(global_features)}
n_global = len(global_features)

coeffs = np.zeros((Nx, n_global))

for i in range(Nx):
    idx_map = get_local_indices(i, local_radius, Nx)
    x_local = x[:, idx_map]
    y_local = residual[:, i]

    lib = ps.PolynomialLibrary(degree=poly_degree)
    lib.fit(x_local)
    Theta = lib.transform(x_local)
    local_feats = lib.get_feature_names()

    opt = ps.STLSQ(threshold=threshold, alpha=alpha)
    opt.fit(Theta, y_local.reshape(-1, 1))
    local_coef = np.asarray(opt.coef_).ravel()

    for j, local_feat in enumerate(local_feats):
        global_feat = remap_feature_name(local_feat, idx_map)
        coeffs[i, feat_to_col[global_feat]] = local_coef[j]

savemat(output_path, {'coeffs': coeffs, 'features': global_features})
