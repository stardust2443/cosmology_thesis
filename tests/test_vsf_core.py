"""Light checks of the pure-Python pieces of the thesis pipeline (no CosmoBolognaLib needed)."""
import glob
import os

import numpy as np
import pandas as pd
import pytest

from _vsf_plot_utils import fit_loglog_poly
from bin_v4_cleaned_to_vsf import DLNR, EDGES, V_EFF, bin_radii
from vsf_model import get_theoretical_vsf, svdw_multiplicity

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CATALOGUES = sorted(glob.glob(os.path.join(REPO, "void_analysis", "data", "cleaned", "*", "*.csv")))


def test_svdw_multiplicity_positive_and_finite():
    sigma = np.linspace(0.2, 3.0, 50)
    f = svdw_multiplicity(sigma)
    assert np.all(np.isfinite(f))
    assert np.all(f > 0)


def test_vdn_vsf_positive_and_decreasing():
    R = np.linspace(3.0, 20.0, 30)
    vsf = get_theoretical_vsf(R, omega_m=0.3186, sigma8=0.828)
    assert np.all(vsf > 0)
    assert np.all(np.diff(vsf) < 0)


def test_vdn_vsf_grows_with_sigma8_at_large_radius():
    R = np.array([15.0])
    low = get_theoretical_vsf(R, omega_m=0.3186, sigma8=0.75)
    high = get_theoretical_vsf(R, omega_m=0.3186, sigma8=0.90)
    assert high[0] > low[0]


def test_fit_loglog_poly_recovers_power_law():
    R = np.geomspace(3.0, 20.0, 12)
    vsf = 1e-3 * R ** -2.5
    model = fit_loglog_poly(R, vsf, degree=1)
    np.testing.assert_allclose(model(R), vsf, rtol=1e-10)


def test_bin_radii_counts_and_poisson_errors():
    rng = np.random.default_rng(1)
    radii = rng.uniform(EDGES[0], EDGES[-1], 1000)
    counts, dn, err = bin_radii(radii)
    assert counts.sum() == 1000
    np.testing.assert_allclose(dn, counts / (V_EFF * DLNR))
    np.testing.assert_allclose(err, np.sqrt(counts) / (V_EFF * DLNR))


def test_committed_catalogues_found():
    assert len(CATALOGUES) == 8


@pytest.mark.parametrize("path", CATALOGUES, ids=os.path.basename)
def test_committed_catalogue_is_well_formed(path):
    df = pd.read_csv(path)
    assert {"x", "y", "z", "radius"} <= set(df.columns)
    assert len(df) > 1000
    assert not df.isna().any().any()
    assert (df["radius"] > 0).all()
