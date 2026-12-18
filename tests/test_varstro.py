"""Tests for src/varstro.py (synthetic data only)."""
import os
import sys

import numpy as np
import pytest
from scipy import stats

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import varstro as vs  # noqa: E402

NOISE1 = lambda g: 1.0  # 1 mas per transit, independent of G


def _fit(sim, **kw):
    return vs.fit_linear(sim["t"], sim["psi"], sim["pf"], sim["w"], sim["sig"],
                         sim["flux"], sim["flux_err"], **kw)


def _args(sim):
    return sim["t"], sim["psi"], sim["pf"], sim["w"], sim["sig"]


def test_sampling_shape():
    s = vs.make_sampling(80, rng=1)
    assert s["t"].size == s["psi"].size == s["pf"].size == 80
    assert 4.5 < np.ptp(s["t"]) <= 5.6
    assert 12 <= vs.cluster_ids(s["t"]).max() + 1 <= 40
    assert np.all(np.abs(s["pf"]) <= 1.0 + 1e-9)


def test_batch_matches_full_fit():
    sim = vs.simulate_pair(100, 30, 0.5, al_noise=NOISE1, rng=3)
    fit = _fit(sim)
    d, c0 = vs.dchi2_batch(*_args(sim), fit["x"])
    assert d[0] == pytest.approx(fit["dchi2"], rel=1e-8)
    assert c0 == pytest.approx(fit["chi2_0"], rel=1e-8)
    assert vs.f_stat(d[0], c0, 80) == pytest.approx(fit["F"], rel=1e-8)
    assert vs.detection_stat(sim) == pytest.approx(fit["F"], rel=1e-8)


def test_recovers_injected_vim_without_bias():
    rng = np.random.default_rng(11)
    pulls, amps, pas = [], [], []
    for _ in range(400):
        sim = vs.simulate_pair(100.0, 60.0, 0.5, sigma_a_mag=0.15, al_noise=NOISE1,
                               flux_err_frac=0.0, pm=(0.3, -0.2), plx=0.1, rng=rng)
        f = _fit(sim)
        # with noise-free fluxes the model is exact with v = d * F_B / Fbar
        pulls.append([(f["vx"] - sim["v_true"][0]) / f["vx_err"],
                      (f["vy"] - sim["v_true"][1]) / f["vy_err"]])
        amps.append(f["vim_amp"] / np.hypot(*sim["v_true"]))
        pas.append(f["vim_pa_deg"])
    pulls = np.array(pulls)
    assert np.all(np.abs(pulls.mean(0)) < 3.5 / np.sqrt(len(pulls)))   # no bias
    assert np.all(np.abs(pulls.std(0) - 1.0) < 0.12)                    # honest errors
    assert abs(np.mean(amps) - 1.0) < 0.03
    assert abs(np.mean(pas) - 60.0) < 1.5
    # sign convention: v points from the variable (A) to the constant (B) source
    # (|v| = sep * F_B / Fbar; Fbar of one realised light curve scatters by a few %)
    assert np.hypot(*sim["v_true"]) == pytest.approx(100.0 / 3.0, rel=0.15)
    assert np.degrees(np.arctan2(*sim["v_true"])) == pytest.approx(60.0)


def test_dchi2_is_chi2_2_under_null():
    rng = np.random.default_rng(5)
    d, pF = [], []
    for _ in range(1500):
        sim = vs.simulate_pair(0.0, 0.0, 1.0, sigma_a_mag=0.2, al_noise=NOISE1, rng=rng)
        f = _fit(sim, fit_jitter=False)
        d.append(f["dchi2"])
        pF.append(f["p_F"])
    assert stats.kstest(d, "chi2", args=(2,)).pvalue > 0.01
    assert stats.kstest(pF, "uniform").pvalue > 0.01
    assert abs(np.mean(np.array(d) > stats.chi2.isf(0.05, 2)) - 0.05) < 0.02


def test_error_inflation_keeps_calibration_when_errors_underestimated():
    rng = np.random.default_rng(6)
    pchi, pF, pjit, jit, scale = [], [], [], [], []
    for _ in range(800):
        sim = vs.simulate_pair(0.0, 0.0, 1.0, sigma_a_mag=0.2, al_noise=NOISE1,
                               err_misestimate=2.0, rng=rng)
        f = _fit(sim)
        pchi.append(f["p_chi2"]); pF.append(f["p_F"]); pjit.append(f["p_jit"])
        jit.append(f["jitter"]); scale.append(f["err_scale"])
    assert np.mean(np.array(pchi) < 0.01) > 0.10          # naive test badly wrong
    assert stats.kstest(pF, "uniform").pvalue > 0.01      # F test exact
    assert stats.kstest(pjit, "uniform").pvalue > 0.01    # jitter version fine too
    assert np.median(scale) == pytest.approx(2.0, abs=0.1)
    assert np.median(jit) == pytest.approx(np.sqrt(3.0), abs=0.15)  # sqrt(2^2 - 1^2)


def test_shuffle_pvalues_uniform_under_null():
    rng = np.random.default_rng(7)
    pp, ps = [], []
    for _ in range(500):
        sim = vs.simulate_pair(0.0, 0.0, 1.0, sigma_a_mag=0.2, al_noise=NOISE1,
                               err_misestimate=1.7, rng=rng)
        a = _args(sim) + (sim["flux"],)
        pp.append(vs.null_shuffle(*a, n=199, mode="permute", rng=rng)["p_value"])
        ps.append(vs.null_shuffle(*a, n=10**6, mode="shift", min_shift=5, rng=rng)["p_value"])
    assert stats.kstest(pp, "uniform").pvalue > 0.01
    assert stats.kstest(ps, "uniform").pvalue > 0.01
    assert abs(np.mean(np.array(pp) <= 0.05) - 0.05) < 0.03


def test_shuffle_and_drw_nulls_detect_real_pair():
    sim = vs.simulate_pair(200.0, 120.0, 1.0, sigma_a_mag=0.2, al_noise=NOISE1, rng=21)
    a = _args(sim)
    assert vs.null_shuffle(*a, sim["flux"], n=499, rng=1)["p_value"] == pytest.approx(1 / 500)
    r = vs.null_drw(*a, sim["flux"], sim["flux_err"], n=300, rng=2)
    assert r["p_value"] == pytest.approx(1 / 301)
    assert 0.05 < r["sigma_mag"] < 0.3 and r["tau"] > 0.05


def test_drw_surrogate_null_uniform_under_null():
    rng = np.random.default_rng(8)
    p = []
    for _ in range(300):
        sim = vs.simulate_pair(0.0, 0.0, 1.0, sigma_a_mag=0.2, al_noise=NOISE1, rng=rng)
        p.append(vs.null_drw(*_args(sim), sim["flux"], sim["flux_err"], n=199,
                             tau=1.0, sigma_mag=0.1, rng=rng)["p_value"])
    assert stats.kstest(p, "uniform").pvalue > 0.01


def test_m0_recovers_proper_motion_and_parallax():
    rng = np.random.default_rng(9)
    truth = np.array([1.5, -2.0, 3.0, -1.2, 0.8])
    pulls = []
    for _ in range(300):
        sim = vs.simulate_pair(0.0, 0.0, 0.0, sigma_a_mag=0.2, al_noise=NOISE1,
                               ref_offset=truth[:2], pm=truth[2:4], plx=truth[4], rng=rng)
        f = _fit(sim, fit_jitter=False)
        pulls.append((f["p0"] - truth) / np.sqrt(np.diag(f["cov0"])))
    pulls = np.array(pulls)
    assert np.all(np.abs(pulls.mean(0)) < 3.5 / np.sqrt(len(pulls)))
    assert np.all(np.abs(pulls.std(0) - 1.0) < 0.15)
    assert f["chi2_0"] / f["dof0"] == pytest.approx(1.0, abs=0.5)
    assert np.all(np.sqrt(np.diag(f["cov0"]))[2:] < 0.5)   # mas/yr, mas: well constrained


def test_both_components_variable_gives_reduced_signal():
    rng = np.random.default_rng(10)
    kw = dict(al_noise=lambda g: 0.3, flux_err_frac=0.0, n_transits=100)
    # project the fitted vector on the A->B direction (PA = 40 deg)
    u = np.array([np.sin(np.radians(40.0)), np.cos(np.radians(40.0))])

    def mean_proj(q, sa, sb, n=500):
        out = []
        for _ in range(n):
            sim = vs.simulate_pair(100.0, 40.0, q, sigma_a_mag=sa, sigma_b_mag=sb, rng=rng, **kw)
            f = _fit(sim, fit_jitter=False)
            out.append(f["vx"] * u[0] + f["vy"] * u[1])
        return np.mean(out), np.std(out) / np.sqrt(n), sim["v_expected"] @ u

    one, e1, exp1 = mean_proj(0.5, 0.05, 0.0)
    two, e2, exp2 = mean_proj(0.5, 0.05, 0.05)
    eq, e3, exp3 = mean_proj(1.0, 0.05, 0.05)
    assert exp1 == pytest.approx(100.0 / 3.0)
    assert exp2 == pytest.approx(100.0 * (2 / 9) * (1 / 3) / (5 / 9))   # 13.33 mas
    assert exp3 == pytest.approx(0.0, abs=1e-12)
    assert one == pytest.approx(exp1, abs=max(4 * e1, 0.5))
    assert two == pytest.approx(exp2, abs=max(4 * e2, 1.0))
    assert eq == pytest.approx(0.0, abs=max(4 * e3, 1.0))
    assert two < 0.6 * one
    # only B variable: vector flips and has length sep * f_A
    assert vs.expected_vim(100, 40, 0.5, 0.0, 0.1) @ u == pytest.approx(-200.0 / 3.0)


def test_flux_noise_attenuates_and_smoothing_helps():
    rng = np.random.default_rng(12)
    u = np.array([np.sin(np.radians(200.0)), np.cos(np.radians(200.0))])
    raw, drw_, clu = [], [], []
    for _ in range(300):
        sim = vs.simulate_pair(150.0, 200.0, 1.0, sigma_a_mag=0.1, al_noise=NOISE1,
                               flux_err_frac=0.04, rng=rng)
        vt = sim["v_true"] @ u
        for store, sm in ((raw, None), (drw_, "drw"), (clu, "cluster")):
            f = _fit(sim, smooth=sm, fit_jitter=False)
            store.append((f["vx"] * u[0] + f["vy"] * u[1]) / vt)
    # medians: when a noisy light curve shows no significant variability the
    # Wiener-filtered regressor is ~constant and v_hat is unconstrained (heavy tail)
    raw, drw_, clu = np.median(raw), np.median(drw_), np.median(clu)
    assert raw < 0.75                      # errors-in-variables attenuation
    assert raw < clu < 1.05                # cluster means reduce it
    assert 0.88 < drw_ < 1.10              # Wiener-filtered regressor ~unbiased


def test_robust_fit_resists_outliers():
    rng = np.random.default_rng(13)
    err = {None: [], "huber": [], "clip": []}
    for _ in range(150):
        sim = vs.simulate_pair(100.0, 300.0, 1.0, sigma_a_mag=0.2, al_noise=NOISE1,
                               flux_err_frac=0.0, outlier_frac=0.08, outlier_scale=15.0, rng=rng)
        for k in err:
            f = _fit(sim, robust=k, fit_jitter=False)
            err[k].append(np.hypot(f["vx"] - sim["v_true"][0], f["vy"] - sim["v_true"][1]))
    rms = {k: np.sqrt(np.mean(np.square(v))) for k, v in err.items()}
    assert rms["huber"] < 0.6 * rms[None]
    assert rms["clip"] < 0.6 * rms[None]
    assert f["n_used"] < 80 and np.all((f["weights"] == 0) | (f["weights"] == 1))


def test_injection_recovery():
    kw = dict(sigma_a_mag=0.2, al_noise=NOISE1, n_transits=80)
    easy = vs.injection_recovery(200.0, flux_ratio=1.0, n_inj=100, n_null=1500, rng=14, **kw)
    assert easy["pdet"] > 0.95
    assert easy["threshold"] == pytest.approx(easy["threshold_analytic"], rel=0.25)
    assert easy["far_null_at_analytic"] == pytest.approx(0.01, abs=0.008)
    none = vs.injection_recovery(0.0, flux_ratio=1.0, n_inj=1000, null_stats=easy["stats_null"],
                                 rng=15, **kw)
    assert none["pdet"] < 0.03                         # false-alarm rate ~1 %
    hard = vs.injection_recovery(20.0, flux_ratio=0.1, n_inj=200, null_stats=easy["stats_null"],
                                 al_noise=lambda g: 4.0, sigma_a_mag=0.1, rng=16)
    assert hard["pdet"] < 0.2
