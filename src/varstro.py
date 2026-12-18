"""Varstrometry statistics for unresolved quasar pairs in Gaia epoch astrometry.

Physics
-------
Two unresolved point sources A (variable) and B (constant flux F_B) separated
by the sky vector d (from A to B).  The photocentre is the flux-weighted mean,

    photocentre - x_A = d * F_B / F_tot(t)            (exactly linear in 1/F_tot)

Gaia measures only the along-scan (AL) coordinate per transit.

Conventions (used everywhere in this module)
--------------------------------------------
* Sky offsets are (x, y) = (East, North) = (Delta alpha*, Delta delta) in mas,
  alpha* = alpha cos(delta).
* psi is the scan position angle in radians, measured from North through East,
  so the AL abscissa of an offset (x, y) is  w = x sin(psi) + y cos(psi).
* t is in years from the reference epoch, pf is the AL parallax factor
  (d w / d parallax), w and sig are in mas.
* Fbar is the arithmetic mean of the flux series used as regressor.
* The VIM vector is v = (vx, vy) = d * F_B / Fbar  [mas], with the regressor
  x_i = Fbar / F_i - 1.  v points FROM the variable component TOWARDS the
  constant (less variable) one: when the blend fades (x > 0) the photocentre
  moves along +v.  |v| = separation * F_B / Fbar.
* Position angle of v: PA = atan2(vx, vy), degrees East of North, in [0, 360).
  If the variable component is B instead of A the PA flips by 180 deg.
* A constant added to x is absorbed by (da, dd): only the reference position
  depends on the choice of Fbar, and v scales in proportion to Fbar.

Models
------
M0: w = (da + mu_a t) sin psi + (dd + mu_d t) cos psi + plx * pf
M1: M0 + (vx sin psi + vy cos psi) * (Fbar / F_i - 1)
Parameter order: PARAMS1 = (da, dd, mu_a, mu_d, plx, vx, vy).

Errors in variables (flux noise)
--------------------------------
The regressor x = Fbar/F - 1 is built from measured fluxes.  Independent flux
noise of fractional rms e adds variance ~e^2 to x, so the least-squares slope
is attenuated:  E[v_hat] ~ lambda * v,  lambda = var(x_true) / (var(x_true) +
e^2) < 1.  Both components of v shrink by the same factor, so the PA stays
unbiased while the amplitude (hence the inferred separation * flux fraction) is
biased LOW; the formal errors do not include this.  The test statistic stays
valid under the null (a noisy regressor is still unrelated to the astrometry),
only power is lost.  Use smooth="drw" or "cluster" to replace F by a smoothed
light curve E[F_true | data], which removes most of the attenuation
(regression calibration).  Flux noise that is CORRELATED with the AL error
(e.g. scan-angle-dependent flux loss and centroid shift in a marginally
resolved pair) is not a bias towards zero but a source of false signals; that
cannot be fixed here and must be handled by the null tests and by cuts.
"""
from __future__ import annotations

import numpy as np
from scipy import linalg, optimize, stats

PARAMS0 = ("da", "dd", "mu_a", "mu_d", "plx")
PARAMS1 = PARAMS0 + ("vx", "vy")
_LN10_04 = 0.4 * np.log(10.0)
G_ZEROPOINT = 25.6874  # only used to give simulated fluxes Gaia-like units


# --------------------------------------------------------------------------
# small helpers
# --------------------------------------------------------------------------
def _arr(*a):
    return [np.asarray(v, dtype=float) for v in a]


def design_m0(t, psi, pf):
    """Design matrix of M0, columns in the order PARAMS0."""
    t, psi, pf = _arr(t, psi, pf)
    s, c = np.sin(psi), np.cos(psi)
    return np.column_stack([s, c, s * t, c * t, pf])


def design_m1(t, psi, pf, x):
    """Design matrix of M1, columns in the order PARAMS1."""
    psi, x = _arr(psi, x)
    return np.column_stack([design_m0(t, psi, pf), np.sin(psi) * x, np.cos(psi) * x])


def flux_regressor(flux, fbar=None):
    """x_i = Fbar / F_i - 1  (Fbar = mean flux unless given)."""
    flux = np.asarray(flux, dtype=float)
    if np.any(~np.isfinite(flux)) or np.any(flux <= 0):
        raise ValueError("fluxes must be finite and positive")
    fbar = float(np.mean(flux)) if fbar is None else float(fbar)
    return fbar / flux - 1.0, fbar


def _wls(A, y, sig):
    """Weighted least squares. Returns params, covariance, chi2."""
    Aw = A / sig[:, None]
    yw = y / sig
    q, r = np.linalg.qr(Aw)
    p = linalg.solve_triangular(r, q.T @ yw)
    rinv = linalg.solve_triangular(r, np.eye(r.shape[0]))
    res = yw - Aw @ p
    return p, rinv @ rinv.T, float(res @ res)


def dchi2_batch(t, psi, pf, w, sig, X):
    """Fast Delta chi2 (M0 -> M1) for many regressors at once.

    X has shape (K, N) (or (N,)): one regressor series per row.  Returns
    (dchi2[K], chi2_0).  Algebraically identical to two separate fits.
    """
    t, psi, pf, w, sig = _arr(t, psi, pf, w, sig)
    X = np.atleast_2d(np.asarray(X, dtype=float))
    q, _ = np.linalg.qr(design_m0(t, psi, pf) / sig[:, None])
    yw = w / sig
    r = yw - q @ (q.T @ yw)
    g1 = X * (np.sin(psi) / sig)
    g2 = X * (np.cos(psi) / sig)
    g1 = g1 - (g1 @ q) @ q.T
    g2 = g2 - (g2 @ q) @ q.T
    b1, b2 = g1 @ r, g2 @ r
    m11 = np.einsum("ij,ij->i", g1, g1)
    m22 = np.einsum("ij,ij->i", g2, g2)
    m12 = np.einsum("ij,ij->i", g1, g2)
    det = m11 * m22 - m12**2
    with np.errstate(divide="ignore", invalid="ignore"):
        d = (m22 * b1**2 - 2 * m12 * b1 * b2 + m11 * b2**2) / det
    return np.where(det > 1e-12 * m11 * m22, d, 0.0), float(r @ r)


def f_stat(dchi2, chi2_0, n, n_par=7):
    """F statistic for the 2 extra parameters; ~F(2, n - n_par) under the null
    for Gaussian errors known only up to a common scale factor."""
    return (dchi2 / 2.0) / ((chi2_0 - dchi2) / (n - n_par))


# --------------------------------------------------------------------------
# light-curve tools: DRW simulation, DRW fit, smoothing
# --------------------------------------------------------------------------
def drw(t, tau, sigma, rng=None, size=None):
    """Damped-random-walk series at times t (any order).

    sigma is the asymptotic rms (SF_inf = sqrt(2) sigma), tau the damping time
    in the units of t.  Exact conditional sampling.  Returns shape (N,) or
    (size, N).
    """
    rng = np.random.default_rng(rng)
    t = np.asarray(t, dtype=float)
    k = 1 if size is None else int(size)
    order = np.argsort(t)
    a = np.exp(-np.diff(t[order]) / tau)
    s = sigma * np.sqrt(1.0 - a**2)
    z = rng.standard_normal((k, t.size))
    m = np.empty_like(z)
    m[:, 0] = sigma * z[:, 0]
    for i in range(1, t.size):
        m[:, i] = a[i - 1] * m[:, i - 1] + s[i - 1] * z[:, i]
    out = np.empty_like(m)
    out[:, order] = m
    return out[0] if size is None else out


def fit_drw(t, y, yerr, tau_bounds=(0.01, 50.0)):
    """Maximum-likelihood DRW (tau, sigma) for a series y with errors yerr."""
    t, y, yerr = _arr(t, y, yerr)
    dt = np.abs(t[:, None] - t[None, :])
    one = np.ones_like(y)
    s0 = max(np.var(y) - np.mean(yerr**2), 1e-4 * np.var(y) + 1e-30)

    def nll(p):
        ls, lt = p
        lt = np.clip(lt, np.log(tau_bounds[0]), np.log(tau_bounds[1]))
        c = np.exp(2 * ls - dt / np.exp(lt)) + np.diag(yerr**2)
        try:
            cf = linalg.cho_factor(c, lower=True)
        except linalg.LinAlgError:
            return 1e30
        ci1 = linalg.cho_solve(cf, one)
        mu = (ci1 @ y) / (ci1 @ one)
        r = y - mu
        return 0.5 * r @ linalg.cho_solve(cf, r) + np.log(np.diag(cf[0])).sum()

    best = None
    for lt0 in np.log([0.1, 1.0, 5.0]):
        o = optimize.minimize(nll, [0.5 * np.log(s0), lt0], method="Nelder-Mead",
                              options={"xatol": 1e-3, "fatol": 1e-4, "maxiter": 400})
        if best is None or o.fun < best.fun:
            best = o
    tau = float(np.exp(np.clip(best.x[1], *np.log(tau_bounds))))
    return tau, float(np.exp(best.x[0]))


def cluster_ids(t, gap=2.0 / 365.25):
    """Group transits separated by less than `gap` (yr) into clusters."""
    t = np.asarray(t, dtype=float)
    order = np.argsort(t)
    ids = np.empty(t.size, dtype=int)
    ids[order] = np.concatenate([[0], np.cumsum(np.diff(t[order]) > gap)])
    return ids


def smooth_flux(t, flux, flux_err, method="drw", tau=None, sigma=None, gap=2.0 / 365.25):
    """Noise-suppressed light curve to use as regressor instead of raw fluxes.

    method="drw": Wiener filter (posterior mean) under a DRW prior with damping
        time `tau` [yr] and rms `sigma` [flux units]; whichever is None is
        taken from a maximum-likelihood DRW fit of the fluxes (fit_drw).  This
        estimates E[F_true | data], whose use as regressor is unbiased when
        the prior is right (regression calibration).  If the data show no
        significant variability the result is nearly constant and the VIM
        vector is then unconstrained (huge formal errors), as it should be.
    method="cluster": inverse-variance mean of the fluxes within each cluster
        of transits closer than `gap` yr (quasars barely vary within days).
        Model-free, but only removes part of the attenuation.
    """
    t, flux, flux_err = _arr(t, flux, flux_err)
    flux_err = np.broadcast_to(flux_err, flux.shape)
    if method == "cluster":
        ids = cluster_ids(t, gap)
        wt = 1.0 / flux_err**2
        return (np.bincount(ids, wt * flux) / np.bincount(ids, wt))[ids]
    if method != "drw":
        raise ValueError(f"unknown smoothing method {method!r}")
    if tau is None or sigma is None:
        scale = np.mean(flux)                      # fit in units of the mean flux
        tf, sf = fit_drw(t, flux / scale, flux_err / scale)
        tau = tf if tau is None else tau
        sigma = sf * scale if sigma is None else sigma
    sigma = max(sigma, 1e-3 * np.median(flux_err))   # keep the regressor non-constant
    S = sigma**2 * np.exp(-np.abs(t[:, None] - t[None, :]) / tau)
    C = S + np.diag(flux_err**2)
    ci1 = np.linalg.solve(C, np.ones_like(flux))
    mu = (ci1 @ flux) / ci1.sum()                  # GLS mean
    return mu + S @ np.linalg.solve(C, flux - mu)


def _make_regressor(t, flux, flux_err, regressor, fbar, smooth, smooth_kw):
    if regressor is not None:
        return np.asarray(regressor, dtype=float), (np.nan if fbar is None else fbar)
    if flux is None:
        raise ValueError("give flux or regressor")
    f = np.asarray(flux, dtype=float)
    if smooth:
        if flux_err is None:
            raise ValueError("smoothing needs flux_err")
        f = smooth_flux(t, f, flux_err, method=smooth, **(smooth_kw or {}))
    return flux_regressor(f, fbar)


# --------------------------------------------------------------------------
# 1 + 2. the fit
# --------------------------------------------------------------------------
def _vim_summary(p, cov, prefix=""):
    vx, vy = p[5], p[6]
    c = cov[5:7, 5:7]
    amp = float(np.hypot(vx, vy))
    if amp > 0:
        ja = np.array([vx, vy]) / amp
        jp = np.array([vy, -vx]) / amp**2
        amp_err = float(np.sqrt(ja @ c @ ja))
        pa_err = float(min(np.degrees(np.sqrt(jp @ c @ jp)), 180.0 / np.sqrt(3.0)))
    else:
        amp_err, pa_err = float(np.sqrt(np.trace(c) / 2)), 180.0 / np.sqrt(3.0)
    return {
        prefix + "vx": float(vx), prefix + "vy": float(vy),
        prefix + "vx_err": float(np.sqrt(c[0, 0])), prefix + "vy_err": float(np.sqrt(c[1, 1])),
        prefix + "cov_v": c,
        prefix + "vim_amp": amp, prefix + "vim_amp_err": amp_err,
        # |v| is positively biased at low S/N (Rice); crude debiasing:
        prefix + "vim_amp_debiased": float(np.sqrt(max(amp**2 - np.trace(c), 0.0))),
        prefix + "vim_pa_deg": float(np.degrees(np.arctan2(vx, vy)) % 360.0),
        prefix + "vim_pa_err_deg": pa_err,
    }


def _robust_weights(A1, y, sig, method, huber_k, clip_sigma, max_iter):
    """IRLS weights from M1 residuals (scale = max(1, MAD) of residual/sig)."""
    wt = np.ones_like(y)
    for _ in range(max_iter):
        m = wt > 0
        p, _, _ = _wls(A1[m], y[m], sig[m] / np.sqrt(wt[m]))
        r = (y - A1 @ p) / sig
        s = max(1.0, 1.4826 * np.median(np.abs(r[m] - np.median(r[m]))))
        a = np.abs(r) / s
        if method == "huber":
            new = np.minimum(1.0, huber_k / np.maximum(a, 1e-300))
        elif method == "clip":
            new = (a <= clip_sigma).astype(float)
        else:
            raise ValueError(f"unknown robust method {method!r}")
        if np.allclose(new, wt, atol=1e-5):
            wt = new
            break
        wt = new
    return wt


def fit_linear(t, psi, pf, w, sig, flux=None, flux_err=None, *, regressor=None,
               fbar=None, smooth=None, smooth_kw=None, robust=None, huber_k=1.345,
               clip_sigma=4.0, max_iter=50, fit_jitter=True):
    """Weighted linear least-squares fit of M0 and M1 to AL epoch astrometry.

    M0: w = (da + mu_a t) sin psi + (dd + mu_d t) cos psi + plx * pf
    M1: M0 + (vx sin psi + vy cos psi) * (Fbar / F_i - 1)

    Sign and angle conventions (see module docstring): offsets are (East,
    North) in mas; psi [rad] is the scan position angle from North through
    East, so w = dE sin psi + dN cos psi; t in yr from the reference epoch.
    The VIM vector v = (vx, vy) = d * F_B / Fbar [mas] points from the variable
    component towards the constant one, d being the separation vector and Fbar
    the mean total flux; its position angle is atan2(vx, vy) in degrees East of
    North.  A positive regressor (blend fainter than average) displaces the
    photocentre along +v.

    Parameters
    ----------
    t, psi, pf, w, sig : arrays (N,)  epoch [yr], scan angle [rad], AL parallax
        factor, AL position [mas], AL error [mas].
    flux, flux_err : arrays (N,)  total (blended) flux per transit and its
        error (any linear unit).  flux_err is only needed for smoothing.
    regressor : optional array (N,) used directly as x_i instead of Fbar/F-1.
    smooth : None | "drw" | "cluster"  replace the fluxes by a noise-suppressed
        light curve (see smooth_flux) to limit errors-in-variables attenuation.
    robust : None | "huber" | "clip"  down-weight (Huber IRLS, tuning constant
        huber_k) or reject (|r| > clip_sigma) outliers.  Weights are derived
        from the M1 residuals and then held fixed for both models so that the
        models stay nested.  Under Huber weighting chi2 is no longer exactly
        chi2-distributed: prefer p_F or the shuffle null for significance.
    fit_jitter : also fit an extra AL noise term added in quadrature.

    Returns
    -------
    dict with
      p0, cov0, chi2_0, dof0        M0 parameters (order PARAMS0), covariance
      p1, cov1, chi2_1, dof1        M1 parameters (order PARAMS1), covariance
      dchi2, p_chi2                 chi2_0 - chi2_1 and its chi2(2) p-value
      vx, vy, vx_err, vy_err, cov_v, vim_amp, vim_amp_err, vim_amp_debiased,
      vim_pa_deg, vim_pa_err_deg    VIM vector, formal errors
      err_scale, F, p_F, cov1_scaled   multiplicative error inflation
                                    sqrt(chi2_1/dof1); F ~ F(2, dof1) test,
                                    exact for a common unknown error scale
      jitter, chi2_0_jit, chi2_1_jit, dchi2_jit, p_jit, p1_jit, cov1_jit and
      jit_vx ... jit_vim_pa_err_deg  additive jitter [mas] chosen so that
                                    chi2_1 = dof1 (0 if already below; errors
                                    are never deflated, so p_jit is slightly
                                    conservative when the errors are right)
      x, fbar, weights, n_used      regressor, mean flux, robust weights
    """
    t, psi, pf, w, sig = _arr(t, psi, pf, w, sig)
    x, fbar = _make_regressor(t, flux, flux_err, regressor, fbar, smooth, smooth_kw)
    if np.ptp(x) <= 1e-12 * max(1.0, np.max(np.abs(x))):
        raise ValueError("flux regressor is constant: the VIM vector is undefined")
    A0, A1 = design_m0(t, psi, pf), design_m1(t, psi, pf, x)
    n = w.size

    wt = np.ones(n)
    if robust:
        wt = _robust_weights(A1, w, sig, robust, huber_k, clip_sigma, max_iter)
    m = wt > 0
    n_used = int(m.sum())
    if n_used <= len(PARAMS1):
        raise ValueError("not enough transits for a 7-parameter fit")
    A0, A1, y, sg, wm = A0[m], A1[m], w[m], sig[m], wt[m]

    def both(extra_var=0.0):
        se = np.sqrt((sg**2 + extra_var) / wm)
        return _wls(A0, y, se), _wls(A1, y, se)

    (p0, cov0, chi2_0), (p1, cov1, chi2_1) = both()
    dof0, dof1 = n_used - 5, n_used - 7
    dchi2 = chi2_0 - chi2_1
    out = {
        "names0": PARAMS0, "names1": PARAMS1,
        "p0": p0, "cov0": cov0, "chi2_0": chi2_0, "dof0": dof0,
        "p1": p1, "cov1": cov1, "chi2_1": chi2_1, "dof1": dof1,
        "dchi2": dchi2, "p_chi2": float(stats.chi2.sf(max(dchi2, 0.0), 2)),
        "x": x, "fbar": fbar, "weights": wt, "n_used": n_used,
    }
    out.update(_vim_summary(p1, cov1))

    # multiplicative error inflation -> F test
    scale2 = chi2_1 / dof1
    F = (dchi2 / 2.0) / scale2
    out.update(err_scale=float(np.sqrt(scale2)), F=float(F),
               p_F=float(stats.f.sf(max(F, 0.0), 2, dof1)), cov1_scaled=cov1 * scale2)

    # additive jitter: chi2_1(jitter) = dof1
    if fit_jitter:
        jit = 0.0
        if chi2_1 > dof1:
            f = lambda j: both(j * j)[1][2] - dof1
            hi = max(np.std(y), np.max(sg), 1e-6)
            while f(hi) > 0:
                hi *= 4.0
            jit = float(optimize.brentq(f, 0.0, hi, xtol=1e-6 * hi))
        (_, _, c0j), (p1j, cov1j, c1j) = both(jit * jit)
        dj = c0j - c1j
        pj = (stats.f.sf(max(dj, 0.0) / 2.0, 2, dof1) if jit > 0
              else stats.chi2.sf(max(dj, 0.0), 2))
        out.update(jitter=jit, chi2_0_jit=c0j, chi2_1_jit=c1j, dchi2_jit=dj,
                   p_jit=float(pj), p1_jit=p1j, cov1_jit=cov1j)
        out.update(_vim_summary(p1j, cov1j, prefix="jit_"))
    return out


# --------------------------------------------------------------------------
# 3. null calibration
# --------------------------------------------------------------------------
def _pvalue(obs, null):
    return float((1 + np.sum(null >= obs)) / (1 + null.size))


def null_shuffle(t, psi, pf, w, sig, flux=None, flux_err=None, *, n=999, mode="permute",
                 min_shift=1, regressor=None, smooth=None, smooth_kw=None,
                 weights=None, rng=None):
    """Flux-shuffle / time-shift null.

    The regressor series (after optional smoothing) is reassigned to transits
    while t, psi, pf, w, sig stay fixed, so the scan geometry and any
    astrometric systematics are preserved exactly.

    mode="permute": n random permutations of the flux values among transits.
    mode="shift":   circular shifts of the time-ordered series by k transits,
        min_shift <= k <= N - min_shift (all of them if n >= their number).
        This keeps the red-noise autocorrelation of the light curve, but there
        are only ~N distinct shifts, so p >= 1/(N - 2 min_shift + 2): with 80
        transits a 1 % threshold is just out of reach; use it as a check and
        "permute" or null_drw for deep thresholds.

    Delta chi2 is a monotonic function of the F statistic for fixed data, so
    the p-value is unchanged by any common rescaling of the errors.  `weights`
    (e.g. fit["weights"] from a robust fit) are held fixed.

    Returns dict(dchi2_obs, dchi2_null, p_value).
    """
    rng = np.random.default_rng(rng)
    t, psi, pf, w, sig = _arr(t, psi, pf, w, sig)
    x, _ = _make_regressor(t, flux, flux_err, regressor, None, smooth, smooth_kw)
    if weights is not None:
        m = np.asarray(weights) > 0
        sig = sig / np.sqrt(np.where(m, weights, 1.0))
        t, psi, pf, w, sig, x = (a[m] for a in (t, psi, pf, w, sig, x))
    nobs = x.size
    if mode == "permute":
        X = np.array([rng.permutation(x) for _ in range(n)])
    elif mode == "shift":
        order = np.argsort(t)
        ks = np.arange(min_shift, nobs - min_shift + 1)
        if n < ks.size:
            ks = rng.choice(ks, size=n, replace=False)
        X = np.empty((ks.size, nobs))
        for i, k in enumerate(ks):
            X[i, order] = np.roll(x[order], k)
    else:
        raise ValueError(f"unknown mode {mode!r}")
    d, _ = dchi2_batch(t, psi, pf, w, sig, np.vstack([x, X]))
    return {"dchi2_obs": float(d[0]), "dchi2_null": d[1:], "p_value": _pvalue(d[0], d[1:])}


def null_drw(t, psi, pf, w, sig, flux, flux_err, *, n=999, tau=None, sigma_mag=None,
             smooth=None, smooth_kw=None, rng=None):
    """Surrogate red-noise null.

    The measured light curve is replaced by n independent damped-random-walk
    light curves on the same time sampling (plus Gaussian flux noise of the
    quoted size), i.e. light curves with the right power spectrum and sampling
    that cannot know about the astrometry.  tau [yr] and sigma_mag (asymptotic
    rms in mag) default to a maximum-likelihood DRW fit of the data.

    Returns dict(dchi2_obs, dchi2_null, p_value, tau, sigma_mag).
    """
    rng = np.random.default_rng(rng)
    t, psi, pf, w, sig, flux = _arr(t, psi, pf, w, sig, flux)
    flux_err = np.broadcast_to(np.asarray(flux_err, dtype=float), flux.shape)
    fbar = flux.mean()
    if tau is None or sigma_mag is None:
        tf, sf = fit_drw(t, -2.5 * np.log10(flux / fbar), 2.5 / np.log(10) * flux_err / flux)
        tau = tf if tau is None else tau
        sigma_mag = sf if sigma_mag is None else sigma_mag
    fs = fbar * 10 ** (-0.4 * drw(t, tau, sigma_mag, rng, size=n))
    fs = fs + flux_err * rng.standard_normal(fs.shape)
    fs = np.maximum(fs, 1e-3 * fbar)
    rows = [flux] + list(fs)
    if smooth:
        kw = dict(smooth_kw or {})
        if smooth == "drw":          # fix the filter once, from the real data
            kw.setdefault("tau", tau)
            kw.setdefault("sigma", _LN10_04 * sigma_mag * fbar)
        rows = [smooth_flux(t, f, flux_err, method=smooth, **kw) for f in rows]
    X = np.array([flux_regressor(f)[0] for f in rows])
    d, _ = dchi2_batch(t, psi, pf, w, sig, X)
    return {"dchi2_obs": float(d[0]), "dchi2_null": d[1:], "p_value": _pvalue(d[0], d[1:]),
            "tau": float(tau), "sigma_mag": float(sigma_mag)}


# --------------------------------------------------------------------------
# 4. simulation and injection-recovery
# --------------------------------------------------------------------------
def al_noise_placeholder(g):
    """PLACEHOLDER per-transit AL noise [mas] vs G: a planning assumption, not
    a Gaia calibration.  Replace by the DR4 epoch-astrometry error model."""
    return np.hypot(0.1, 1.5 * 10 ** (0.25 * (np.asarray(g, dtype=float) - 20.0)))


def make_sampling(n_transits=80, span=5.5, rng=None, ecl_lon=None, ecl_lat=None):
    """Schematic Gaia-like sampling: n_transits over `span` yr in clusters.

    Clusters (visibility windows) are spread quasi-regularly over the mission;
    each holds 1-3 spin revolutions 6 h apart with one or both fields of view
    (106.5 min apart).  The scan angle is random per cluster with a small drift
    inside it.  The AL parallax factor is computed for a circular Earth orbit at
    a random (or given) ecliptic position, treating psi as measured in the
    ecliptic frame.  This is NOT the real scanning law (which ties psi to the
    Sun direction); pass real t, psi, pf from the epoch data when available.

    Returns dict(t [yr, centred on 0], psi [rad], pf).
    """
    rng = np.random.default_rng(rng)
    n_cl = max(int(round(n_transits / 3.9)), 2)
    while True:
        tc = (np.arange(n_cl) + rng.uniform(0.05, 0.95, n_cl)) * span / n_cl
        ts, ps = [], []
        for t0 in tc:
            psi0 = rng.uniform(0, 2 * np.pi)
            for rev in range(rng.integers(1, 4)):
                for fov in range(rng.integers(1, 3)):
                    dt_day = rev * 0.25 + fov * 106.5 / 1440.0
                    ts.append(t0 + dt_day / 365.25)
                    ps.append(psi0 + np.radians(4.0) * dt_day / 0.25 + rng.normal(0, 0.01))
        if len(ts) >= n_transits:
            break
        n_cl += 1
    keep = np.sort(rng.choice(len(ts), n_transits, replace=False))
    t = np.array(ts)[keep] - span / 2.0
    psi = np.mod(np.array(ps)[keep], 2 * np.pi)
    lon = rng.uniform(0, 2 * np.pi) if ecl_lon is None else ecl_lon
    lat = np.arcsin(rng.uniform(-1, 1)) if ecl_lat is None else ecl_lat
    lsun = 2 * np.pi * t + rng.uniform(0, 2 * np.pi) * (ecl_lon is None)
    pf = (-np.sin(lon - lsun)) * np.sin(psi) + (-np.sin(lat) * np.cos(lon - lsun)) * np.cos(psi)
    return {"t": t, "psi": psi, "pf": pf}


def expected_vim(sep_mas, pa_deg, flux_ratio, frac_rms_a, frac_rms_b=0.0):
    """Expected fitted VIM vector (vx, vy) [mas] for small, mutually
    independent variability of both components (first order in the amplitudes).

    flux_ratio = F_B / F_A (means); frac_rms_* are fractional flux rms values
    (= 0.921 * rms in mag).  With f_A, f_B the mean flux fractions,

        v = d * f_A f_B (f_A s_A^2 - f_B s_B^2) / (f_A^2 s_A^2 + f_B^2 s_B^2)

    which is d * f_B when only A varies, -d * f_A when only B varies, and zero
    for equal fluxes and equal variability (the signal then only appears as
    excess astrometric noise).
    """
    fb = flux_ratio / (1.0 + flux_ratio)
    fa = 1.0 - fb
    va, vb = frac_rms_a**2, frac_rms_b**2
    k = fa * fb * (fa * va - fb * vb) / (fa**2 * va + fb**2 * vb)
    pa = np.radians(pa_deg)
    return sep_mas * k * np.array([np.sin(pa), np.cos(pa)])


def simulate_pair(sep_mas, pa_deg, flux_ratio, *, g_mag=19.5, sigma_a_mag=0.15,
                  sigma_b_mag=0.0, tau_a=1.0, tau_b=1.0, al_noise=None,
                  flux_err_frac=0.01, sampling=None, n_transits=80, span=5.5,
                  pm=(0.0, 0.0), plx=0.0, ref_offset=(0.0, 0.0), err_misestimate=1.0,
                  outlier_frac=0.0, outlier_scale=10.0, rng=None):
    """Synthetic AL transits and fluxes for an unresolved pair.

    sep_mas, pa_deg : separation and position angle (deg E of N) of B from A.
    flux_ratio      : mean F_B / F_A.  (sep_mas=0 or flux_ratio=0: single source.)
    g_mag           : mean G magnitude of the blend.
    sigma_*_mag, tau_* : DRW asymptotic rms [mag] and damping time [yr, observed
                      frame] of each component (0 = constant).
    al_noise        : callable G -> per-transit AL sigma [mas], evaluated at the
                      per-transit blend magnitude (default al_noise_placeholder).
    flux_err_frac   : fractional flux error per transit (float or callable of G).
    sampling        : dict(t, psi, pf) or None to call make_sampling.
    pm, plx, ref_offset : proper motion [mas/yr], parallax [mas], offset [mas]
                      of component A (E, N).
    err_misestimate : true AL noise = err_misestimate * reported sig.
    outlier_frac    : fraction of transits with noise inflated by outlier_scale.

    Returns dict with t, psi, pf, w, sig, flux, flux_err plus truth: flux_true,
    g, v_true (= d * mean(F_B)/mean(F_tot), exact when B is constant),
    v_expected (first-order prediction of the fitted vector, valid also when
    both vary), photocentre (N, 2) and p_true (PARAMS1 order, for B constant).
    """
    rng = np.random.default_rng(rng)
    if sampling is None:
        sampling = make_sampling(n_transits, span, rng)
    t, psi, pf = _arr(sampling["t"], sampling["psi"], sampling["pf"])
    n = t.size
    f0 = 10 ** (-0.4 * (g_mag - G_ZEROPOINT))
    fa0, fb0 = f0 / (1.0 + flux_ratio), f0 * flux_ratio / (1.0 + flux_ratio)
    fa = fa0 * 10 ** (-0.4 * drw(t, tau_a, sigma_a_mag, rng)) if sigma_a_mag > 0 else np.full(n, fa0)
    fb = fb0 * 10 ** (-0.4 * drw(t, tau_b, sigma_b_mag, rng)) if sigma_b_mag > 0 else np.full(n, fb0)
    ftot = fa + fb
    g = G_ZEROPOINT - 2.5 * np.log10(ftot)

    pa = np.radians(pa_deg)
    d = sep_mas * np.array([np.sin(pa), np.cos(pa)])
    phot = np.outer(fb / ftot, d)                       # photocentre relative to A
    pos = np.asarray(ref_offset, float) + np.outer(t, np.asarray(pm, float)) + phot
    sig = np.asarray((al_noise or al_noise_placeholder)(g), dtype=float) * np.ones(n)
    true_sig = sig * err_misestimate
    if outlier_frac > 0:
        true_sig = np.where(rng.random(n) < outlier_frac, true_sig * outlier_scale, true_sig)
    w = pos[:, 0] * np.sin(psi) + pos[:, 1] * np.cos(psi) + plx * pf + true_sig * rng.standard_normal(n)

    fe = flux_err_frac(g) if callable(flux_err_frac) else flux_err_frac
    flux_err = np.asarray(fe, dtype=float) * ftot
    flux = np.maximum(ftot + flux_err * rng.standard_normal(n), 1e-3 * f0)
    v_true = d * fb.mean() / ftot.mean()
    return {
        "t": t, "psi": psi, "pf": pf, "w": w, "sig": sig, "flux": flux, "flux_err": flux_err,
        "flux_true": ftot, "g": g, "photocentre": phot, "v_true": v_true,
        "v_expected": expected_vim(sep_mas, pa_deg, flux_ratio, _LN10_04 * sigma_a_mag,
                                   _LN10_04 * sigma_b_mag) if (sigma_a_mag > 0 or sigma_b_mag > 0)
        else np.zeros(2),
        "p_true": np.array([ref_offset[0] + v_true[0], ref_offset[1] + v_true[1],
                            pm[0], pm[1], plx, v_true[0], v_true[1]]),
    }


def detection_stat(sim, stat="F", smooth=None, smooth_kw=None):
    """Fast detection statistic for one data set (dict from simulate_pair or
    any dict with t, psi, pf, w, sig, flux, flux_err).  stat = "F" | "dchi2"."""
    f = sim["flux"]
    if smooth:
        f = smooth_flux(sim["t"], f, sim["flux_err"], method=smooth, **(smooth_kw or {}))
    x, _ = flux_regressor(f)
    d, c0 = dchi2_batch(sim["t"], sim["psi"], sim["pf"], sim["w"], sim["sig"], x)
    return float(f_stat(d[0], c0, x.size)) if stat == "F" else float(d[0])


def injection_recovery(sep_mas, pa_deg=None, flux_ratio=1.0, *, n_inj=300, n_null=3000,
                       far=0.01, stat="F", smooth=None, smooth_kw=None, null_stats=None,
                       rng=None, **sim_kw):
    """Detection probability of a simulated pair at false-alarm rate `far`.

    The threshold is the (1 - far) quantile of the statistic over n_null
    simulations of a single source with the same light curve, noise and
    sampling settings (sep = 0), or over `null_stats` if given (to share one
    null sample between grid cells).  The analytic threshold (F(2, N-7) or
    chi2(2)) is reported alongside.  pa_deg=None draws a random PA and a new
    random sampling for every injection.

    Returns dict(pdet, pdet_err, threshold, threshold_analytic, pdet_analytic,
    far_null_at_analytic, stats_inj, stats_null).
    """
    rng = np.random.default_rng(rng)
    kw = dict(stat=stat, smooth=smooth, smooth_kw=smooth_kw)
    if null_stats is None:
        null_stats = np.array([detection_stat(
            simulate_pair(0.0, 0.0, flux_ratio, rng=rng, **sim_kw), **kw) for _ in range(n_null)])
    null_stats = np.asarray(null_stats, dtype=float)
    inj, ntr = np.empty(n_inj), 0
    for i in range(n_inj):
        pa = rng.uniform(0, 360) if pa_deg is None else pa_deg
        s = simulate_pair(sep_mas, pa, flux_ratio, rng=rng, **sim_kw)
        inj[i], ntr = detection_stat(s, **kw), s["t"].size
    thr = float(np.quantile(null_stats, 1.0 - far))
    thr_an = float(stats.f.isf(far, 2, ntr - 7) if stat == "F" else stats.chi2.isf(far, 2))
    pdet = float(np.mean(inj > thr))
    return {
        "pdet": pdet, "pdet_err": float(np.sqrt(max(pdet * (1 - pdet), 0.25 / n_inj) / n_inj)),
        "threshold": thr, "threshold_analytic": thr_an,
        "pdet_analytic": float(np.mean(inj > thr_an)),
        "far_null_at_analytic": float(np.mean(null_stats > thr_an)),
        "stats_inj": inj, "stats_null": null_stats,
    }
