"""First varstrometry sensitivity table.  PLANNING ASSUMPTION, NOT GAIA DATA.

Everything here is simulated with src/varstro.py: schematic scanning (80
transits in clusters over 5.5 yr), white Gaussian AL noise of the stated size
with correctly known errors, DRW variability (tau = 1 yr observed frame), 1 %
flux errors, exact photocentre (linear blend) model at every separation.
Detection = F statistic (M1 vs M0) above the empirical 99th percentile of
single-source simulations (1 % false alarms).
"""
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import varstro as vs  # noqa: E402

SEPS = [0.05, 0.1, 0.2, 0.4]          # arcsec
RATIOS = [1.0, 0.3, 0.1]              # F_B / F_A
RMS = [0.1, 0.2]                      # mag, DRW rms of a variable component
NOISE = [0.3, 1.0, 2.0, 4.0]          # mas per transit (AL)
N_TRANSITS, FAR, N_INJ, N_NULL, TAU, FERR = 80, 0.01, 400, 5000, 1.0, 0.01
OUT = os.path.join(os.path.dirname(__file__), "..", "results", "sensitivity_prelim.csv")


def main():
    rng = np.random.default_rng(20261218)
    rows, t0 = [], time.time()
    for rms in RMS:
        for noise in NOISE:
            kw = dict(al_noise=lambda g, s=noise: s, n_transits=N_TRANSITS, tau_a=TAU,
                      tau_b=TAU, flux_err_frac=FERR)
            null = vs.injection_recovery(0.0, n_inj=1, n_null=N_NULL, far=FAR, rng=rng,
                                         sigma_a_mag=rms, **kw)["stats_null"]
            for q in RATIOS:
                for sep in SEPS:
                    a = vs.injection_recovery(1e3 * sep, flux_ratio=q, n_inj=N_INJ, far=FAR,
                                              null_stats=null, rng=rng, sigma_a_mag=rms, **kw)
                    b = vs.injection_recovery(1e3 * sep, flux_ratio=q, n_inj=N_INJ, far=FAR,
                                              null_stats=null, rng=rng, sigma_a_mag=rms,
                                              sigma_b_mag=rms, **kw)
                    rows.append(dict(
                        sep_arcsec=sep, flux_ratio=q, var_rms_mag=rms, al_noise_mas=noise,
                        n_transits=N_TRANSITS, far=FAR,
                        pdet_one_variable=a["pdet"], pdet_both_variable=b["pdet"],
                        pdet_err_max=max(a["pdet_err"], b["pdet_err"]),
                        vim_amp_mas_one_variable=1e3 * sep * q / (1 + q),
                        threshold_F=a["threshold"], threshold_F_analytic=a["threshold_analytic"],
                        n_inj=N_INJ, n_null=N_NULL))
    df = pd.DataFrame(rows)
    header = ("# PLANNING ASSUMPTION, NOT GAIA DATA: simulated varstrometry detection probability "
              "at 1% false alarms (src/sensitivity_prelim.py). 80 transits, 5.5 yr, schematic "
              "scanning, white AL noise with known errors, DRW tau=1 yr, 1% flux errors, ideal "
              "photocentre model. flux_ratio=F_B/F_A; one_variable: only A varies; both_variable: "
              "A and B vary independently with the same rms.\n")
    with open(OUT, "w") as fh:
        fh.write(header)
        df.to_csv(fh, index=False, float_format="%.4g")
    pd.set_option("display.width", 200)
    print(header)
    for col in ("pdet_one_variable", "pdet_both_variable"):
        print(f"\n{col}  (rows: rms mag, AL noise mas; columns: flux ratio, separation arcsec)")
        print(df.pivot_table(index=["var_rms_mag", "al_noise_mas"],
                             columns=["flux_ratio", "sep_arcsec"], values=col)
              .sort_index(axis=1, level=0, ascending=False, sort_remaining=False).round(2).to_string())
    print(f"\nthreshold F: empirical {df.threshold_F.min():.2f}-{df.threshold_F.max():.2f}, "
          f"analytic {df.threshold_F_analytic.iloc[0]:.2f};  {time.time() - t0:.0f} s -> {os.path.normpath(OUT)}")


if __name__ == "__main__":
    main()
