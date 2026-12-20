#!/usr/bin/env python3
"""Single-event profile-likelihood degradation from the electron-recoil tail.

Produces the numbers of the likelihood paragraph of the main text and of the
two tables of its Sec. S9.

The LZ likelihood (Eq. 3 of arXiv:2609.02823) is an extended unbinned maximum
likelihood in {S1c, log10 S2c}: a Poisson factor per sample multiplying, over
the events of that sample, the mixture density

    mu_sig f_sig(x_e) + sum_b mu_b f_b(x_e)

with constraint functions on the background RATES mu_b.  The component shapes
f_b carry no nuisance parameter, so a deformation of a component's shape is
not a variation that fit can absorb.

For the single event of interest, writing

    B = sum_b mu_b f_b(x_1)     the background density at the event
    S = f_sig(x_1)              the signal shape density there
    lambda = B / S

and dropping every term independent of the signal strength s,

    ln L(s) = -s + ln[ s S + B ]
    s_hat   = 1 - lambda                      (positive for lambda < 1)
    q0      = 2 [ lambda - 1 - ln lambda ]
    Z       = sqrt(q0)

so every background enters the test statistic only through lambda, the
background-to-signal density ratio at the event's own coordinate.  That is the
quantity the density ratio R_ev of family_table.py rescales, and it is why the
integrated tail ratio R is not by itself a statement about the significance.

Inverting Z at the published maximum local significance fixes lambda_0.
Multiplying the background density at the event by M sends lambda_0 -> M
lambda_0, which gives the degradation as a one-parameter curve.  With w_ER the
electron-recoil share of the background density at the event,

    M = 1 + w_ER (R_ev - 1),

and w_ER is not published, so the result is a mapping Z(M) and not a
recomputed significance.

Every input here is a published number: the two significances and the quoted
background of the comparison region.  Nothing is taken from the response model,
which is why this script does not import response.py.

    cd analysis && python3 plr_degradation.py
"""

import numpy as np
from scipy.optimize import brentq
from scipy.stats import norm, poisson

# ---- published inputs, all from arXiv:2609.02823 -----------------------
Z_LOCAL_MAX = 3.4      # abstract: maximum local significance over the models
Z_GLOBAL = 2.6         # abstract: global significance after the LEE correction
B_QUOTED = 0.0106      # total expected background, 500 < S1c < 600 phd


def q0(lam):
    """Test statistic for one event at background-to-signal density ratio lam."""
    return 2.0 * (lam - 1.0 - np.log(lam))


def Z(lam):
    return np.sqrt(q0(lam))


def lam_of_Z(z):
    """Invert Z on the physical branch lam < 1, where the best fit is positive."""
    return brentq(lambda L: Z(L) - z, 1e-15, 1.0 - 1e-15, xtol=1e-16, rtol=1e-15)


def M_for_target(z_target, lam0):
    """Multiplier on the background density at the event that reaches z_target."""
    return lam_of_Z(z_target) / lam0


def w_required(M, R_ev):
    """ER share of the background density at the event giving multiplier M."""
    return (M - 1.0) / (R_ev - 1.0)


def main():
    lam0 = lam_of_Z(Z_LOCAL_MAX)
    print("lambda_0 at %.1f sigma = %.3e   (s_hat = %.4f events)"
          % (Z_LOCAL_MAX, lam0, 1 - lam0))

    print("\nTable S5 -- multiplier M on the background density at the event")
    print("  %-22s %12s %8s" % ("local significance", "lambda", "M"))
    for z in (Z_LOCAL_MAX, 3.0, Z_GLOBAL, 2.0, 1.645):
        lam = lam_of_Z(z)
        tag = " (as reported)" if abs(z - Z_LOCAL_MAX) < 1e-9 else ""
        print("  %4.1f sigma%-12s %12.2e %8.1f" % (z, tag, lam, lam / lam0))

    print("\nTable S6 -- ER share w_ER of the background density at the event")
    print("  %8s %12s %12s %12s" % ("R_ev", "3.0 sigma", "2.6 sigma", "2.0 sigma"))
    for R_ev in (49.0, 220.0, 814.0, 7.0e3):
        cells = []
        for z in (3.0, Z_GLOBAL, 2.0):
            w = w_required(M_for_target(z, lam0), R_ev)
            cells.append("%11.4f%%" % (100 * w) if w <= 1 else "       >100%")
        print("  %8.0f %s" % (R_ev, " ".join(cells)))

    # For orientation: what a counting test alone would give on the same
    # background.  Not strictly comparable -- this is the comparison region
    # alone, while the likelihood spans all three samples.
    p_count = 1.0 - poisson.cdf(0, B_QUOTED)
    print("\ncounting only, 1 event on b = %.4f: p = %.5f -> %.2f sigma one-sided"
          % (B_QUOTED, p_count, norm.isf(p_count)))

    # The figures quoted in the manuscript, asserted so that an edit here
    # cannot drift from the text.
    assert abs(lam0 - 1.138e-3) < 1e-5
    assert abs(M_for_target(3.0, lam0) - 3.6) < 0.1
    assert abs(M_for_target(Z_GLOBAL, lam0) - 11.2) < 0.1
    assert abs(M_for_target(2.0, lam0) - 46.1) < 0.5
    assert abs(100 * w_required(M_for_target(3.0, lam0), 7.0e3) - 0.0373) < 1e-3
    assert abs(norm.isf(p_count) - 2.31) < 0.01
    print("\nall quoted values reproduced")


if __name__ == "__main__":
    main()
