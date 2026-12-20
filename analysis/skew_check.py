"""Is the electron-recoil skewness model active in the configuration scanned?

The whole response treatment rests on two things about \\gamma_ER: that the
skewness model supplying it is switched on in the EFT2024 configuration at the
pinned commit, and that the number it returns is the skew-normal SHAPE
parameter rather than a standardised skewness. Neither is visible in the
printed specification, and newer NEST defaults do not switch the model on, so
both are established here from the moments NEST returned in the scan.

The scan reports the standardised skewness of N_e at each of its 24 energies.
This compares that with the standardised skewness a skew-normal of shape
parameter alpha(E) carries, alpha being the parametrisation response.py holds,
evaluated at the scan energy and the drift field of the configuration.

Two things follow. The measured skewness is nowhere near zero, so the model is
on. And it agrees with gamma_1(alpha(E)) rather than with alpha(E) itself,
which fixes the convention: a skew-normal's standardised skewness cannot
exceed 0.9953 whatever its shape parameter, so a returned 1.8923 could not be
a standardised skewness in the first place.

    cd analysis && python skew_check.py
"""
import sys
import numpy as np
from math import sqrt, pi

sys.path.insert(0, '.')
import response as R

SCAN = '../scan/scan24_results.txt'
GAMMA1_MAX = (4-pi)/2*sqrt(2/pi)**3/(1-2/pi)**1.5   # the delta -> 1 limit

FAIL = []
def chk(label, got, want, tol):
    ok = abs(got-want) <= tol*abs(want) if want else abs(got) <= tol
    if not ok: FAIL.append(label)
    print('  %-52s %-11s want %-11s %s'
          % (label, '%.4f' % got, '%.4f' % want, 'ok' if ok else '** MISMATCH'))

def gamma1(a):
    """standardised skewness of a skew-normal of shape parameter a"""
    d = a/sqrt(1+a*a)
    return (4-pi)/2*(d*sqrt(2/pi))**3/(1-2*d*d/pi)**1.5

d = np.genfromtxt(SCAN, names=True, comments='#')

print('\n--- the scan against the shape-parameter convention ---')
print('\n       E    alpha(E)   gamma1(alpha)   NEST skewNe    ratio')
ratio = []
for E, sk in zip(d['E'], d['skewNe']):
    a = R.alpha(float(E)); g = gamma1(a)
    ratio.append(sk/g)
    print('    %6.1f    %7.4f       %7.4f        %7.4f    %6.4f'
          % (E, a, g, sk, sk/g))
ratio = np.array(ratio)

print('\n--- what the scan establishes ---')
# The model is on: were it off, N_e would be sampled symmetrically.
chk('smallest |skewNe| over the scan is far from zero',
    float(np.abs(d['skewNe']).min()), 0.1114, 0.02)
# and the convention is the shape parameter, not the standardised skewness
chk('mean ratio skewNe / gamma1(alpha) over 24 points', float(ratio.mean()), 1.0, 0.02)
chk('  worst point', float(np.abs(ratio-1).max()+1), 1.0, 0.05)
chk('skew-normal standardised skewness, delta -> 1 bound', GAMMA1_MAX, 0.9953, 0.001)
if R.GAM <= GAMMA1_MAX:
    FAIL.append('gamma_ER is below the skew-normal skewness bound, so the '
                'shape-parameter reading is not forced')
    print('  ** gamma_ER = %.4f does not exceed the bound %.4f'
          % (R.GAM, GAMMA1_MAX))
else:
    print('  %-52s %-11s      %-11s %s'
          % ('gamma_ER exceeds that bound, so it is a shape parameter',
             '%.4f' % R.GAM, '> %.4f' % GAMMA1_MAX, 'ok'))

print('\n--- at the event-conditioned energy ---')
chk('alpha(E) from response.py', R.GAM, R.alpha(R.E), 1e-12)
chk('standardised skewness it implies', R.SK, gamma1(R.GAM), 1e-12)
chk('  against the scan, interpolated to E = %.4f keVee' % R.E,
    float(np.interp(R.E, d['E'], d['skewNe'])), R.SK, 0.01)

print('\n' + ('ALL CHECKS PASSED' if not FAIL else 'FAILED: ' + ', '.join(FAIL)))
sys.exit(1 if FAIL else 0)
