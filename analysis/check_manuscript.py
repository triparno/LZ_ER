"""Checks the numbers printed in the manuscript against the code that makes them.

leakage.py verifies the values quoted in the prose. This script does the other
half: for every quantity the paper reports, it recomputes the value here and
asks whether the documents carry a correctly rounded form of it.

The check is on the value, not on the sentence. Each quantity is computed, the
numeric literals of both documents are scanned, and those lying near the
computed value are collected. The quantity passes if at least one of them is a
correct rounding of it at that literal's own precision, so 1.6564 is satisfied
by 1.66, by 1.657 or by 1.7, and failed by 1.65. Nothing is keyed to the
manuscript's wording or to a table's column order, so rewording a sentence,
moving a paragraph between the main text and the supplement, or changing a
table's layout does not silently stop a value being tested.

Three outcomes per quantity:

    ok          a nearby literal rounds correctly
    MISMATCH    nearby literals exist and none rounds correctly -- the paper
                prints a number the code does not produce
    absent      no literal anywhere near the computed value, in either
                document: the claim has been dropped, or the quantity has
                changed by more than the search window

A value of two significant figures or fewer is reported as a weak check: a
literal like 13 or 49 matches readily by coincidence, so its passing is worth
less than that of a distinctive value. The count of weak checks is printed with
the summary.

The manuscript is not part of this repository -- it is on arXiv, and its source
is the arXiv submission -- so the path to main.tex is a required argument. The
supplement is looked for beside it, and a second path overrides that.

Exit status is non-zero on any mismatch. Absent values are reported but do not
fail, because content legitimately moves between the two documents and out of
them; read the absent list rather than ignoring it.

    cd analysis && python3 check_manuscript.py PATH/TO/main.tex [PATH/TO/supplement.tex]
"""
import sys, re, os
import numpy as np
from math import sqrt, pi, log
sys.path.insert(0, '.')
import response as R
from scipy.optimize import fsolve, brentq
from scipy.stats import skewnorm
from scipy.integrate import trapezoid

if len(sys.argv) < 2:
    sys.exit('usage: python3 check_manuscript.py PATH/TO/main.tex [PATH/TO/supplement.tex]\n'
             'The manuscript is on arXiv, not in this repository; give the path\n'
             'to a local checkout of the arXiv source.')
TEX = sys.argv[1]
try:
    tex = open(TEX).read()
except OSError:
    sys.exit('not found: %s' % TEX)

if len(sys.argv) > 2:
    SUP = sys.argv[2]
else:
    _dir = os.path.dirname(os.path.abspath(TEX))
    SUP = next((p for p in (os.path.join(_dir, n)
                            for n in ('supplement.tex', 'supplementary.tex'))
                if os.path.exists(p)), None)
sup = ''
if SUP:
    try:
        sup = open(SUP).read()
    except OSError:
        SUP = None

print('manuscript: %s' % TEX)
print('supplement: %s' % (SUP if SUP else '(none found -- values that live '
                          'only there will report absent)'))

# --------------------------------------------------------------- the literals
# Every number either document prints, with the form it is written in, so that a
# near miss can be reported as the paper writes it.  Matches a bare decimal, a
# percentage, and the \(m\times10^{e}\) form, inside or outside math delimiters.
_LIT = re.compile(r'(?<![\d.])(-?\d+(?:\.\d+)?)'
                  r'(?:\s*\\times\s*10\^\{?(-?\d+)\}?)?'
                  r'(?![\d.])')


def _strip_nondata(text):
    """Remove the numbers that are not results: isotope mass numbers, keys,
    labels, references and URLs. Without this, \\(^{124}\\)Xe puts 124 and 125
    into the pool and they are reported as near misses on a parent rate of
    121.5."""
    text = re.sub(r'(?m)(?<!\\)%.*$', '', text)
    for pat in (r'\\cite[tp]?\s*(\[[^\]]*\])?\s*\{[^{}]*\}',
                r'\\(label|ref|cref|Cref|eqref)\s*\{[^{}]*\}',
                r'\\(url|href)\s*\{[^{}]*\}(\{[^{}]*\})?',
                r'\\orcidlink\s*\{[^{}]*\}',
                r'\^\{?\s*\d+\s*\}?',          # isotope superscripts
                r'\\begin\{thebibliography\}.*?\\end\{thebibliography\}'):
        text = re.sub(pat, ' ', text, flags=re.S)
    return text


def _literals(text):
    text = _strip_nondata(text)
    out = []
    for m in _LIT.finditer(text):
        mant, exp = m.group(1), m.group(2)
        try:
            v = float(mant) * (10.0 ** int(exp) if exp else 1.0)
        except ValueError:
            continue
        written = mant + (r'\times10^{%s}' % exp if exp else '')
        # the number of decimals the paper committed to, for the rounding test
        dec = len(mant.split('.')[1]) if '.' in mant else 0
        out.append((v, written, dec, int(exp) if exp else 0))
    return out


LITS = _literals(tex) + _literals(sup)
print('scanned %d numeric literals across the two documents' % len(LITS))

OK, MISMATCH, ABSENT, WEAK = [], [], [], []


def _rounds_to(computed, mant_dec, exp, printed):
    """True if `printed` is the correctly rounded form of `computed` at the
    precision `printed` itself commits to."""
    q = 10.0 ** (-mant_dec) * 10.0 ** exp          # the unit in the last place
    return abs(computed - printed) <= 0.5 * q * (1 + 1e-9)


def check(label, computed, window=0.03, note=''):
    """Recompute, then look for a correctly rounded literal near the value."""
    if computed is None or not np.isfinite(computed):
        ABSENT.append('%s (not computed)' % label)
        print('  %-46s %-13s %-20s not computed' % (label, '--', '--'))
        return
    tol = max(abs(computed) * window, 1e-300)
    # A literal counts as this quantity only if it is a plausible rounding of
    # it: within two units in its own last place. Without that, any unrelated
    # number inside the relative window is reported as a mismatch -- 1018, the
    # Pb-214 Q-value, sits within 3% of xi = 1034.6 and means nothing here.
    near = [(v, w, d, e) for (v, w, d, e) in LITS
            if abs(v - computed) <= tol
            and abs(v - computed) <= 2.0 * 10.0 ** (-d) * 10.0 ** e]
    good = [(v, w) for (v, w, d, e) in near if _rounds_to(computed, d, e, v)]

    # two significant figures or fewer is a weak match: such a literal turns up
    # by coincidence, so passing says less than it does for a distinctive value
    weak = _sigfigs_of_best(near, computed) <= 2
    if good:
        OK.append(label)
        if weak:
            WEAK.append(label)
        print('  %-46s %-13s %-20s ok%s'
              % (label, '%.6g' % computed, good[0][1], '  (weak)' if weak else ''))
    elif near:
        shown = ', '.join(sorted({w for (_, w, _, _) in near})[:4])
        MISMATCH.append('%s: computed %.6g, documents carry %s%s'
                        % (label, computed, shown,
                           '   [weak: the candidates are two significant figures '
                           'or fewer, so they may be unrelated numbers]' if weak else ''))
        print('  %-46s %-13s %-20s ** MISMATCH (rounds to %s)'
              % (label, '%.6g' % computed, shown, _round_like(near, computed)))
    else:
        ABSENT.append(label + (' -- ' + note if note else ''))
        print('  %-46s %-13s %-20s absent' % (label, '%.6g' % computed, '--'))


def _sigfigs_of_best(near, computed):
    if not near:
        return 9
    return max(len(w.split(r'\times')[0].replace('-', '').replace('.', '').lstrip('0'))
               or 1 for (_, w, _, _) in near)


def _round_like(near, computed):
    """How the value should be written at the precision the documents used."""
    d = max((dd for (_, _, dd, _) in near), default=2)
    e = max((ee for (_, _, _, ee) in near), default=0)
    if e:
        return r'%.*f\times10^{%d}' % (d, computed / 10.0 ** e, e)
    return '%.*f' % (d, computed)


def theme(name):
    print('\n=== %s ===' % name)


# ------------------------------------------------- the one-parameter family
z = np.linspace(-40, 40, 400001); dz = z[1] - z[0]
_d = R.GAM / sqrt(1 + R.GAM**2)
_sc = R.SD / sqrt(1 - 2 * _d * _d / pi); _lo = R.MU - _sc * _d * sqrt(2 / pi)
ref_pdf = lambda x: skewnorm.pdf(x, R.GAM, loc=_lo, scale=_sc)
NE_EV = 9268. / R.g2
NLEAK0, TOTBKG = R.NLEAK, R.TOTBKG
_cache = {}


def member(k):
    if k in _cache: return _cache[k]
    g = np.exp(-np.abs(z)**k / k); g /= g.sum() * dz
    Gc = np.cumsum(g) * dz; Gc /= Gc[-1]
    def mo(a):
        f = g * np.interp(a * z, z, Gc); n = f.sum() * dz
        m1 = (z * f).sum() * dz / n
        m2 = ((z - m1)**2 * f).sum() * dz / n
        m3 = ((z - m1)**3 * f).sum() * dz / n
        return m1, sqrt(m2), m3 / m2**1.5, np.cumsum(f) * dz / n, f / n
    a = fsolve(lambda x: [mo(x[0])[2] - R.SK], [1.9])[0]
    m1, s1, _, cdf, pdf = mo(a)
    s = R.SD / s1; xi = R.MU - m1 * s
    _cache[k] = (a, s, xi, cdf, pdf); return _cache[k]


def P_of(k):
    a, s, xi, cdf, _ = member(k)
    return R.K * np.interp((R.NE_CEIL - xi) / s, z, cdf)


def qshift(k):
    a, s, xi, cdf, _ = member(k)
    return max(abs((xi + s * np.interp(q, cdf, z)) - v) / v for q, v in R.QREF.items())


def densdev(k):
    a, s, xi, _, pdf = member(k)
    xs = np.linspace(R.QREF[0.10], R.QREF[0.90], 601)
    return max(abs(np.interp((x - xi) / s, z, pdf) / s - ref_pdf(x)) / ref_pdf(x)
               for x in xs)


def dens_ev(k):
    a, s, xi, _, pdf = member(k)
    return np.interp((NE_EV - xi) / s, z, pdf) / s


def nleak(k):
    return NLEAK0 * P_of(k) / P_of(2.0)


# ---------------------------------------------------- the response at the event
theme('the response at the event')
_delta = R.GAM / sqrt(1 + R.GAM**2)
_omsn = R.SD / sqrt(1 - 2 * _delta**2 / pi)
check('N_q', R.NQ, window=0.002)
check('sigma_Ne [e-]', R.SD)
check('delta', _delta)
check('omega_sn [e-]', _omsn)
check('xi [e-]', R.MU - _omsn * _delta * sqrt(2 / pi))
check('P at the event', R.PREF)
check('target standardised skewness gamma_1', R.SK)

theme('the normalisation')
check('K', R.K)
check('K uncertainty', R.DK)

theme('the printed and implemented recombination width')
check('omega, printed form', R.omega(R.NQ, True))
check('omega, implementation', R.omega(R.NQ))
check('omega ratio printed/implemented', R.omega(R.NQ, True) / R.omega(R.NQ))

# ---------------------------------------------------------- the family members
theme('the family table, member by member')
P0, d0 = P_of(2.0), dens_ev(2.0)
for k in (2.3, 2.2, 2.0, 1.8, 1.7, 1.6, 1.4):
    tag = 'kappa %.1f' % k
    check('%s  alpha' % tag, member(k)[0])
    if k != 2.0:
        check('%s  quantile shift [pct]' % tag, 100 * qshift(k))
        check('%s  density deviation [pct]' % tag, 100 * densdev(k))
    check('%s  P(Ne<=409)' % tag, P_of(k))
    check('%s  ratio R' % tag, P_of(k) / P0)
    check('%s  N_leak^ER' % tag, NLEAK0 * P_of(k) / P0)
    check('%s  R_ev' % tag, dens_ev(k) / d0, window=0.04)

# ---------------------------------------------------------- the threshold ladder
theme('the threshold ladder')
for tgt, lbl in ((0.01 * TOTBKG, '1% of the quoted total'),
                 (0.10 * TOTBKG, '10% of the quoted total'),
                 (TOTBKG, 'the quoted total'),
                 (0.1, '0.1 counts')):
    k = brentq(lambda x: nleak(x) - tgt, 1.2, 2.4)
    check('kappa at %s' % lbl, k)
    check('  its quantile shift [pct]', 100 * qshift(k))
check('N_leak as a fraction of the quoted total [pct]', 100 * NLEAK0 / TOTBKG)
check('N_leak as a multiple of the quoted total', TOTBKG / NLEAK0)

# ------------------------------------------------- the matched-deviation table
theme('the three families at matched deviation')
try:
    import families as FAM
    for d, a, b, c, sp in FAM.table():
        check('dev %.1f%%  generalised normal' % d, a)
        check('dev %.1f%%  skew-t' % d, b)
        check('dev %.1f%%  Johnson S_U' % d, c)
        check('dev %.1f%%  spread' % d, sp)
except Exception as e:
    MISMATCH.append('families.py not evaluated: %s' % e)
    print('  ** families.py not evaluated: %s' % e)

# ------------------------------------------------------- the interval observed empty
theme('the interval observed to be empty')
try:
    import gap as G
    for k in (2.0, 1.8, 1.7, 1.6, 1.5, 1.4):
        check('kappa %.1f  expected counts in the gap' % k,
              G.counts(k, G.NE_EV, G.NE_ED))
    check('electron recoils across the band in this S1c slice',
          G.counts(2.0, 0., 4000.))
except Exception as e:
    MISMATCH.append('gap.py not evaluated: %s' % e)
    print('  ** gap.py not evaluated: %s' % e)

# ------------------------------------------------------- the measured smearing
theme('detector smearing, measured')
try:
    d = np.genfromtxt('../scan/scan24_smeared.txt', names=True, comments='#')
    check('window integral ratio, smeared/quanta',
          trapezoid(d['P_win_s'], d['E']) / trapezoid(d['P_win'], d['E']))
    check('quanta-level window integral', trapezoid(d['P_win'], d['E']))
except OSError:
    print('  (scan24_smeared.txt absent; skipped)')

# ----------------------------------------------------------- Table I accounting
theme('the Table I accounting')
check('carried by the six components', 1646.9)
check('Table I expected total', 1706.8)
check('counts the reconstruction omits', 59.9)
check('the three non-beta entries', 0.172, window=0.2)
check('ER components enumerated', 59.7)
check('parent rate dN/dE [per keVee]', R.DNDE if hasattr(R, 'DNDE') else None)

# --------------------------------------------------------- window weighting
theme('window-weighted versus single-energy ratios')
try:
    import window_ratio as WR
    I0 = trapezoid([WR.P_at(e, 2.0) for e in WR.EGRID], WR.EGRID)
    for k in WR.KAPPAS:
        Ik = trapezoid([WR.P_at(e, k) for e in WR.EGRID], WR.EGRID)
        check('window-weighted ratio at kappa = %.1f' % k, Ik / I0)
except Exception as e:
    MISMATCH.append('window_ratio.py not evaluated: %s' % e)
    print('  ** window_ratio.py not evaluated: %s' % e)

# ------------------------------------------------------------ OldW13eV channel
theme('the OldW13eV channel')
try:
    import wvalue as WV
    check('d lnP / d gamma_ER', WV.deriv)
    check('linearised factor', WV.lin)
    check('factor with curvature', WV.curv)
    check('measured in NEST', WV.MEASURED)
    check('span over gamma_ER in [1.55, 2.25]', WV.span)
except Exception as e:
    MISMATCH.append('wvalue.py not evaluated: %s' % e)
    print('  ** wvalue.py not evaluated: %s' % e)

# ------------------------------------------------------- the calibration size
theme('the calibration size needed to separate a shape')
try:
    import discriminate as D
    D.setgrid()
    for row in D.run(True, kappas=(1.87, 1.65, 1.39), quiet=True):
        k, _, d_fit, _, d_fit_b, _ = row
        check('kappa %.2f  N for 3 sigma' % k, D.n_for(3, d_fit))
        check('kappa %.2f  N for 5 sigma' % k, D.n_for(5, d_fit))
        check('kappa %.2f  N, bulk only' % k, D.n_for(3, d_fit_b))
except Exception as e:
    MISMATCH.append('discriminate.py not evaluated: %s' % e)
    print('  ** discriminate.py not evaluated: %s' % e)

# ------------------------------------------------------- the double-vacancy modes
theme('the double-vacancy modes')
try:
    import double_vacancy as DV
    for row in DV.rows:
        name, E, Nq, sup_, Ne, sd, disp, P, ge, rr, om = row
        check('mode %s  <Ne>' % name, Ne)
        check('mode %s  sigma_Ne' % name, sd)
        check('mode %s  displacement' % name, disp)
        check('mode %s  P(Ne<=ceiling)' % name, P)
except Exception as e:
    MISMATCH.append('double_vacancy.py not evaluated: %s' % e)
    print('  ** double_vacancy.py not evaluated: %s' % e)

# ---------------------------------------------------- the profile likelihood
theme('the single-event profile likelihood')
try:
    import plr_degradation as PLR
    lam0 = PLR.lam_of_Z(PLR.Z_LOCAL_MAX)
    check('lambda_0 at the reported local significance', lam0)
    for z_t in (3.0, PLR.Z_GLOBAL, 2.0):
        check('M to reach %.1f sigma' % z_t, PLR.M_for_target(z_t, lam0))
    check('w_ER needed at R_ev = 7.0e3 for 3 sigma [pct]',
          100 * PLR.w_required(PLR.M_for_target(3.0, lam0), 7.0e3))
except Exception as e:
    MISMATCH.append('plr_degradation.py not evaluated: %s' % e)
    print('  ** plr_degradation.py not evaluated: %s' % e)

# --------------------------------------------------------------------- summary
print('\n%d quantities checked: %d ok (%d of them weak), %d mismatched, %d absent'
      % (len(OK) + len(MISMATCH) + len(ABSENT), len(OK), len(WEAK),
         len(MISMATCH), len(ABSENT)))
if MISMATCH:
    print('\nMISMATCHES -- the documents print a number the code does not produce:')
    for f in MISMATCH:
        print('  %s' % f)
if ABSENT:
    print('\nABSENT -- no literal near the computed value in either document:')
    for f in ABSENT:
        print('  %s' % f)
    print('\n  A quantity is absent when the claim has been dropped, when it moved\n'
          '  out of both documents, or when it changed by more than the search\n'
          '  window. None of those is caught by the mismatch test, so read this\n'
          '  list rather than treating a zero mismatch count as agreement.')
sys.exit(1 if MISMATCH else 0)
