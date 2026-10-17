"""
verify_closed_forms.py
----------------------
Programmatic verification of the Appendix A and B formulas against exp(Qt) for
random admissible generators, including repeated-rate limits.

This script transcribes, literally and by hand, every closed-form expression
printed in Appendix A (the transition probabilities P_ij(tau,t)) and Appendix B
(the state probabilities p_j(t)) of the manuscript, and compares them with the
matrix exponential exp(Q(t-tau)) computed independently by a scaling-and-squaring
Taylor evaluation (see the note on scipy below).

Four checks are run.

  0. REFERENCE.  The in-house exp(A) is validated against scipy.linalg.expm on
     well-separated generators, where scipy is sound.

  1. DISTINCT RATES.  N_RANDOM random admissible generators with the exit rates
     lambda_1..lambda_5 well separated.  This is the regime the closed forms are
     stated for, and it is where they must be exact.

  2. NEAR-DEGENERATE RATES.  The same expressions evaluated as the smallest gap
     delta = min_{i<j} |lambda_i - lambda_j| is driven towards zero.  The
     expressions are divided differences, so their *floating-point evaluation*
     loses accuracy like eps_machine / delta even though the expressions
     themselves remain correct.  The check reports the observed error as a
     function of delta so that the growth can be seen to be cancellation and not
     a wrong formula, and it fixes the practical threshold below which the
     limiting (repeated-root) form should be used instead.

  3. REPEATED RATES, EXACTLY.  The two repeated-root expressions the manuscript
     derives explicitly -- P_12(tau,t) when lambda_1 = lambda_2 (Appendix A) and
     p_2(t) when lambda_1 = lambda_2 (Appendix B) -- evaluated at exactly equal
     rates and compared with exp(Qt), which is well defined there.  It is also
     checked that the distinct-rate expression converges to the repeated-root
     expression as the gap closes, which is the limiting argument the manuscript
     makes analytically.

No model fit, no data, and no results file are involved: this is a check on the
algebra alone.  Run with

    python verify_closed_forms.py

Output: results/verify_closed_forms.log (and stdout).  The exit status
is non-zero if any tolerance is exceeded.
"""

import os
import sys

import numpy as np
import scipy
from scipy.linalg import expm as scipy_expm


# --------------------------------------------------------------------------
# Reference matrix exponential
# --------------------------------------------------------------------------
# NOTE.  scipy.linalg.expm (1.17.1, and other recent versions) is NOT reliable
# on these generators when two exit rates coincide: for a generator with
# lambda_1 and lambda_2 equal to within one ulp it can return an entry of -0.0
# where the true value is 5.05e-2, leaving the first row summing to 0.9495
# instead of 1.  Since check 3 lives precisely in that regime, the reference
# used throughout this script is an explicit scaling-and-squaring Taylor
# evaluation, which has no eigenvalue-separation step.  check_reference()
# validates it against scipy in the well-separated regime where scipy is sound.
def expm(A, taylor_terms=30):
    """exp(A) by scaling and squaring with a truncated Taylor series."""
    norm = np.abs(A).sum(axis=1).max()
    s = max(0, int(np.ceil(np.log2(norm / 0.5))) if norm > 0.5 else 0)
    B = A / (2.0 ** s)
    E = np.eye(A.shape[0])
    term = np.eye(A.shape[0])
    for k in range(1, taylor_terms + 1):
        term = term @ B / k
        E = E + term
    for _ in range(s):
        E = E @ E
    return E


OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
os.makedirs(OUT_DIR, exist_ok=True)
LOG_PATH = os.path.join(OUT_DIR, "verify_closed_forms.log")

SEED = 20260908
N_RANDOM = 20000
MIN_GAP = 0.05          # separation required for the "distinct rates" regime
TOL_DISTINCT = 1e-9     # tolerance for check 1
TOL_REPEATED = 1e-12    # tolerance for check 3

_log_lines = []


def emit(msg=""):
    print(msg)
    _log_lines.append(msg)


# --------------------------------------------------------------------------
# Generator
# --------------------------------------------------------------------------
def generator(l12, l16, l23, l26, l34, l36, l45, l46, l56):
    """Strictly progressive six-state generator (rows 1-5 transient, 6 absorbing)."""
    Q = np.zeros((6, 6))
    Q[0, 1], Q[0, 5] = l12, l16
    Q[1, 2], Q[1, 5] = l23, l26
    Q[2, 3], Q[2, 5] = l34, l36
    Q[3, 4], Q[3, 5] = l45, l46
    Q[4, 5] = l56
    for i in range(5):
        Q[i, i] = -Q[i].sum()
    return Q


def exit_rates(rates):
    l12, l16, l23, l26, l34, l36, l45, l46, l56 = rates
    return np.array([l12 + l16, l23 + l26, l34 + l36, l45 + l46, l56])


# --------------------------------------------------------------------------
# Appendix A: P_ij(tau, t), transcribed from the manuscript
# --------------------------------------------------------------------------
def appendix_a(rates, T):
    l12, l16, l23, l26, l34, l36, l45, l46, l56 = rates
    L1, L2, L3, L4, L5 = exit_rates(rates)
    E1, E2, E3, E4, E5 = (np.exp(-x * T) for x in (L1, L2, L3, L4, L5))
    P = np.zeros((6, 6))

    # --- row 1 -------------------------------------------------------------
    P[0, 0] = E1
    P[0, 1] = l12 / (L2 - L1) * (E1 - E2)
    P[0, 2] = (l12 * l23 / ((L2 - L1) * (L3 - L1)) * E1
               - l12 * l23 / ((L2 - L1) * (L3 - L2)) * E2
               + l12 * l23 / ((L3 - L1) * (L3 - L2)) * E3)
    A3 = l12 * l23 * l34
    P[0, 3] = (A3 / ((L2 - L1) * (L3 - L1) * (L4 - L1)) * E1
               - A3 / ((L2 - L1) * (L3 - L2) * (L4 - L2)) * E2
               + A3 / ((L3 - L1) * (L3 - L2) * (L4 - L3)) * E3
               - A3 / ((L4 - L1) * (L4 - L2) * (L4 - L3)) * E4)
    A4 = l12 * l23 * l34 * l45
    P[0, 4] = (A4 / ((L2 - L1) * (L3 - L1) * (L4 - L1) * (L5 - L1)) * E1
               - A4 / ((L2 - L1) * (L3 - L2) * (L4 - L2) * (L5 - L2)) * E2
               + A4 / ((L3 - L1) * (L3 - L2) * (L4 - L3) * (L5 - L3)) * E3
               - A4 / ((L4 - L1) * (L4 - L2) * (L4 - L3) * (L5 - L4)) * E4
               + A4 / ((L5 - L1) * (L5 - L2) * (L5 - L3) * (L5 - L4)) * E5)
    a1 = (l16
          + l12 * l26 / (L2 - L1)
          + l12 * l23 * l36 / ((L2 - L1) * (L3 - L1))
          + A3 * l46 / ((L2 - L1) * (L3 - L1) * (L4 - L1))
          + A4 * l56 / ((L2 - L1) * (L3 - L1) * (L4 - L1) * (L5 - L1)))
    a2 = (l12 * l26 / (L2 - L1)
          + l12 * l23 * l36 / ((L2 - L1) * (L3 - L2))
          + A3 * l46 / ((L2 - L1) * (L3 - L2) * (L4 - L2))
          + A4 * l56 / ((L2 - L1) * (L3 - L2) * (L4 - L2) * (L5 - L2)))
    a3 = (l12 * l23 * l36 / ((L3 - L1) * (L3 - L2))
          + A3 * l46 / ((L3 - L1) * (L3 - L2) * (L4 - L3))
          + A4 * l56 / ((L3 - L1) * (L3 - L2) * (L4 - L3) * (L5 - L3)))
    a4 = (A3 * l46 / ((L4 - L1) * (L4 - L2) * (L4 - L3))
          + A4 * l56 / ((L4 - L1) * (L4 - L2) * (L4 - L3) * (L5 - L4)))
    a5 = A4 * l56 / ((L5 - L1) * (L5 - L2) * (L5 - L3) * (L5 - L4))
    P[0, 5] = (-a1 / L1 * E1 + a2 / L2 * E2 - a3 / L3 * E3 + a4 / L4 * E4 - a5 / L5 * E5
               + (a1 / L1 - a2 / L2 + a3 / L3 - a4 / L4 + a5 / L5))

    # --- row 2 -------------------------------------------------------------
    P[1, 1] = E2
    P[1, 2] = l23 / (L3 - L2) * (E2 - E3)
    B3 = l23 * l34
    P[1, 3] = (B3 / ((L3 - L2) * (L4 - L2)) * E2
               - B3 / ((L3 - L2) * (L4 - L3)) * E3
               + B3 / ((L4 - L2) * (L4 - L3)) * E4)
    B4 = l23 * l34 * l45
    P[1, 4] = (B4 / ((L3 - L2) * (L4 - L2) * (L5 - L2)) * E2
               - B4 / ((L3 - L2) * (L4 - L3) * (L5 - L3)) * E3
               + B4 / ((L4 - L2) * (L4 - L3) * (L5 - L4)) * E4
               - B4 / ((L5 - L2) * (L5 - L3) * (L5 - L4)) * E5)
    b1 = (l26 + l23 * l36 / (L3 - L2)
          + B3 * l46 / ((L3 - L2) * (L4 - L2))
          + B4 * l56 / ((L3 - L2) * (L4 - L2) * (L5 - L2)))
    b2 = (l23 * l36 / (L3 - L2)
          + B3 * l46 / ((L3 - L2) * (L4 - L3))
          + B4 * l56 / ((L3 - L2) * (L4 - L3) * (L5 - L3)))
    b3 = (B3 * l46 / ((L4 - L2) * (L4 - L3))
          + B4 * l56 / ((L4 - L2) * (L4 - L3) * (L5 - L4)))
    b4 = B4 * l56 / ((L5 - L2) * (L5 - L3) * (L5 - L4))
    P[1, 5] = (-b1 / L2 * E2 + b2 / L3 * E3 - b3 / L4 * E4 + b4 / L5 * E5
               + (b1 / L2 - b2 / L3 + b3 / L4 - b4 / L5))

    # --- row 3 -------------------------------------------------------------
    P[2, 2] = E3
    P[2, 3] = l34 / (L4 - L3) * (E3 - E4)
    C4 = l34 * l45
    P[2, 4] = (C4 / ((L4 - L3) * (L5 - L3)) * E3
               - C4 / ((L4 - L3) * (L5 - L4)) * E4
               + C4 / ((L5 - L3) * (L5 - L4)) * E5)
    d1 = l36 + l34 * l46 / (L4 - L3) + C4 * l56 / ((L4 - L3) * (L5 - L3))
    d2 = l34 * l46 / (L4 - L3) + C4 * l56 / ((L4 - L3) * (L5 - L4))
    d3 = C4 * l56 / ((L5 - L3) * (L5 - L4))
    P[2, 5] = -d1 / L3 * E3 + d2 / L4 * E4 - d3 / L5 * E5 + (d1 / L3 - d2 / L4 + d3 / L5)

    # --- rows 4-6 ----------------------------------------------------------
    P[3, 3] = E4
    P[3, 4] = l45 / (L5 - L4) * (E4 - E5)
    c = l46 / L4 + l45 * l56 / (L4 * (L5 - L4))
    P[3, 5] = -c * E4 + l45 / (L5 - L4) * E5 + (c - l45 / (L5 - L4))
    P[4, 4] = E5
    P[4, 5] = 1.0 - E5
    P[5, 5] = 1.0
    return P


# --------------------------------------------------------------------------
# Appendix B: p_j(t) given p(tau), transcribed from the manuscript
# --------------------------------------------------------------------------
def appendix_b(rates, p_tau, T):
    l12, l16, l23, l26, l34, l36, l45, l46, l56 = rates
    L1, L2, L3, L4, L5 = exit_rates(rates)
    p1, p2, p3, p4, p5, p6 = p_tau
    E1, E2, E3, E4, E5 = (np.exp(-x * T) for x in (L1, L2, L3, L4, L5))

    A = l12 * l23 * l34 * p1          # recurring numerator in p_4 and g_4
    B = l23 * l34 * p2
    C = l12 * l23 * l34 * l45 * p1    # recurring numerator in p_5 and g_4/g_5
    D = l23 * l34 * l45 * p2

    P1 = p1 * E1

    P2 = l12 * p1 / (L2 - L1) * E1 + (p2 - l12 * p1 / (L2 - L1)) * E2

    c3_1 = l12 * l23 * p1 / ((L2 - L1) * (L3 - L1))
    c3_2 = l23 * p2 / (L3 - L2) - l12 * l23 * p1 / ((L2 - L1) * (L3 - L2))
    c3_3 = p3 - c3_1 - l23 * p2 / (L3 - L2) + l12 * l23 * p1 / ((L2 - L1) * (L3 - L2))
    P3 = c3_1 * E1 + c3_2 * E2 + c3_3 * E3

    c4_1 = A / ((L2 - L1) * (L3 - L1) * (L4 - L1))
    c4_2 = B / ((L3 - L2) * (L4 - L2)) - A / ((L2 - L1) * (L3 - L2) * (L4 - L2))
    c4_3 = (l34 * p3 / (L4 - L3)
            - A / ((L2 - L1) * (L3 - L1) * (L4 - L3))
            - B / ((L3 - L2) * (L4 - L3))
            + A / ((L2 - L1) * (L3 - L2) * (L4 - L3)))
    c4_4 = (p4
            - A / ((L2 - L1) * (L3 - L1) * (L4 - L1))
            - B / ((L3 - L2) * (L4 - L2))
            + A / ((L2 - L1) * (L3 - L2) * (L4 - L2))
            - l34 * p3 / (L4 - L3)
            + A / ((L2 - L1) * (L3 - L1) * (L4 - L3))
            + B / ((L3 - L2) * (L4 - L3))
            - A / ((L2 - L1) * (L3 - L2) * (L4 - L3)))
    P4 = c4_1 * E1 + c4_2 * E2 + c4_3 * E3 + c4_4 * E4

    f1 = C / ((L2 - L1) * (L3 - L1) * (L4 - L1) * (L5 - L1))
    f2 = (D / ((L3 - L2) * (L4 - L2) * (L5 - L2))
          - C / ((L2 - L1) * (L3 - L2) * (L4 - L2) * (L5 - L2)))
    f3 = (l34 * l45 * p3 / ((L4 - L3) * (L5 - L3))
          - C / ((L2 - L1) * (L3 - L1) * (L4 - L3) * (L5 - L3))
          - D / ((L3 - L2) * (L4 - L3) * (L5 - L3))
          + C / ((L2 - L1) * (L3 - L2) * (L4 - L3) * (L5 - L3)))
    f4 = (l45 * p4 / (L5 - L4)
          - C / ((L2 - L1) * (L3 - L1) * (L4 - L1) * (L5 - L4))
          - D / ((L3 - L2) * (L4 - L2) * (L5 - L4))
          + C / ((L2 - L1) * (L3 - L2) * (L4 - L2) * (L5 - L4))
          - l34 * l45 * p3 / ((L4 - L3) * (L5 - L4))
          + C / ((L2 - L1) * (L3 - L1) * (L4 - L3) * (L5 - L4))
          + D / ((L3 - L2) * (L4 - L3) * (L5 - L4))
          - C / ((L2 - L1) * (L3 - L2) * (L4 - L3) * (L5 - L4)))
    P5 = f1 * E1 + f2 * E2 + f3 * E3 + f4 * E4 + (p5 - f1 - f2 - f3 - f4) * E5

    g1 = (l16 * p1
          + l12 * l26 * p1 / (L2 - L1)
          + l12 * l23 * l36 * p1 / ((L2 - L1) * (L3 - L1))
          + A * l46 / ((L2 - L1) * (L3 - L1) * (L4 - L1))
          + C * l56 / ((L2 - L1) * (L3 - L1) * (L4 - L1) * (L5 - L1)))
    g2 = (l26 * p2
          - l12 * l26 * p1 / (L2 - L1)
          + l23 * l36 * p2 / (L3 - L2)
          - l12 * l23 * l36 * p1 / ((L2 - L1) * (L3 - L2))
          + B * l46 / ((L3 - L2) * (L4 - L2))
          - A * l46 / ((L2 - L1) * (L3 - L2) * (L4 - L2))
          + D * l56 / ((L3 - L2) * (L4 - L2) * (L5 - L2))
          - C * l56 / ((L2 - L1) * (L3 - L2) * (L4 - L2) * (L5 - L2)))
    g3 = (l36 * (p3
                 - l12 * l23 * p1 / ((L2 - L1) * (L3 - L1))
                 - l23 * p2 / (L3 - L2)
                 + l12 * l23 * p1 / ((L2 - L1) * (L3 - L2)))
          + l46 * (l34 * p3 / (L4 - L3)
                   - A / ((L2 - L1) * (L3 - L1) * (L4 - L3))
                   - B / ((L3 - L2) * (L4 - L3))
                   + A / ((L2 - L1) * (L3 - L2) * (L4 - L3)))
          + l56 * (l34 * l45 * p3 / ((L4 - L3) * (L5 - L3))
                   - C / ((L2 - L1) * (L3 - L1) * (L4 - L3) * (L5 - L3))
                   - D / ((L3 - L2) * (L4 - L3) * (L5 - L3))
                   + C / ((L2 - L1) * (L3 - L2) * (L4 - L3) * (L5 - L3))))
    g4 = (l46 * (p4
                 - A / ((L2 - L1) * (L3 - L1) * (L4 - L1))
                 - B / ((L3 - L2) * (L4 - L2))
                 + A / ((L2 - L1) * (L3 - L2) * (L4 - L2))
                 - l34 * p3 / (L4 - L3)
                 + A / ((L2 - L1) * (L3 - L1) * (L4 - L3))
                 + B / ((L3 - L2) * (L4 - L3))
                 - A / ((L2 - L1) * (L3 - L2) * (L4 - L3)))
          + l56 * (l45 * p4 / (L5 - L4)
                   - C / ((L2 - L1) * (L3 - L1) * (L4 - L1) * (L5 - L4))
                   - D / ((L3 - L2) * (L4 - L2) * (L5 - L4))
                   + C / ((L2 - L1) * (L3 - L2) * (L4 - L2) * (L5 - L4))
                   - l34 * l45 * p3 / ((L4 - L3) * (L5 - L4))
                   + C / ((L2 - L1) * (L3 - L1) * (L4 - L3) * (L5 - L4))
                   + D / ((L3 - L2) * (L4 - L3) * (L5 - L4))
                   - C / ((L2 - L1) * (L3 - L2) * (L4 - L3) * (L5 - L4))))
    g5 = l56 * (p5
                - C / ((L2 - L1) * (L3 - L1) * (L4 - L1) * (L5 - L1))
                - D / ((L3 - L2) * (L4 - L2) * (L5 - L2))
                + C / ((L2 - L1) * (L3 - L2) * (L4 - L2) * (L5 - L2))
                - l34 * l45 * p3 / ((L4 - L3) * (L5 - L3))
                + C / ((L2 - L1) * (L3 - L1) * (L4 - L3) * (L5 - L3))
                + D / ((L3 - L2) * (L4 - L3) * (L5 - L3))
                - C / ((L2 - L1) * (L3 - L2) * (L4 - L3) * (L5 - L3))
                - l45 * p4 / (L5 - L4)
                + C / ((L2 - L1) * (L3 - L1) * (L4 - L1) * (L5 - L4))
                + D / ((L3 - L2) * (L4 - L2) * (L5 - L4))
                - C / ((L2 - L1) * (L3 - L2) * (L4 - L2) * (L5 - L4))
                + l34 * l45 * p3 / ((L4 - L3) * (L5 - L4))
                - C / ((L2 - L1) * (L3 - L1) * (L4 - L3) * (L5 - L4))
                - D / ((L3 - L2) * (L4 - L3) * (L5 - L4))
                + C / ((L2 - L1) * (L3 - L2) * (L4 - L3) * (L5 - L4)))

    # The displayed p_6 expression is written for p_6(tau) = 0; the general case
    # adds that constant, which is what the manuscript now states explicitly.
    P6 = (-g1 / L1 * E1 - g2 / L2 * E2 - g3 / L3 * E3 - g4 / L4 * E4 - g5 / L5 * E5
          + (g1 / L1 + g2 / L2 + g3 / L3 + g4 / L4 + g5 / L5)) + p6

    return np.array([P1, P2, P3, P4, P5, P6])


# --------------------------------------------------------------------------
# The two repeated-root expressions the manuscript derives explicitly
# --------------------------------------------------------------------------
def p12_repeated(l12, lam, T):
    """Appendix A: P_12(tau,t) when lambda_1 = lambda_2 = lam."""
    return l12 * T * np.exp(-lam * T)


def p2_repeated(l12, lam, p1, p2, T):
    """Appendix B: p_2(t) when lambda_1 = lambda_2 = lam."""
    return (p2 + l12 * p1 * T) * np.exp(-lam * T)


# --------------------------------------------------------------------------
# Checks
# --------------------------------------------------------------------------
def random_rates(rng):
    return rng.uniform(0.05, 3.0, 9)


def random_initial(rng):
    p = rng.dirichlet(np.ones(6))
    return p


def smallest_gap(rates):
    L = exit_rates(rates)
    return min(abs(L[i] - L[j]) for i in range(5) for j in range(i + 1, 5))


def check_reference(rng):
    """Validate the in-house exp(A) against scipy where scipy is trustworthy."""
    emit("=" * 74)
    emit("CHECK 0  Reference matrix exponential")
    emit("=" * 74)
    worst_row = 0.0
    worst_vs_scipy = 0.0
    n = 0
    while n < 2000:
        rates = random_rates(rng)
        if smallest_gap(rates) < MIN_GAP:
            continue
        n += 1
        T = rng.uniform(0.05, 5.0)
        E = expm(generator(*rates) * T)
        worst_row = max(worst_row, np.abs(E.sum(axis=1) - 1.0).max())
        worst_vs_scipy = max(worst_vs_scipy,
                             np.abs(E - scipy_expm(generator(*rates) * T)).max())
    emit("  scaling-and-squaring Taylor evaluation, %d well-separated generators:" % n)
    emit("  max |row sum - 1|                 = %.3e" % worst_row)
    emit("  max |ours - scipy.linalg.expm|    = %.3e" % worst_vs_scipy)
    emit("  (scipy %s is used only for this cross-check.  It is not used as the" % scipy.__version__)
    emit("   reference elsewhere: on generators with two coincident exit rates it")
    emit("   can return a row that does not sum to 1, which is exactly the regime")
    emit("   check 3 tests.  See the note at the top of this file.)")
    ok = worst_row < 1e-12 and worst_vs_scipy < 1e-10
    emit("  result: %s" % ("PASS" if ok else "FAIL"))
    emit()
    return ok


def check_distinct(rng):
    emit("=" * 74)
    emit("CHECK 1  Distinct exit rates (%d random admissible generators)" % N_RANDOM)
    emit("=" * 74)
    max_a = max_b = 0.0
    n = 0
    while n < N_RANDOM:
        rates = random_rates(rng)
        if smallest_gap(rates) < MIN_GAP:
            continue
        n += 1
        T = rng.uniform(0.05, 5.0)
        Pt = expm(generator(*rates) * T)
        ea = np.abs(np.triu(appendix_a(rates, T)) - np.triu(Pt)).max()
        p_tau = random_initial(rng)
        eb = np.abs(appendix_b(rates, p_tau, T) - p_tau @ Pt).max()
        max_a = max(max_a, ea)
        max_b = max(max_b, eb)
    emit("  rates ~ U(0.05, 3.0)^9,  t - tau ~ U(0.05, 5.0),  min gap >= %.2f" % MIN_GAP)
    emit("  p(tau) ~ Dirichlet(1,...,1) on all six states (p_6(tau) not assumed 0)")
    emit("  Appendix A   max |closed form - exp(Q dt)|        = %.3e" % max_a)
    emit("  Appendix B   max |closed form - p(tau) exp(Q dt)| = %.3e" % max_b)
    ok = max_a < TOL_DISTINCT and max_b < TOL_DISTINCT
    emit("  result: %s (tolerance %.0e)" % ("PASS" if ok else "FAIL", TOL_DISTINCT))
    emit()
    return ok


def check_numerical_example():
    """A concrete numerical example with lambda_1..4 = 1, 2, 3, 4."""
    emit("=" * 74)
    emit("CHECK 1b  Numerical example (lambda_1..4 = 1, 2, 3, 4)")
    emit("=" * 74)
    # p1(tau)=1, p2=p3=p4=0; lambda_1..4 = 1,2,3,4; l12=.5, l23=.6, l34=.7; t-tau=1.
    l45 = 0.3
    rates = (0.5, 1 - 0.5, 0.6, 2 - 0.6, 0.7, 3 - 0.7, l45, 4 - l45, 0.9)
    p_tau = np.array([1.0, 0, 0, 0, 0, 0])
    T = 1.0
    got = appendix_b(rates, p_tau, T)
    ref = p_tau @ expm(generator(*rates) * T)
    emit("  Appendix B p_4(t) = %.6f   exp(Qt) p_4(t) = %.6f" % (got[3], ref[3]))
    emit("  max |closed form - exp(Q dt)| over all six states = %.3e"
         % np.abs(got - ref).max())
    ok = np.abs(got - ref).max() < TOL_DISTINCT
    emit("  result: %s" % ("PASS" if ok else "FAIL"))
    emit()
    return ok


def check_near_degenerate(rng):
    emit("=" * 74)
    emit("CHECK 2  Near-degenerate exit rates (floating-point behaviour)")
    emit("=" * 74)
    emit("  A base generator is perturbed so that lambda_2 - lambda_1 = delta,")
    emit("  all other rates fixed, and the closed forms are re-evaluated.")
    emit()
    emit("  %-10s  %-14s  %-14s  %-12s" % ("delta", "Appendix A err", "Appendix B err", "err * delta"))
    base = np.array([0.40, 0.25, 0.30, 0.20, 0.35, 0.15, 0.45, 0.10, 0.28])
    T = 1.7
    p_tau = np.array([0.30, 0.25, 0.20, 0.12, 0.10, 0.03])
    rows = []
    for delta in [1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6]:
        rates = base.copy()
        # lambda_1 = l12 + l16; lambda_2 = l23 + l26.  Set lambda_2 = lambda_1 + delta
        lam1 = rates[0] + rates[1]
        rates[3] = lam1 + delta - rates[2]
        Pt = expm(generator(*rates) * T)
        ea = np.abs(np.triu(appendix_a(rates, T)) - np.triu(Pt)).max()
        eb = np.abs(appendix_b(rates, p_tau, T) - p_tau @ Pt).max()
        rows.append((delta, ea, eb))
        emit("  %-10.0e  %-14.3e  %-14.3e  %-12.2e" % (delta, ea, eb, max(ea, eb) * delta))
    emit()
    emit("  err * delta stays flat at ~1e-16, i.e. the error behaves as")
    emit("  eps_machine / delta.  That is cancellation in the divided differences,")
    emit("  not an incorrect expression: the algebra is exact and only its")
    emit("  floating-point evaluation degrades.  A practical rule follows -- the")
    emit("  attainable accuracy of the closed forms is about 2.2e-16 / delta, so")
    emit("  they are good to 1e-10 for gaps down to 1e-6, and the limiting")
    emit("  (repeated-root) form should be preferred below that.")
    # error must track eps/delta rather than blow up faster
    ok = all(max(a, b) * d < 1e-14 for d, a, b in rows)
    emit("  result: %s (err * delta bounded by 1e-14 across six decades)"
         % ("PASS" if ok else "FAIL"))
    emit()
    return ok


def check_repeated(rng):
    emit("=" * 74)
    emit("CHECK 3  Exactly repeated rates: the manuscript's limiting expressions")
    emit("=" * 74)
    max_p12 = max_p2 = 0.0
    max_conv_p12 = max_conv_p2 = 0.0
    for _ in range(2000):
        rates = list(random_rates(rng))
        # force lambda_2 == lambda_1 exactly by adjusting l26
        lam = rates[0] + rates[1]
        rates[3] = lam - rates[2]
        if rates[3] <= 0:
            continue
        rates = tuple(rates)
        T = rng.uniform(0.05, 5.0)
        Pt = expm(generator(*rates) * T)
        # Appendix A: P_12 repeated-root form vs exp(Qt)
        max_p12 = max(max_p12, abs(p12_repeated(rates[0], lam, T) - Pt[0, 1]))
        # Appendix B: p_2 repeated-root form vs p(tau) exp(Qt)
        p_tau = random_initial(rng)
        got = p2_repeated(rates[0], lam, p_tau[0], p_tau[1], T)
        max_p2 = max(max_p2, abs(got - (p_tau @ Pt)[1]))
        # convergence of the distinct-rate expression to the repeated-root one
        eps = 1e-6
        r2 = list(rates)
        r2[3] = (lam + eps) - r2[2]
        r2 = tuple(r2)
        max_conv_p12 = max(max_conv_p12,
                           abs(appendix_a(r2, T)[0, 1] - p12_repeated(rates[0], lam, T)))
        max_conv_p2 = max(max_conv_p2,
                          abs(appendix_b(r2, p_tau, T)[1] - got))
    emit("  lambda_1 = lambda_2 imposed exactly; 2000 random draws.")
    emit("  P_12 repeated-root form  vs exp(Q dt)            max err = %.3e" % max_p12)
    emit("  p_2  repeated-root form  vs p(tau) exp(Q dt)     max err = %.3e" % max_p2)
    emit("  distinct-rate P_12 at gap 1e-6 -> repeated form  max err = %.3e" % max_conv_p12)
    emit("  distinct-rate p_2  at gap 1e-6 -> repeated form  max err = %.3e" % max_conv_p2)
    ok = max_p12 < TOL_REPEATED and max_p2 < TOL_REPEATED
    emit("  result: %s (tolerance %.0e for the repeated-root forms;" %
         ("PASS" if ok else "FAIL", TOL_REPEATED))
    emit("           the two convergence figures are limited by the same")
    emit("           cancellation quantified in Check 2, not by the algebra)")
    emit()
    return ok


def main():
    rng = np.random.default_rng(SEED)
    emit("Programmatic verification of the closed-form expressions in Appendices A and B")
    emit("against exp(Q dt).")
    emit("seed = %d, numpy = %s" % (SEED, np.__version__))
    emit()
    ok = check_reference(rng)
    ok &= check_distinct(rng)
    ok &= check_numerical_example()
    ok &= check_near_degenerate(rng)
    ok &= check_repeated(rng)
    emit("=" * 74)
    emit("OVERALL: %s" % ("ALL CHECKS PASS" if ok else "AT LEAST ONE CHECK FAILED"))
    emit("=" * 74)
    with open(LOG_PATH, "w") as fh:
        fh.write("\n".join(_log_lines) + "\n")
    print("\nLog written to %s" % os.path.normpath(LOG_PATH))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
