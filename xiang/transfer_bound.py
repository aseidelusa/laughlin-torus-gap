"""Check the rational budgets of transfer_bound.tex using only the standard library.

This validates the displayed constants assuming the analytic estimates of the
appendix and the stated .0102 full-line cylinder input. It does not check the
operator identities, the localization argument, or the cylinder proof.
"""
from fractions import Fraction as F
from math import factorial, isqrt

if not __debug__:
    raise SystemExit("Re-run Python with assertions enabled.")


def mul(p, q):
    result = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            result[i + j] += a * b
    return result


def integral(p):
    return sum(F(a, i + 1) for i, a in enumerate(p))


def exp_lower(x):
    return sum(F(x) ** j / factorial(j) for j in range(31))


def main():
    M, delta, eps = 10**30, F(1, 5000), F(1, 10**30)
    E, gamma = F(".0101"), F(".0102")
    P = [1, 0, 0, -10, 15, -6]
    p_powers = [[1]]
    for _ in range(8):
        p_powers.append(mul(p_powers[-1], P))
    ramp = [2 * integral(p) for p in p_powers]
    assert ramp[4] - ramp[6] == F(43661600, 514257667) < F(".085")
    assert ramp[6] - ramp[8] > F(".05")
    assert F(30, 16) < 2 and F(60, 4) <= 15
    norms = []
    derivative = P
    for j in range(4):
        norms.append(2 * integral(mul(derivative, derivative)) + int(j == 0))
        derivative = [i * c for i, c in enumerate(derivative)][1:]
    assert norms == [1 + F(181, 231), F(20, 7), F(240, 7), 1440]
    assert all((norms[j] + norms[j + 1]) / 2 < cap**2
               for j, cap in enumerate([2, 5, 28]))
    assert F(2 * 28 + 5**2, 4) < 21

    # Poisson estimate and the unimodal sums of the normalized profile.
    assert 18 / exp_lower("4.5") / (1 - 4 / exp_lower("13.5")) < F(".21")
    assert F(2, 3) < F("1.1")**4 * F(".79")**2
    assert 2 < exp_lower(1) and 6**3 < 16 * exp_lower(3)
    assert F("1.1") * 2 * (2 + 1) < 7
    assert F("1.1") * 2 * (8 + 4) < 27
    assert exp_lower(2) > 7 and exp_lower(3) > 20
    assert F(5, 3)**3 / exp_lower(4) < F(1, 8)
    assert 2 * (2 + F(8, 7) * (F(3, 7) + F(2, 20)))**2 < 4**2
    assert 2 * (5 + F(8, 7) * (F(27, 7) + F(32, 20)))**2 < 17**2
    assert 10 * (1 + 4 * 2) < 100  # pi < 4
    assert F(1400 * M * 24, 1) / (F(M, 4 * 10**8)**4) < eps

    # Star, its second moment insertion and the bound on the joint tag map.
    assert 1 + 4 * F("2.1") / F(".79") < 16 and 4**2 <= 16
    assert F(1, 3) < F(".6")**2 and 2 < F("1.5")**2
    assert 16 / exp_lower(2) < 3 and 3 * F("2.1") < F("2.6")**2
    assert F("2.1") < F("1.5")**2
    assert F(3, 2) < F("1.25")**2 and F(15, 4) < 4
    assert (2 * (F("2.6") + 2 * F("1.25") * F("1.5") + 2 * F("1.5")))**2 < 22**2 * F(".79")
    assert (2 * 2 * 22 * 21)**2 < 2 * 1400**2
    assert isqrt(M)**2 == M
    b = F(".000035")
    assert 1400 / (delta**2 * isqrt(M)) <= b

    # All errors from here are expressed in units of delta.
    assert E < F(".101")**2 and 6 * E < F(".25")**2 and 10 * E < F(".32")**2
    assert 2 * b * F(".25") + b**2 + 100 * eps / delta < F(".00002")
    assert 16 * (2 * b * F(".32") + b**2) + 100 * eps / delta < F(".0004")
    assert 6 * 15 + 30 * 2**2 == 210
    assert 210 * 2 * 7 * 27 / (isqrt(M) * delta**2) <= F(".002")
    assert 2 * b * F(".101") + b**2 < F(".000008")
    assert 12 < F("3.5")**2
    assert 2 * F("3.5") * F(".000008") + 20 * eps / delta < F(".00006")
    assert F(".001") < ramp[6] - ramp[8]
    assert F(".00006")**2 / F(".004") + (F(".000008") + 10 * eps / delta)**2 < F(".000001")
    cost = 2 * delta * ((F(".085") + F(".004")) * E + F(".00002")
                        + F(".0008") + F(".000001")) + 2 * eps
    assert cost < F("7e-7") < E * (gamma - E) == F("1.01e-6")
    assert E / (1 + eps) > F(".01")
    print("Conditional transfer budgets passed for M >= 10^30.")
    print("Upper cost", cost, "versus required", E * (gamma - E))
    print("Assumes the stated cylinder input and the analytic bounds.")


if __name__ == "__main__":
    main()
