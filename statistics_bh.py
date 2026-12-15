#!/usr/bin/env python3
"""Two-sided one-sample t p-values and Benjamini–Hochberg adjustment."""
import math
import statistics

def beta_continued_fraction(a, b, x):
    max_iterations = 200
    epsilon = 3.0e-14
    tiny = 1.0e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < tiny:
        d = tiny
    d = 1.0 / d
    h = d
    for iteration in range(1, max_iterations + 1):
        m2 = 2 * iteration
        aa = iteration * (b - iteration) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + aa / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        h *= d * c
        aa = -(a + iteration) * (qab + iteration) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + aa / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < epsilon:
            return h
    raise ArithmeticError("Incomplete beta function did not converge")


def regularized_incomplete_beta(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    log_term = (
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log1p(-x)
    )
    term = math.exp(log_term)
    if x < (a + 1.0) / (a + b + 2.0):
        return term * beta_continued_fraction(a, b, x) / a
    return 1.0 - term * beta_continued_fraction(b, a, 1.0 - x) / b


def paired_t_pvalue(differences):
    n = len(differences)
    if n < 2:
        return None
    mean = statistics.mean(differences)
    sd = statistics.stdev(differences)
    if sd == 0.0:
        # With no observed variation, the t statistic is undefined. Returning
        # p=0 here falsely implies certainty; keep the test explicitly missing.
        return None
    degrees_freedom = n - 1
    t_value = abs(mean) / (sd / math.sqrt(n))
    x = degrees_freedom / (degrees_freedom + t_value * t_value)
    # Guard against floating-point underflow: a computed p=0 would make
    # -log10(FDR) infinite even though the test has a finite, nonzero tail.
    return max(regularized_incomplete_beta(degrees_freedom / 2.0, 0.5, x), 1e-300)


def benjamini_hochberg(pvalues):
    # A non-estimable test is represented by None in the reported table, but
    # conservatively occupies one slot in the BH family with p=1.0.
    indexed = sorted(
        enumerate(pvalues),
        key=lambda item: 1.0 if item[1] is None else item[1],
    )
    adjusted = [None] * len(pvalues)
    running_minimum = 1.0
    total = len(pvalues)
    for reverse_index in range(total - 1, -1, -1):
        original_index, pvalue = indexed[reverse_index]
        rank = reverse_index + 1
        effective_pvalue = 1.0 if pvalue is None else pvalue
        candidate = min(1.0, effective_pvalue * total / rank)
        running_minimum = min(running_minimum, candidate)
        adjusted[original_index] = None if pvalue is None else running_minimum
    return adjusted



