"""
CFRAC (Continued FRACtion) factorization, built on the same skeleton as the
Dixon pseudocode, but with `find_B_smooth_continued_fraction` as relation finder.

Requires:  pip install pysnooper
"""
from math import gcd, isqrt
import pysnooper


# ----------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------
def sieve_of_eratosthenes(B):
    """All primes <= B."""
    if B < 2:
        return []
    flags = bytearray([1]) * (B + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(B) + 1):
        if flags[i]:
            flags[i * i::i] = bytearray(len(flags[i * i::i]))
    return [i for i, f in enumerate(flags) if f]


def exponents_of_primes(residue, P):
    """
    Exponent vector of `residue` over the factor base [-1] + P.
    Returns None if the residue is not B-smooth.
    Index 0 is the exponent of -1 (sign), then one entry per prime of P.
    """
    vec = [0] * (len(P) + 1)
    if residue < 0:
        vec[0] = 1
        residue = -residue
    if residue == 0:
        return None
    for j, p in enumerate(P, start=1):
        while residue % p == 0:
            residue //= p
            vec[j] += 1
    return vec if residue == 1 else None


def cf_sqrt_expansion(m):
    """Generator of the partial quotients q_0, q_1, ... of sqrt(m)."""
    a0 = isqrt(m)
    mk, dk, ak = 0, 1, a0
    yield ak
    while True:
        mk = dk * ak - mk
        dk = (m - mk * mk) // dk
        ak = (a0 + mk) // dk
        yield ak


# ----------------------------------------------------------------------------
# Relation finder (the CFRAC subroutine)
# ----------------------------------------------------------------------------
def find_B_smooth_continued_fraction(B, P, count_of_primes, m, max_iter=200000):
    """
    Walk the convergents A_i / B_i of sqrt(m). For each, take
        l = A_i,   residue = l^2 mod m   (least ABSOLUTE residue, so |residue| < m/2)
    and keep (l, exponents) when the residue is B-smooth.

    Differences from the raw pseudocode (needed for correctness):
      * recurrences are seeded properly: A_{-1}=1, A_{-2}=0 (and B_{-1}=0, B_{-2}=1),
        so A_0 = q_0 comes out of the same recurrence;
      * the residue is the signed residue, and -1 is added to the factor base
        (otherwise, for odd i, A_i^2 mod m ~ m - Q_i is huge and almost never smooth);
      * we need count_of_primes + 1 (primes + the sign) + 1 relations
        to guarantee a linear dependency mod 2.
    """
    Z, E = [], []
    needed = count_of_primes + 2

    qs = cf_sqrt_expansion(m)
    A_prev2, A_prev1 = 0, 1       # A_{-2}, A_{-1}
    B_prev2, B_prev1 = 1, 0       # B_{-2}, B_{-1}

    for _ in range(max_iter):
        if len(Z) >= needed:
            break
        q = next(qs)
        A_i = q * A_prev1 + A_prev2
        B_i = q * B_prev1 + B_prev2

        l = A_i % m
        residue = (l * l) % m
        if residue > m // 2:
            residue -= m                       # signed residue = (-1)^(i+1) * Q_{i+1}

        vec = exponents_of_primes(residue, P)
        if vec is not None and l not in Z:     # skip trivial repeats (period wrap-around)
            Z.append(l)
            E.append(vec)

        A_prev2, A_prev1 = A_prev1, A_i
        B_prev2, B_prev1 = B_prev1, B_i

    return Z, E


# ----------------------------------------------------------------------------
# Linear algebra over GF(2)
# ----------------------------------------------------------------------------
def reduce_list_mod_2(E):
    return [[e % 2 for e in row] for row in E]


def find_dependant_subsets_mod_2(S):
    """
    Gaussian elimination on the rows of S (over GF(2)).
    Yields every subset (list of row indices) whose rows XOR to zero.
    Rows are bitmasks; `combo` tracks which original rows were combined.
    """
    pivots = {}                                 # leading bit -> (row_mask, combo_mask)
    for idx, row in enumerate(S):
        mask = int("".join(map(str, row)), 2) if row else 0
        combo = 1 << idx
        while mask:
            lead = mask.bit_length() - 1
            if lead in pivots:
                pm, pc = pivots[lead]
                mask ^= pm
                combo ^= pc
            else:
                pivots[lead] = (mask, combo)
                break
        if mask == 0:
            yield [i for i in range(len(S)) if (combo >> i) & 1]


# ----------------------------------------------------------------------------
# Main routine
# ----------------------------------------------------------------------------
@pysnooper.snoop("snoops/cfrac_claude.txt", overwrite=True)
def cfrac_factor(m, B):
    """Return a non-trivial factor of m, or the string "Failure"."""
    if m < 4 or m % 2 == 0:
        return "Failure"                        # handle trivial cases elsewhere
    if isqrt(m) ** 2 == m:
        return isqrt(m)                         # perfect square: CF of sqrt(m) is useless

    P = sieve_of_eratosthenes(B)
    if not P:
        return "Failure"
    count_of_primes = len(P)

    Z, E = find_B_smooth_continued_fraction(B, P, count_of_primes, m)
    if not Z or len(Z) <= count_of_primes:
        return "Failure"

    S = reduce_list_mod_2(E)

    for F in find_dependant_subsets_mod_2(S):   # try each dependency until one works
        W = [Z[i] for i in F]
        total = [sum(E[i][j] for i in F) for j in range(len(P) + 1)]
        new_exponents = [t // 2 for t in total]  # every total is even by construction

        x = 1
        for w in W:
            x = (x * w) % m
        y = 1
        for p, e in zip(P, new_exponents[1:]):   # skip the sign column: (-1)^even = 1
            y = (y * pow(p, e, m)) % m

        for g in (gcd(x + y, m), gcd(x - y, m)):
            if 1 < g < m:
                return g
    return "Failure"


if __name__ == "__main__":
    # (m, B) examples: products of two distinct odd primes
    examples = [
        (1649,     13),    # 17 * 97
        # (2257,     20),    # 37 * 61
        # (5429,     30),    # 61 * 89
        # (8051,     30),    # 83 * 97
        # (8633,     30),    # 89 * 97
        # (3763,     25),    # 53 * 71
        # (9991,     30),    # 97 * 103
        # (10573,    40),    # 97 * 109
        # (1000009 * 1000003, 300),   # 13 digits, needs a bigger B
    ]
    for m, B in examples:
        r = cfrac_factor(m, B)
        if r == "Failure":
            print(f"m={m}, B={B}: Failure (try a larger B)")
        else:
            print(f"m={m}, B={B}: {r} * {m // r}")
