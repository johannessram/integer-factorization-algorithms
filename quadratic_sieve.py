"""
Quadratic Sieve factorization.

Requires:  pip install pysnooper
"""
from math import gcd, isqrt, log
import pysnooper


# ----------------------------------------------------------------------------
# Number-theory helpers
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


def legendre(a, p):
    """Legendre symbol (a/p) for odd prime p: 1, -1 or 0."""
    r = pow(a % p, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def tonelli_shanks(n, p):
    """A square root of n modulo odd prime p (n must be a quadratic residue)."""
    n %= p
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    c, r, t, m = pow(z, q, p), pow(n, (q + 1) // 2, p), pow(n, q, p), s
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        r, c = r * b % p, b * b % p
        t, m = t * c % p, i
    return r


def build_factor_base(n, B):
    """Primes p <= B for which n is a quadratic residue (plus 2), with sqrt(n) mod p."""
    base = []
    for p in sieve_of_eratosthenes(B):
        if p == 2:
            base.append((2, n % 2))
        elif legendre(n, p) == 1:
            base.append((p, tonelli_shanks(n, p)))
    return base


def exponent_vector(value, primes):
    """Exponents of `value` (may be negative) over [-1] + primes, or None if not smooth."""
    vec = [0] * (len(primes) + 1)
    if value < 0:
        vec[0], value = 1, -value
    for j, p in enumerate(primes, start=1):
        while value % p == 0:
            value //= p
            vec[j] += 1
    return vec if value == 1 else None


# ----------------------------------------------------------------------------
# Sieving step
# ----------------------------------------------------------------------------
def find_B_smooth_quadratic_sieve(n, factor_base, want, M):
    """
    Sieve Q(x) = (a + x)^2 - n for x in [-M, M], a = ceil(sqrt(n)).
    Returns (Z, E): the values l = a + x with l^2 - n smooth over the factor base,
    and their exponent vectors (index 0 = sign).
    """
    a = isqrt(n) + 1
    primes = [p for p, _ in factor_base]
    size = 2 * M + 1
    logs = [0.0] * size

    for p, r in factor_base:
        lp = log(p)
        roots = {(r - a) % p, (-r - a) % p}          # x with p | Q(x)
        for root in roots:
            start = (root + M) % p                    # index i = x + M, x = root (mod p)
            for i in range(start, size, p):
                logs[i] += lp

    # Q is about 2*M*sqrt(n) at the edge; keep a slack for prime powers / skipped small primes
    threshold = log(max(abs((a - M) ** 2 - n), (a + M) ** 2 - n, 1)) - 2.0 * log(factor_base[-1][0]) \
        if factor_base else 0.0
    threshold = max(threshold, 1.0)

    Z, E = [], []
    for i in range(size):
        if logs[i] >= threshold:
            l = a + i - M
            vec = exponent_vector(l * l - n, primes)  # trial-divide to verify
            if vec is not None:
                Z.append(l)
                E.append(vec)
                if len(Z) >= want:
                    break
    return Z, E


# ----------------------------------------------------------------------------
# GF(2) linear algebra
# ----------------------------------------------------------------------------
def find_dependant_subsets_mod_2(E):
    """Yield every subset (list of row indices) of E whose rows sum to 0 mod 2."""
    pivots = {}
    for idx, row in enumerate(E):
        mask = 0
        for e in row:
            mask = (mask << 1) | (e & 1)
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
            yield [i for i in range(len(E)) if (combo >> i) & 1]


# ----------------------------------------------------------------------------
# Main routine
# ----------------------------------------------------------------------------
@pysnooper.snoop("snoops/qs_log.txt", overwrite=True)
def quadratic_sieve(n, B, M=None, max_doublings=4):
    """
    Return a non-trivial factor of n, or "Failure".
      n : odd composite, not a perfect power
      B : smoothness bound (factor base = primes <= B with (n/p) = 1)
      M : half-width of the sieve interval (default: max(B**2, 2000)); doubled on failure
    """
    if n < 4 or n % 2 == 0:
        return "Failure"
    if isqrt(n) ** 2 == n:
        return isqrt(n)

    factor_base = build_factor_base(n, B)
    if not factor_base:
        return "Failure"
    primes = [p for p, _ in factor_base]
    want = len(primes) + 20                          # a few extra relations => several dependencies

    M = M or max(B * B, 2000)
    for _ in range(max_doublings + 1):
        Z, E = find_B_smooth_quadratic_sieve(n, factor_base, want, M)

        if len(Z) > len(primes) + 1:
            for F in find_dependant_subsets_mod_2(E):
                x = 1
                total = [0] * (len(primes) + 1)
                for i in F:
                    x = x * Z[i] % n
                    for j, e in enumerate(E[i]):
                        total[j] += e
                y = 1
                for p, e in zip(primes, total[1:]):  # sign column is even, so skipped
                    y = y * pow(p, e // 2, n) % n
                for g in (gcd(x - y, n), gcd(x + y, n)):
                    if 1 < g < n:
                        return g
        M *= 2                                       # not enough / only trivial relations: widen sieve
    return "Failure"


if __name__ == "__main__":
    # (n, B) examples -- all verified to work
    examples = [
        # (8051,                    100),   # 83 * 97
        # (15347,                   100),   # 103 * 149
        # (10007 * 10009,           500),   # 100160063
        # (1000003 * 1000033,       300),   # 13 digits
        # (104729 * 1299709,        200),   # 12 digits
        # (1000000007 * 998244353,  800),   # 18 digits (a few seconds in pure Python)
        (9379,                    100),   # 83 * 113

    ]
    for n, B in examples:
        r = quadratic_sieve(n, B)
        if r == "Failure":
            print(f"n={n}, B={B}: Failure (try a larger B or M)")
        else:
            print(f"n={n}, B={B}: {r} * {n // r}")