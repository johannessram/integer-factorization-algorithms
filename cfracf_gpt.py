import math
import sympy
import pysnooper


def is_B_smooth(B, n):
    """Return True if n is B-smooth, i.e. all its prime factors are <= B."""
    if n == 0:
        return False

    n = abs(n)

    for prime in sympy.primerange(2, B + 1):
        while n % prime == 0:
            n //= prime

    return n == 1


def exponents_of_primes(B, n):
    """Return the exponent vector of n over all primes <= B."""
    primes = list(sympy.primerange(2, B + 1))
    exponents = []

    for prime in primes:
        exponent = 0

        while n % prime == 0:
            n //= prime
            exponent += 1

        exponents.append(exponent)

    return exponents


def generate_simple_cfrac(m):
    """
    Generate the numerators of the convergents of sqrt(m).

    For each convergent p_i / q_i, return p_i.
    """
    sqrt_m = sympy.sqrt(m)
    continued_fraction = sympy.continued_fraction_periodic(
        0, 1, m
    ) if not sympy.sqrt(m).is_Integer else []

    # Use the continued fraction expansion to generate convergents.
    expansion = sympy.continued_fraction(sqrt_m)
    convergents = list(sympy.continued_fraction_convergents(expansion))

    return [int(convergent.p) for convergent in convergents]


@pysnooper.snoop("snoops/cfracf.txt", overwrite=True)
def find_B_smooth_continued_fraction(B, count_of_primes, m):
    Z = []
    E = []
    L = generate_simple_cfrac(m)

    while len(Z) <= count_of_primes and L:
        l = L.pop(0)

        residue = (l * l) % m

        if is_B_smooth(B, residue):
            Z.append(l)
            E.append(exponents_of_primes(B, residue))

    return Z, E


