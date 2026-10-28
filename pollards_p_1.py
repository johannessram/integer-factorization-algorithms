from math import log, floor, gcd
import pysnooper
from sympy import sieve

@pysnooper.snoop('snoops/pollards_p_1.txt', overwrite=True)
def pollard_p1(m, B):
    primes = sieve.primerange(2, B)

    a = 2

    for r in primes:
        e = floor(log(B, r))
        print(a, r, e, '...', a**(r**e) % m)
        a = a**(r**e) % m

    d = gcd(a - 1, m)

    if 1 < d < m:
        return d
    else:
        return "Failure"


print(pollard_p1(11*131, 9))