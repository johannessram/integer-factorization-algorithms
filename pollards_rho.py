from math import gcd
import pysnooper

def f(n, m):
    return (n**2 + 2) % m


@pysnooper.snoop('snoops/pollards_rho.txt', overwrite=True)
def pollards_rho(m, seed, f):
    x = seed
    y = seed
    p = 1

    while p == 1:
        x = f(x, m)
        y = f(f(y, m), m)
        p = gcd(x - y, m)

    if p == m:
        return "Failure"
    else:
        return p

print(pollards_rho(43*17, 2, f))