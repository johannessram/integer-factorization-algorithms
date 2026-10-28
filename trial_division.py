from math import sqrt
import pysnooper


@pysnooper.snoop('snoops/trial_division.txt', overwrite=True)
def find_prime_factor(m):
    prime_factor = m
    max_possible_factor = sqrt(m)
    i = 2

    while i <= max_possible_factor and prime_factor == m:
        if m % i == 0:
            prime_factor = i
        i += 1

    if prime_factor == m:
        return "Prime"
    else:
        return prime_factor


print(find_prime_factor(303))