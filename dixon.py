import math
import pysnooper
import numpy as np
from sympy import primerange


def is_B_smooth(B, residue):
    """
    Check whether residue is B-smooth.

    Returns the exponent vector corresponding to P,
    or None if residue is not B-smooth.
    """
    P = list(primerange(2, B + 1))

    temp = residue
    exponents = []

    for p in P:
        exponent = 0

        while temp % p == 0:
            temp //= p
            exponent += 1

        exponents.append(exponent)

    if temp == 1:
        return exponents

    return None


def reduce_list_mod_2(E):
    """
    Reduce every exponent vector in E modulo 2.
    """
    return np.array(
        [
            [e % 2 for e in exponent_vector]
            for exponent_vector in E
        ],
        dtype=int
    )


def find_dependencies_mod_2(S):
    """
    Find all non-empty subsets of rows of S whose sum is
    zero modulo 2.

    Returns a list of index arrays.

    This exhaustive approach is intended for a small,
    educational implementation of Dixon's algorithm.
    """

    number_of_rows, number_of_columns = S.shape

    dependencies = []

    # Enumerate all non-empty subsets of rows.
    for mask in range(1, 1 << number_of_rows):

        selection = np.array(
            [
                (mask >> i) & 1
                for i in range(number_of_rows)
            ],
            dtype=int
        )

        # Sum the selected rows modulo 2.
        combination = (
            selection[:, None] * S
        ).sum(axis=0) % 2

        if np.all(combination == 0):
            dependencies.append(
                np.where(selection == 1)[0]
            )

    return dependencies


def get_roots_corresponding_to_exponent(
    F_indices,
    Z
):
    """
    Get the roots in Z corresponding to the
    selected exponent vectors.
    """
    return [
        Z[i]
        for i in F_indices
    ]


def get_exponents_corresponding_to_indices(
    F_indices,
    E
):
    """
    Get the exponent vectors in E corresponding
    to the selected dependency.
    """
    return [
        E[i]
        for i in F_indices
    ]


def product_modulo_m(W, m):
    """
    Compute the product of the elements of W modulo m.
    """
    x = 1

    for w in W:
        x = (x * w) % m

    return x


def exponent_by_group(P, new_exponents, m):
    """
    Compute

        product(p_i ^ e_i) mod m

    for p_i in P and corresponding e_i in new_exponents.
    """
    y = 1

    for p, exponent in zip(P, new_exponents):
        y = (
            y * pow(p, exponent, m)
        ) % m

    return y


@pysnooper.snoop(
    "snoops/dixon.txt",
    depth=1,
    overwrite=True
)
def dixons_algorithm(m, B, L=None):
    """
    Dixon's factorization algorithm.

    Parameters
    ----------
    m : int
        Number to factor.

    B : int
        Smoothness bound.

    L : list, optional
        Candidate roots.

        If L is not provided:
            L = [1, 2, ..., m]

    Returns
    -------
    int or str
        A non-trivial factor of m,
        or "Failure".
    """

    # ---------------------------------------------------------
    # P <- sieve_of_eratosthenes(B)
    # ---------------------------------------------------------

    P = list(
        primerange(2, B + 1)
    )

    if not P:
        return "Failure"

    count_of_primes = len(P)

    # ---------------------------------------------------------
    # L <- [1, ..., m] if nothing is provided
    # ---------------------------------------------------------

    if L is None:
        L = list(
            range(1, m + 1)
        )

    # ---------------------------------------------------------
    # Z <- empty_list
    # E <- empty_list
    # ---------------------------------------------------------

    Z = []
    E = []

    # ---------------------------------------------------------
    # l <- first_item(L)
    # delete_from_list(l, L)
    # ---------------------------------------------------------

    l = L[0]
    L = L[1:]

    # ---------------------------------------------------------
    # while item_in_list(Z) <= count_of_primes
    #       and not l == END_TOKEN
    # ---------------------------------------------------------

    while (
        len(Z) <= count_of_primes
        and l != "END_TOKEN"
    ):

        # -----------------------------------------------------
        # residue <- l*l mod m
        # -----------------------------------------------------

        residue = (
            l * l
        ) % m

        # -----------------------------------------------------
        # if is_B_smooth(B, residue)
        # -----------------------------------------------------

        exponent_vector = is_B_smooth(
            B,
            residue
        )

        if exponent_vector is not None:

            # -------------------------------------------------
            # Z <- Z + l
            # -------------------------------------------------

            Z.append(l)

            # -------------------------------------------------
            # E <- E + exponent_vector
            # -------------------------------------------------

            E.append(
                exponent_vector
            )

        # -----------------------------------------------------
        # l <- next_item(L)
        # -----------------------------------------------------

        if L:
            l = L[0]
            L = L[1:]
        else:
            l = "END_TOKEN"

    # ---------------------------------------------------------
    # if is_empty(Z)
    # ---------------------------------------------------------

    if not Z:
        return "Failure"

    # ---------------------------------------------------------
    # S <- reduce_list_mod_2(E)
    # ---------------------------------------------------------

    S = reduce_list_mod_2(E)

    # ---------------------------------------------------------
    # F <- find_dependant_subset_mod_2(S)
    # ---------------------------------------------------------

    dependencies = find_dependencies_mod_2(S)

    if not dependencies:
        return "Failure"

    # ---------------------------------------------------------
    # Try every dependency.
    #
    # Some dependencies are trivial and produce:
    #
    #     x == y (mod m)
    #
    # or
    #
    #     x == -y (mod m)
    #
    # Those produce gcd equal to m or 1 and must be skipped.
    # ---------------------------------------------------------

    for F_indices in dependencies:

        # -----------------------------------------------------
        # F <- subset of E containing dependent vectors
        # -----------------------------------------------------

        F = get_exponents_corresponding_to_indices(
            F_indices,
            E
        )

        # -----------------------------------------------------
        # W <- roots corresponding to F
        # -----------------------------------------------------

        W = get_roots_corresponding_to_exponent(
            F_indices,
            Z
        )

        # -----------------------------------------------------
        # new_exponents <- (1/2) * sum(F)
        # -----------------------------------------------------

        new_exponents = [
            sum(
                exponent_vector[j]
                for exponent_vector in F
            ) // 2
            for j in range(count_of_primes)
        ]

        # -----------------------------------------------------
        # x <- product_modulo_m(W, m)
        # -----------------------------------------------------

        x = product_modulo_m(
            W,
            m
        )

        # -----------------------------------------------------
        # y <- exponent_by_group(W, new_exponents)
        # -----------------------------------------------------

        y = exponent_by_group(
            P,
            new_exponents,
            m
        )

        # -----------------------------------------------------
        # We have:
        #
        #     x² = y² (mod m)
        #
        # Therefore:
        #
        #     m | (x-y)(x+y)
        #
        # Try both gcds.
        # -----------------------------------------------------

        g = math.gcd(
            x - y,
            m
        )

        if 1 < g < m:
            return g

        g = math.gcd(
            x + y,
            m
        )

        if 1 < g < m:
            return g

    # ---------------------------------------------------------
    # No dependency produced a non-trivial factor.
    # ---------------------------------------------------------

    return "Failure"


# =============================================================
# Example
# =============================================================

m = 7 * 11

factor = dixons_algorithm(
    m=m,
    B=5,
    L = [8, 11, 13, 16, 17, 19]
)

print(
    f"Factor found: {factor}"
)