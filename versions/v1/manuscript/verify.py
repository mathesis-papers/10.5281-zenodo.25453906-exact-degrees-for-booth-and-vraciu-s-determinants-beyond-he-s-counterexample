"""Exact finite checks for the Booth and Vraciu determinant. Python >= 3.8."""
from math import comb, factorial, prod
from fractions import Fraction


def matrix(K, L, a, eps, t):
    def row(i):
        left = []
        for j in range(1, 2*L-a+1):
            k = i-j+K if i <= L else j-i+L-K
            left.append(comb(t, k) if k >= 0 else 0)
        right = []
        for ell in range(a):
            if i <= L:
                exponent, x = L-K+i-ell, t+L-i+ell
            else:
                exponent, x = i-K-ell+eps, 2*L-i+ell
            right.append((-1 if exponent % 2 else 1) * comb(x, a-1))
        return left + right
    return [row(i) for i in range(1, 2*L+1)]


def determinant(A):
    """Fraction-free elimination with row swaps."""
    sign = previous = 1
    n = len(A)
    for k in range(n-1):
        if not A[k][k]:
            r = next((i for i in range(k+1, n) if A[i][k]), None)
            if r is None:
                return 0
            A[r], A[k] = A[k], A[r]
            sign = -sign
        p = A[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                q, rem = divmod(p*A[i][j] - A[i][k]*A[k][j], previous)
                if rem:
                    raise ArithmeticError("inexact division")
                A[i][j] = q
        previous = p
    return sign*A[-1][-1]


def prediction(K, L, a, eps):
    delta = L-K
    c = delta-K+2*a
    degrees = [L*L-a*delta+h*(c-3*h) for h in range(a+1)]
    d = max(degrees)

    def V(n):
        return prod(factorial(i) for i in range(n))

    def F(n, s):
        return Fraction(V(n)*V(s), V(n+s))

    lead = 0
    for h, degree in enumerate(degrees):
        if degree == d:
            sign = -1 if (h*delta+(a-h)*(eps-K)) % 2 else 1
            lead += (sign * Fraction(V(h)*V(a-h), V(a)) *
                     F(L-h, K+h) * F(L-a+h, delta-h))
    zero = L == 2*K+a and a % 2 == 1 and eps == 0
    if (lead == 0) != zero:
        raise ValueError("inconsistent leading sum")
    return (-1 if zero else d), lead


def check(K, L, a, eps):
    delta = L-K
    # Maximum lower binomial index in each top row and bottom left row.
    bound = sum(max(i-1+K, a-1) for i in range(1, L+1))
    bound += sum(max(0, 2*L-a-i+delta) for i in range(L+1, 2*L+1))
    values = [determinant(matrix(K, L, a, eps, t)) for t in range(bound+1)]
    degree = -1
    lead = 0
    for order in range(bound+1):
        if values[0]:
            degree = order
            lead = Fraction(values[0], factorial(order))
        if (K, L, a, order) == (5, 10, 5, 83):
            residue = values[0] % 1000003
            print("epsilon", eps, "difference 83 modulo 1000003 =", residue)
            if residue != (375536, 624467)[eps]:
                raise ValueError("unexpected residue")
        values = [y-x for x, y in zip(values, values[1:])]
    expected = prediction(K, L, a, eps)
    if (degree, lead) != expected:
        raise ValueError((K, L, a, eps, degree, lead, expected))
    if L <= 2*K:
        c = delta-K+2*a
        if (degree == L*L-a*delta+max(0, c-3)) != (c <= 9):
            raise ValueError("cutoff mismatch")
    return degree if degree >= 0 else "zero polynomial"


if __name__ == "__main__":
    cases = [(k, k+d, a) for k in range(1, 6)
             for d in range(1, k+1) for a in range(1, d+1)]
    extra = [(k, l, a) for l in range(3, 10) for k in range(1, (l+1)//2)
             for a in range(1, l-k+1)] + [(5, 11, 5)]
    for triple in cases + extra:
        degrees = [check(*triple, e) for e in (0, 1)]
        if triple in [(4, 7, 2), (5, 10, 5), (5, 11, 5), (1, 3, 1), (1, 9, 2)]:
            print(triple, "degrees", degrees)
    print(len(cases), "original and", len(extra), "extended triples, both parities")
    print("All degrees, signed leading coefficients and zero cases agree.")
