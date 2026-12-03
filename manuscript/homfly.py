"""HOMFLY polynomial of the braid in Theorem 1, in Morton's skein convention."""

from collections import Counter
from functools import cache

from verify import BRAID


def product(terms, generator):
    index = abs(generator) - 1
    result = Counter()
    for (perm, z_degree), coefficient in terms.items():
        left, right = perm[index:index + 2]
        swapped = perm[:index] + (right, left) + perm[index + 2:]
        result[swapped, z_degree] += coefficient
        correction = int(left > right) - int(generator < 0)
        if correction:
            result[perm, z_degree + 1] += correction * coefficient
    return {term: value for term, value in result.items() if value}


@cache
def trace(perm):
    strands = len(perm)
    if strands == 1:
        return {(0, 0): 1}
    position = perm.index(strands)
    smaller = perm[:position] + perm[position + 1:]
    result = Counter()
    if position == strands - 1:
        for (v_degree, z_degree), coefficient in trace(smaller).items():
            result[v_degree - 1, z_degree - 1] += coefficient
            result[v_degree + 1, z_degree - 1] -= coefficient
    else:
        terms = {(smaller, 0): 1}
        for generator in range(strands - 2, position, -1):
            terms = product(terms, generator)
        for (basis, z_shift), multiplier in terms.items():
            for (v_degree, z_degree), coefficient in trace(basis).items():
                result[v_degree - 1, z_degree + z_shift] += multiplier * coefficient
    return {term: value for term, value in result.items() if value}


def homfly(strands, word):
    terms = {(tuple(range(1, strands + 1)), 0): 1}
    for generator in word:
        terms = product(terms, generator)
    writhe = sum(1 if generator > 0 else -1 for generator in word)
    polynomial = Counter()
    for (perm, z_shift), multiplier in terms.items():
        for (v_degree, z_degree), coefficient in trace(perm).items():
            polynomial[v_degree + writhe, z_degree + z_shift] += multiplier * coefficient
    return {term: value for term, value in polynomial.items() if value}


def main():
    assert homfly(1, ()) == {(0, 0): 1}
    assert homfly(2, ()) == {(-1, -1): 1, (1, -1): -1}
    assert homfly(2, (1,)) == homfly(2, (-1,)) == {(0, 0): 1}
    assert homfly(3, (1, 2, 1)) == homfly(3, (2, 1, 2))
    polynomial = homfly(4, BRAID)
    assert polynomial == homfly(4, BRAID[1:] + BRAID[:1])
    assert polynomial == homfly(5, BRAID + (4,)) == homfly(5, BRAID + (-4,))
    print('v-degree z-degree coefficient')
    for (v_degree, z_degree), coefficient in sorted(polynomial.items()):
        print(v_degree, z_degree, coefficient)
    print('v-degree interval:', min(term[0] for term in polynomial), max(term[0] for term in polynomial))
    print('maximum z-degree:', max(term[1] for term in polynomial))


if __name__ == '__main__':
    main()
