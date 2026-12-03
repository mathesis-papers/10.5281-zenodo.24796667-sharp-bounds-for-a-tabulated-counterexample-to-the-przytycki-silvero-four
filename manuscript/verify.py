"""Upper unreduced Khovanov rows of the displayed closed braid over Z."""

from collections import Counter
from itertools import combinations, product


BRAID = (1, 2, 1, 1, -3, 2, 2, -3, 2, 1, 2)
STRANDS = 4
LENGTH = len(BRAID)
NEGATIVE = sum(generator < 0 for generator in BRAID)
SHIFT = LENGTH - 3 * NEGATIVE


def require(condition):
    if not condition:
        raise ValueError('Integral cube identity failed')


def circles(mask):
    """Connected components of the cyclic seam graph, as sets of vertices."""
    count = STRANDS * LENGTH
    neighbors = [set() for vertex in range(count)]
    for level, generator in enumerate(BRAID):
        upper = STRANDS * level
        lower = (upper + STRANDS) % count
        left = abs(generator) - 1
        cupcap = bool(mask & (1 << level)) == (generator > 0)
        edges = [(upper + lane, lower + lane) for lane in range(STRANDS)
                 if not (cupcap and left <= lane <= left + 1)]
        if cupcap:
            edges += [(upper + left, upper + left + 1),
                      (lower + left, lower + left + 1)]
        for first, second in edges:
            neighbors[first].add(second)
            neighbors[second].add(first)
    unseen = set(range(count))
    components = []
    while unseen:
        first = min(unseen)
        pending = [first]
        component = {first}
        unseen.remove(first)
        while pending:
            for vertex in sorted(neighbors[pending.pop()] & unseen):
                unseen.remove(vertex)
                pending.append(vertex)
                component.add(vertex)
        components.append(frozenset(component))
    return tuple(components)


def terms(src, dst, labels):
    """The tensor labels of the signed edge before multiplying by its sign."""
    common = set(src) & set(dst)
    before = [circle for circle in src if circle not in common]
    after = [circle for circle in dst if circle not in common]
    unchanged = set(labels) & common
    if len(before) == 2 and len(after) == 1:
        require(before[0] | before[1] == after[0])
        powers = sum(circle in labels for circle in before)
        if powers < 2:
            yield frozenset(unchanged | (set(after) if powers else set()))
    elif len(before) == 1 and len(after) == 2:
        require(after[0] | after[1] == before[0])
        if before[0] in labels:
            yield frozenset(unchanged | set(after))
        else:
            for circle in after:
                yield frozenset(unchanged | {circle})
    else:
        raise ValueError('Edge is neither a merge nor a split')


def signed_row(quantum, resolutions, top):
    basis = [[] for stage in range(LENGTH + 1)]
    for mask, components in enumerate(resolutions):
        difference = top[mask] - quantum
        if difference >= 0 and not difference % 2:
            stage = mask.bit_count()
            for marked in combinations(components, difference // 2):
                basis[stage].append((mask, frozenset(marked)))
    positions = [{state: index for index, state in enumerate(stage)} for stage in basis]
    matrices = []
    for stage in range(LENGTH):
        matrix = [[0] * len(basis[stage]) for state in basis[stage + 1]]
        for column, (mask, labels) in enumerate(basis[stage]):
            for crossing in range(LENGTH):
                bit = 1 << crossing
                if not mask & bit:
                    target = mask | bit
                    sign = (-1) ** ((mask & (bit - 1)).bit_count())
                    for out_labels in terms(resolutions[mask], resolutions[target], labels):
                        matrix[positions[stage + 1][target, out_labels]][column] += sign
        matrices.append(matrix)
    return list(map(len, basis)), matrices


def check_complex(sizes, matrices):
    for degree, (first, second) in enumerate(zip(matrices, matrices[1:])):
        for row, column in product(second, range(sizes[degree])):
            require(sum(coef * first[index][column] for index, coef in enumerate(row)) == 0)


def cancel(sizes, matrices):
    """Split off elementary integral complexes with differential +1 or -1."""
    cancellations = []
    for degree, matrix in enumerate(matrices):
        count = 0
        while True:
            pivot = next(((row, col) for row, values in enumerate(matrix)
                          for col, value in enumerate(values) if abs(value) == 1), None)
            if pivot is None:
                break
            row, col = pivot
            pivot_values = matrix.pop(row)
            factor = pivot_values.pop(col)
            for values in matrix:
                coeff = values.pop(col) * factor
                if coeff:
                    for index, value in enumerate(pivot_values):
                        values[index] -= coeff * value
            if degree:
                matrices[degree - 1].pop(col)
            if degree + 1 < len(matrices):
                for values in matrices[degree + 1]:
                    values.pop(row)
            sizes[degree] -= 1
            sizes[degree + 1] -= 1
            count += 1
        cancellations.append(count)
    require(not any(value for matrix in matrices for row in matrix for value in row))
    return cancellations


def main():
    resolutions = [circles(mask) for mask in range(1 << LENGTH)]
    top = [mask.bit_count() + SHIFT + len(components)
           for mask, components in enumerate(resolutions)]
    require(max(top) == 21 and all(quantum % 2 == 1 for quantum in top))
    print(f'{len(resolutions)} resolutions; maximum label grading {max(top)}; all gradings odd.')
    print('Upper grading counts:', sorted(Counter(top).items()))
    for quantum in (21, 19, 17):
        sizes, matrices = signed_row(quantum, resolutions, top)
        check_complex(sizes, matrices)
        print(f'J={quantum}; basis sizes by resolution weight:', sizes)
        print('Unit cancellations:', cancel(sizes, matrices))
        ranks = {index - NEGATIVE: rank for index, rank in enumerate(sizes) if rank}
        require(ranks == ({5: 2, 6: 1} if quantum == 17 else {}))
        print('Integral ranks by normalized homological degree:', ranks)
    writhe = LENGTH - 2 * NEGATIVE
    require((writhe - 2 * 5, writhe - 2 * 6, 3 * writhe - 2 * 17) == (-3, -5, -13))
    print('Framed row j=-13: Z^2 at i=-3 and Z at i=-5; zero elsewhere in this row.')


if __name__ == '__main__':
    main()
