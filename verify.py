from fractions import Fraction as Rat
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial
from random import Random


def require(condition, message):
    if not condition:
        raise ValueError(message)


def inverse(matrix):
    size = len(matrix)
    rows = [[Rat(value) for value in row] + [Rat(index == col) for col in range(size)]
            for index, row in enumerate(matrix)]
    for col, pivot in enumerate(rows):
        divisor = pivot[col]
        pivot[:] = [value / divisor for value in pivot]
        for row in rows:
            if row is not pivot:
                factor = row[col]
                row[:] = [value - factor * other for value, other in zip(row, pivot)]
    return [row[size:] + [Rat(0)] for row in rows] + [[Rat(0)] * (size + 1)]


def difference(values, pair):
    first, second = pair
    return values[first] - values[second]


def wick_hessian(green, weights, first, second, volt, transverse):
    def evaluate(alpha, beta):
        def entry(row, col):
            return (green[row][col] - alpha * volt[first][row] * volt[first][col]
                    - beta * volt[second][row] * volt[second][col])

        diagonal = [entry(index, index) for index in range(len(green))]
        mean = transverse * sum(diagonal) / 2
        for edge in set(weights) | {first, second}:
            start, end = edge
            weight = weights.get(edge, 0) + alpha * (edge == first) + beta * (edge == second)
            variance = 2 * transverse * (diagonal[start]**2 + diagonal[end]**2
                                         - 2 * entry(start, end)**2)
            mean -= weight * (variance + (transverse * difference(diagonal, edge))**2) / 8
        return mean

    return sum(alpha * beta * evaluate(alpha, beta)
               for alpha, beta in product((-1, 1), repeat=2)) / 4


def bridge(size, weights, dimension):
    pairs = list(combinations(range(size), 2))
    lap = [[0] * size for vertex in range(size)]
    for (first, second), weight in weights.items():
        lap[first][first] += weight
        lap[second][second] += weight
        lap[first][second] -= weight
        lap[second][first] -= weight
    green = inverse([row[:-1] for row in lap[:-1]])
    volt = {pair: [difference(row, pair) for row in green] for pair in pairs}
    transverse = dimension - 1
    balanced = []
    for first, second in combinations(pairs, 2):
        if difference(volt[first], second):
            continue
        left = [value - volt[first][second[0]] for value in volt[first]]
        right = [value - volt[second][first[0]] for value in volt[second]]
        overlap = sum(weight * difference(left, edge)**2 * difference(right, edge)**2
                      for edge, weight in weights.items())
        energy = sum(weight * difference(left, edge)**2 * (right[start]**2 + right[end]**2)
                     for edge, weight in weights.items() for start, end in [edge])
        raw = -sum(weight * difference([value**2 for value in volt[first]], edge)
                   * difference([value**2 for value in volt[second]], edge)
                   for edge, weight in weights.items())
        require(raw == energy and energy >= overlap / 2,
                f'bridge identity mismatch on {first}, {second}')
        coefficient = transverse * (overlap + (transverse - 1) * energy) / 4
        require(coefficient == wick_hessian(green, weights, first, second, volt, transverse),
                f'Wick Hessian mismatch on {first}, {second}')
        balanced.append((first, second, coefficient))
    return balanced


@cache
def moment(dimension, edges):
    if not edges:
        return Rat(1)
    degrees = {vertex: 0 for edge in edges for vertex in edge}
    for start, end in edges:
        degrees[start] += 1
        degrees[end] += 1
    if any(value % 2 for value in degrees.values()):
        return Rat(0)
    site = min(degrees, key=degrees.get)
    neighbors = [start + end - site for start, end in edges if site in (start, end)]
    result = Rat(0)
    for other in neighbors[1:]:
        reduced = list(edges)
        for vertex in (neighbors[0], other):
            reduced.remove(tuple(sorted((site, vertex))))
        if neighbors[0] != other:
            reduced.append(tuple(sorted((neighbors[0], other))))
        result += moment(dimension, tuple(sorted(reduced)))
    return result / (dimension + len(neighbors) - 2)


def series(dimension, weights, first, second):
    def numerator(observable):
        terms = {tuple(sorted(observable)): 1}
        result = []
        for order in range(5):
            result.append(sum(mult * moment(dimension, edges) for edges, mult in terms.items())
                          / factorial(order))
            if order == 4:
                break
            updated = {}
            for edges, mult in terms.items():
                for edge, weight in weights.items():
                    key = tuple(sorted(edges + (edge,)))
                    updated[key] = updated.get(key, 0) + weight * mult
            terms = updated
        return result

    def multiply(left, right):
        return [sum(left[index] * right[order-index] for index in range(order+1))
                for order in range(5)]

    partition = numerator(())
    square = multiply(partition, partition)
    joint = multiply(numerator(first + second), partition)
    separate = multiply(numerator(first), numerator(second))
    answer = []
    for order in range(5):
        answer.append(joint[order] - separate[order] - sum(
            answer[index] * square[order-index] for index in range(order)))
    return answer


def check():
    rng = Random(64)
    for size in (4, 5, 6):
        complete = dict.fromkeys(combinations(range(size), 2), 1)
        for dimension in (2, 3, 4, 5, 10):
            values = bridge(size, complete, dimension)
            expected_count = 3 * comb(size, 4)
            require(len(values) == expected_count,
                    f'expected {expected_count} balanced pairs on K_{size}, got {len(values)}')
            require(all(value == Rat((dimension-1)**2, size**4) for _, _, value in values),
                    f'unexpected cubic coefficient on K_{size}, n={dimension}')
    asymmetric = {(0, 1): 2, (2, 3): 7, (0, 2): 3, (0, 3): 6, (1, 2): 5, (1, 3): 10}
    require(bridge(4, asymmetric, 3) == [((0, 1), (2, 3), Rat(720, 5094049))],
            'asymmetric K_4 bridge check failed')
    for parts, expected_total, expected_zero in (((3, 3), 27, 0), ((2, 4), 33, 3)):
        weights = dict.fromkeys(product(range(parts[0]), range(parts[0], sum(parts))), 1)
        values = bridge(sum(parts), weights, 3)
        zero_count = sum(not value for _, _, value in values)
        require(len(values) == expected_total and zero_count == expected_zero,
                f'K_{parts} bridge counts mismatch: {len(values)}, {zero_count}')
        print(parts, 'balanced', len(values), 'zero', zero_count)
    wheel = dict.fromkeys([(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4), (1, 4)], 1)
    wheel_vals = bridge(5, wheel, 3)
    require(len(wheel_vals) == 5 and all(value > 0 for _, _, value in wheel_vals),
            f'W_4 bridge check failed: {len(wheel_vals)}')
    print('W4 balanced', len(wheel_vals), 'zero', sum(not value for _, _, value in wheel_vals))
    prism = dict.fromkeys([(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5), (0, 3), (1, 4), (2, 5)], 1)
    prism_vals = bridge(6, prism, 3)
    require(len(prism_vals) == 6 and all(value > 0 for _, _, value in prism_vals),
            f'prism bridge check failed: {len(prism_vals)}')
    print('prism balanced', len(prism_vals), 'zero', sum(not value for _, _, value in prism_vals))
    for dimension in (3, 4, 5, 10):
        for size, maximum in ((3, 10), (4, 6), (5, 4)):
            edges = list(combinations(range(size), 2))
            positive = []
            for degree in range(1, maximum+1):
                for monomial in combinations_with_replacement(edges, degree):
                    mean = moment(dimension, monomial)
                    if mean:
                        positive.append((monomial, mean))
            for (first, left), (second, right) in combinations_with_replacement(positive, 2):
                require(moment(dimension, tuple(sorted(first + second))) >= left * right,
                        f'zero-coupling GKS2 failed at n={dimension}, m={size}')
            weights = {edge: rng.randrange(1, 6) for edge in edges}
            probes = [(edges[:1], edges[-1:]), (edges[:2], edges[-2:]),
                      (edges[:1]*2, edges[-1:]*2), (edges[:3]*2, edges[-3:]*2)]
            for first, second in probes:
                coeffs = series(dimension, weights, tuple(first), tuple(second))
                require(next((value for value in coeffs if value), 0) >= 0,
                        f'negative high-temperature leading term on K_{size}')
            print('dimension', dimension, 'vertices', size, 'positive means', len(positive))
            moment.cache_clear()
        for size, support in ((5, lambda left, right: left == 0 or right-left != 2),
                              (6, lambda left, right: left < 3 <= right),
                              (6, lambda left, right: left//3 == right//3 or right-left == 3)):
            pairs = list(combinations(range(size), 2))
            weights = {pair: rng.randrange(1, 6) for pair in pairs if support(*pair)}
            for first, second in [(pairs[:1], pairs[-1:]), (pairs[:2], pairs[-2:]),
                                  (pairs[1:3]*2, pairs[-3:-1]*2)]:
                coeffs = series(dimension, weights, tuple(first), tuple(second))
                require(next((value for value in coeffs if value), 0) >= 0,
                        f'negative sparse high-temperature leading term at m={size}')
            moment.cache_clear()


if __name__ == '__main__':
    check()
