from itertools import combinations
from fractions import Fraction

import numpy as np
from scipy.optimize import differential_evolution
from scipy.special import roots_jacobi

from verify import inverse


def optimize(size, rng):
    left, right = np.triu_indices(size, 1)
    target = (2, 3) if size >= 4 else (0, 2)
    start, end = target

    def ratio(logs, exact=False):
        values = np.exp(logs)
        if exact:
            values = np.array([Fraction(float(value)) for value in values], dtype=object)
        matrix = np.zeros((size, size), dtype=values.dtype)
        matrix[left, right] = -values[size:]
        matrix += matrix.T.copy()
        np.fill_diagonal(matrix, values[:size] - matrix.sum(1))

        def solve(source):
            if exact:
                return np.array(inverse(source), dtype=object)[:-1, :-1]
            return np.linalg.inv(source)

        green = solve(matrix)
        wick = green[0, start]*green[1, end] + green[0, end]*green[1, start]
        projection = 2*(green[0]*green[1]) @ solve(green**2) @ (green[start]*green[end])
        return (wick - projection) / wick

    result = differential_evolution(ratio, [(-3, 3)]*(size + len(left)), seed=rng,
                                    popsize=6, maxiter=60, polish=False)
    checked = ratio(result.x, True)
    print('optimized', size, result.fun, float(checked), flush=True)
    if checked < 0:
        print(result.x.tolist(), checked)


def spherical(size, mask, rng):
    left, right = np.triu_indices(size, 1)
    minimum = np.inf
    for repeat in range(40):
        weights = np.zeros((256, size, size))
        weights[:, left, right] = mask * np.exp(rng.uniform(-3, 3, (256, len(left))))
        weights += weights.transpose(0, 2, 1).copy()
        killing = np.exp(rng.uniform(-2, 2, (256, size)))
        green = np.linalg.inv(np.eye(size) * (weights.sum(2) + killing)[:, :, None] - weights)
        scale = np.sqrt(green.diagonal(axis1=1, axis2=2))
        gram = green / scale[:, :, None] / scale[:, None, :]
        vectors = gram[:, left] * gram[:, right]
        wick = gram[:, left[:, None], left] * gram[:, right[:, None], right]
        wick += gram[:, left[:, None], right] * gram[:, right[:, None], left]
        answer = wick - 2 * vectors @ np.linalg.inv(gram**2) @ vectors.transpose(0, 2, 1)
        minimum = min(minimum, answer.min())
    return minimum


def grid(size, dimension, order):
    columns = []
    weights = 1
    for vertex in range(1, size):
        for axis in range(vertex):
            remaining = dimension - axis
            if remaining == 1:
                nodes, mass = np.array([-1., 1.]), np.ones(2)
            else:
                power = (remaining - 3) / 2
                nodes, mass = roots_jacobi(order, power, power)
            columns = [np.repeat(column, len(nodes)) for column in columns]
            columns.append(np.tile(nodes, np.size(weights)))
            weights = np.kron(weights, mass / mass.sum())
    basis = []
    for vertex in range(size):
        radius = np.ones_like(weights)
        coords = []
        for axis in range(vertex):
            cosine = columns.pop(0)
            coords.append(radius * cosine)
            radius = radius * np.sqrt(1 - cosine**2)
        basis.append(coords + [radius])
    dots = [sum(first * second for first, second in zip(row, other))
            for row, other in combinations(basis, 2)]
    return np.array(dots), weights


def integrate(size, dimension, order, rng):
    dots, mass = grid(size, dimension, order)
    count = len(dots)
    powers = list(np.eye(count, dtype=int))
    for degree in (2, 3, 5, 8, 14, 24):
        powers.extend(rng.multinomial(degree, np.ones(count) / count, 5))
    values = np.array([np.prod([row**power for row, power in zip(dots, multi) if power], axis=0)
                       for multi in powers])
    minimum = np.inf
    for repeat in range(12):
        weights = mass * np.exp(np.exp(rng.uniform(-2, 1.5, count)) @ dots)
        weights /= weights.sum()
        means = values @ weights
        cov = (values * weights) @ values.T - np.outer(means, means)
        minimum = min(minimum, cov.min())
    return minimum


if __name__ == '__main__':
    random = np.random.default_rng(64)
    for vertices in range(3, 9):
        print('complete', vertices, spherical(vertices, 1, random), flush=True)
    for name, vertices, rule in [('wheel', 5, lambda first, second: first == 0 or second-first != 2),
                                 ('prism', 6, lambda first, second: first//3 == second//3 or second-first == 3),
                                 ('bipartite', 6, lambda first, second: first < 3 <= second)]:
        mask = [rule(*pair) for pair in combinations(range(vertices), 2)]
        print(name, spherical(vertices, mask, random), flush=True)
    for dim in (3, 4, 5, 6, 10, 50):
        for number, resolution in ((3, 18), (4, 6)):
            print('grid', number, dim, integrate(number, dim, resolution, random), flush=True)
        samples, masses = grid(3, dim, 22)
        tilted = masses * np.exp(dim * 0.25 * samples.sum(0))
        tilted /= tilted.sum()
        print('scaled triangle', dim, dim * ((samples[0]*samples[1]) @ tilted
                                            - (samples[0] @ tilted)*(samples[1] @ tilted)))
    for vertices in range(3, 9):
        optimize(vertices, random)
