"""Small independent checks of the constructions, using only the standard library."""

from fractions import Fraction as Rat
from itertools import product
from math import ceil, log2, sin


def identity(size):
    return [[int(row == col) for col in range(size)] for row in range(size)]


def multiply(left, right):
    columns = list(zip(*right))
    return [[sum(first * second for first, second in zip(row, col) if first and second)
             for col in columns] for row in left]


def tensor(left, right):
    return [[first * second for first in row for second in other]
            for row in left for other in right]


def accumulate(target, matrix, weight):
    for row, values in enumerate(matrix):
        for col, value in enumerate(values):
            target[row][col] += weight * value


unit = identity(2)
flip = [[0, 1], [1, 0]]
skew = [[0, -1], [1, 0]]
sign = [[1, 0], [0, -1]]


def rotation(parameter):
    cosine = (1 - parameter**2) / (1 + parameter**2)
    sine = 2 * parameter / (1 + parameter**2)
    return cosine, sine


def dense_gate(sites, operations):
    result = [[1]]
    for site in sites:
        result = tensor(result, operations.get(site, unit))
    return result


def recursive(sites, circuit, limit):
    if len(sites) == 1:
        result = identity(2)
        for operations, parameter in circuit:
            assert parameter is None
            result = multiply(operations[sites[0]], result)
        return result
    middle = len(sites) // 2
    left, right = sites[:middle], sites[middle:]
    histories = [(1, 0, [], [])]
    for operations, parameter in circuit:
        first = {site: gate for site, gate in operations.items() if site in left}
        second = {site: gate for site, gate in operations.items() if site in right}
        if not first or not second:
            for _, _, before, after in histories:
                (before if first else after).append((operations, parameter))
            continue
        cosine, sine = rotation(parameter)
        additions = []
        for weight, count, before, after in histories:
            if count < limit:
                additions.append((weight * (cosine - 1), count + 1, before[:], after[:]))
                additions.append((weight * sine, count + 1, before + [(first, None)],
                                  after + [(second, None)]))
        histories.extend(additions)
    size = 2**len(sites)
    result = [[0] * size for _ in range(size)]
    for weight, _, before, after in histories:
        accumulate(result, tensor(recursive(left, before, limit),
                                  recursive(right, after, limit)), weight)
    return result


def check_circuit():
    sites = tuple(range(4))
    circuit = [({0: flip, 1: skew}, Rat(1, 17)), ({0: skew, 3: sign}, Rat(1, 19)),
               ({2: flip, 3: skew}, Rat(-1, 23)), ({1: sign}, None),
               ({1: flip, 2: skew}, Rat(1, 29)), ({0: sign, 1: skew}, Rat(1, 31))]
    direct = identity(16)
    for operations, parameter in circuit:
        gate = dense_gate(sites, operations)
        if parameter is not None:
            cosine, sine = rotation(parameter)
            rotated = [[0] * 16 for _ in sites * 4]
            accumulate(rotated, identity(16), cosine)
            accumulate(rotated, gate, sine)
            gate = rotated
        direct = multiply(gate, direct)
    assert multiply(direct, list(zip(*direct))) == identity(16)
    assert recursive(sites, circuit, 2) == direct
    truncated = recursive(sites, circuit, 1)
    squared = sum((value - approx)**2 for row, other in zip(direct, truncated)
                  for value, approx in zip(row, other))
    assert 0 < squared < Rat(1, 100)


def check_estimates():
    for bound, gap, epsilon in product((1, 7, 101), (Rat(1), Rat(1, 8)),
                                       (Rat(1, 2), Rat(1, 1000))):
        accuracy = gap * epsilon**2 / (4096 * bound)
        width = ceil(8 * bound / gap)
        degree = ceil(log2(4 / accuracy))
        assert Rat(1, 2**degree) <= accuracy / 4
        for index in range(1001):
            angle = gap / bound + (2 - gap / bound) * index / 1000
            average = abs(sin(width * angle / 2) / (width * sin(angle / 2)))
            assert average < 0.5
        assert 2 * (gap / 1024 + 4 * bound * accuracy) <= gap / 128
        assert 2 * bound * accuracy**2 + gap * epsilon**2 / 16 <= gap * epsilon**2 / 4


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without optimization to enable assertions')
    check_circuit()
    check_estimates()
    print('PASS: rational circuit, truncated history, filter and energy checks')
