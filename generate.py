"""Write explicit unweighted Kuramoto graphs and approximate phases."""
import argparse
from itertools import combinations
from math import atan2, pi, tau
from pathlib import Path


def write_submission(output, sizes, phases, adjacent):
    output.mkdir(parents=True, exist_ok=True)
    labels = [(group, index) for group, size in enumerate(sizes) for index in range(size)]
    with (output / "graph.txt").open("w", encoding="ascii") as graph:
        print("n", len(labels), file=graph)
        print("nonedges", file=graph)
        for (u, left), (v, right) in combinations(enumerate(labels), 2):
            if not adjacent(left, right):
                print(u, v, file=graph)
    origin = phases[0]
    with (output / "theta.txt").open("w", encoding="ascii") as theta:
        for group, _ in labels:
            print(format(phases[group] - origin, ".17g"), file=theta)


def baseline(output):
    n, radius = 166, 56

    def adjacent(left, right):
        distance = right[0] - left[0]
        return min(distance, n - distance) <= radius

    write_submission(output, [1] * n, [tau * j / n for j in range(n)], adjacent)


def canale(output, size):
    """Reproduce Canale's four edge types from the paper, using cyclic shifts."""
    partial = (size - 1) // 2
    alpha = atan2(size, size - partial)

    def adjacent(left, right):
        g, i = left
        h, j = right
        distance = (h - g) % 8
        if distance in (0, 1, 2, 6, 7):
            return True
        if (g + (5 if g % 2 == 0 else 3)) % 8 == h:
            return (j - i) % size < partial
        return False

    phases = [(group // 2) * (pi / 2) + (group % 2) * alpha for group in range(8)]
    write_submission(output, [size] * 8, phases, adjacent)


def split(output, size, anchor, a, b, c, d, k0, k1, p, q, r):
    """Seven clusters: A and C reflect about the axis through B and W."""
    counts = {(0, 1): size, (2, 3): size, (4, 5): size,
              (0, 2): a, (0, 3): b, (1, 2): c, (1, 3): d,
              (3, 5): a, (2, 5): b, (3, 4): c, (2, 4): d}
    totals = {0: round(size * (anchor - k0)), 1: round(size * (anchor - k1))}
    totals[5], totals[4] = totals[0], totals[1]

    def adjacent(left, right):
        g, i = left
        h, j = right
        if g == h:
            return True
        if h == 6:
            if g not in totals:
                return False
            start = i * totals[g] // size
            end = (i + 1) * totals[g] // size
            return (j - start) % anchor >= end - start
        shift = i - j if g in (2, 3) and h in (4, 5) else j - i
        return shift % size < counts.get((g, h), 0)

    phases = [p, q, r, pi-r, pi-q, pi-p, -pi/2]
    write_submission(output, [size] * 6 + [anchor], phases, adjacent)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("family", choices=("baseline", "canale", "split"))
    parser.add_argument("output", type=Path)
    parser.add_argument("parameters", nargs="*")
    args = parser.parse_args()
    if args.family == "baseline":
        baseline(args.output)
    elif args.family == "canale":
        canale(args.output, int(args.parameters[0]))
    else:
        split(args.output, *map(int, args.parameters[:6]), *map(float, args.parameters[6:]))
