"""Free Time, version 1.0. Run with Python 3.10 or later. No dependencies.

Original code by Maladroit, 2026. MIT license, see ../LICENSE.txt.
Earlier 5 by 5 Langton's ant census by evanmack45:
https://github.com/evanmack45/langtons-ant-highway
"""


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_cubes():
    """Reconstruct every binary 4 × 3 × 3 grid with these 33 line counts."""
    from itertools import product

    # Rows and columns are (z, y), (z, x), (y, x), respectively.
    # All coordinates increase, starting at (x, y, z) = (-2, -1, -1).
    along_x = ("220", "332", "020")
    along_y = ("1210", "1322", "0110")
    along_z = ("1211", "1321", "0110")

    # Each tuple of three rows is one horizontal layer, starting at z = -1.
    a = (("##..", ".##.", "...."),
         (".###", "##.#", ".##."),
         ("....", ".##.", "...."))
    b = ((".##.", "##..", "...."),
         ("##.#", ".###", ".##."),
         ("....", ".##.", "...."))

    def counts(lines):
        return "".join(str(line.count("#")) for line in lines)

    # Try every layer before imposing any connectivity condition.
    choices = [[], [], []]
    for bits in product(".#", repeat=12):
        layer = tuple("".join(bits[i:i + 4]) for i in (0, 4, 8))
        rows, columns = counts(layer), counts(zip(*layer))
        for i in range(3):
            if rows == along_x[i] and columns == along_y[i]:
                choices[i].append(layer)
    require([len(c) for c in choices] == [2, 5, 1], "Layer counts differ")

    matches = set()
    for stack in product(*choices):
        vertical = tuple(counts(zip(*rows)) for rows in zip(*stack))
        if vertical == along_z:
            matches.add(stack)
    require(matches == {a, b}, "The scans must admit exactly A and B")

    def reachable(cells, start):
        seen = {start}
        todo = [start]
        while todo:
            x, y, z = todo.pop()
            for p in ((x - 1, y, z), (x + 1, y, z), (x, y - 1, z),
                      (x, y + 1, z), (x, y, z - 1), (x, y, z + 1)):
                if p in cells and p not in seen:
                    seen.add(p)
                    todo.append(p)
        return seen

    # One empty cell of padding on every side connects all exterior air.
    box = set(product(range(-3, 3), range(-2, 3), range(-2, 3)))
    for label, stack, pocket, diagonal in (
        ("A", a, {(0, 0, 0)}, 1),
        ("B", b, set(), 2),
    ):
        solid = {(x, y, z) for z, layer in enumerate(stack, -1)
                 for y, row in enumerate(layer, -1)
                 for x, cell in enumerate(row, -2) if cell == "#"}
        require(len(solid) == 14, f"{label} needs 14 cubes")
        require(reachable(solid, min(solid)) == solid, f"{label} is disconnected")
        air = box - solid
        trapped = air - reachable(air, (-3, -2, -2))
        require(trapped == pocket, f"{label} has the wrong trapped cells")
        hits = sum(x == y == z for x, y, z in solid)
        require(hits == diagonal, f"{label} has the wrong diagonal count")


def verify_circle():
    from itertools import combinations, product

    # Columns follow the same people, A through J, in both arrangements.
    first = (0, 1, 3, 4, 12, 15, 19, 22, 24, 27)
    second = (22, 0, 1, 21, 10, 25, 18, 3, 34, 13)

    def distance(x, y):
        gap = abs(x - y)
        return min(gap, 36 - gap)

    def reports(points):
        return tuple(tuple(sorted(distance(x, y) for y in points if y != x))
                     for x in points)

    for points in (first, second):
        require(len(points) == len(set(points)) == 10 and
                all(0 <= x < 36 for x in points), "Need ten distinct marks")
    rows = reports(first)
    require(rows == reports(second), "Reports differ by person")
    require(len(set(rows)) == 10, "Reports must identify their owners")
    require(rows[0] == (1, 3, 4, 9, 12, 12, 14, 15, 17), "Unexpected A report")

    # Rotate A to zero. Reflect so its unique nearest neighbor is at 1.
    # Both marks 12 and 24 are forced by the two distances of 12.
    choices = [(d, 36 - d) for d in (3, 4, 9, 14, 15, 17)]
    target = sorted(rows)
    solutions = []
    tested = 0
    for marks in product(*choices):
        candidate = (0, 1, 12, 24) + marks
        tested += 1
        if sorted(reports(candidate)) == target:
            solutions.append(candidate)
    require(tested == 64 and len(solutions) == 2, "Expected two of 64 arrangements")

    def canonical(points):
        # Anchor A and reflect if needed to put its nearest neighbor at +1.
        shifted = {(x - points[0]) % 36 for x in points}
        if 1 not in shifted:
            shifted = {(-x) % 36 for x in shifted}
        return tuple(sorted(shifted))

    require({tuple(sorted(s)) for s in solutions} == {canonical(first), canonical(second)},
            "The two solutions must match the drawings")

    distances = {}
    for i, j in combinations(range(10), 2):
        distances[i, j] = (distance(first[i], first[j]), distance(second[i], second[j]))
    require(distances[0, 1] == (1, 14), "A and B must distinguish the arrangements")
    require(distances[0, 4] == (12, 12), "A and E must give the same answer")
    changed = sum(x != y for x, y in distances.values())
    require(len(distances) == 45 and changed == 34, "Expected 34 of 45 pairs to differ")

    # A pair changes parity exactly when one member has an opposite and the other does not.
    odd_changes = 0
    for (i, j), (x, y) in distances.items():
        crosses_groups = (18 in rows[i]) != (18 in rows[j])
        parity_changes = x % 2 != y % 2
        require(crosses_groups == parity_changes, "Parity rule failed")
        odd_changes += parity_changes
    require(odd_changes == 24, "Expected 24 pairs to change parity")
    return "Circle: two of 64 arrangements match, 34 of 45 pairs differ, 24 change parity"


def _check_ant_start(seed, onset):
    """Prove that the color sequence first becomes 104-periodic at onset."""
    label = f"seed {seed}, onset {onset}"
    require(0 <= seed < 2**25 and onset > 0, f"Invalid start: {label}")
    black = {(i % 5 - 2, i // 5 - 2) for i in range(25) if seed & (1 << i)}
    directions = ((0, -1), (1, 0), (0, 1), (-1, 0))
    x = y = heading = 0
    period = 104
    footprint = set()
    reads = bytearray()

    for t in range(onset + period):
        if t == onset:
            x0, y0, h0 = x, y, heading
            before = black.copy()
        if t >= onset:
            footprint.add((x, y))
        dark = (x, y) in black
        reads.append(dark)
        heading = (heading + (-1 if dark else 1)) % 4
        black.symmetric_difference_update({(x, y)})
        vx, vy = directions[heading]
        x, y = x + vx, y + vy

    dx, dy = x - x0, y - y0
    require(heading == h0 and abs(dx) == abs(dy) == 2, f"Wrong motion: {label}")
    require(reads[onset - 1] != reads[-1], f"Earlier onset possible: {label}")
    word = reads[onset:]
    require(word not in (word + word)[1:-1], f"Shorter period: {label}")

    # Align the two boards. They must agree on U, the union of all forward
    # translates F + kD of the footprint F by the displacement D, k >= 0.
    # Both runs then flip the same cells in F. Since U + D is contained in U,
    # they still agree after realignment, proving repetition by induction.
    aligned = {(x - dx, y - dy) for x, y in black}
    for a, b in before ^ aligned:
        for u, v in footprint:
            k, remainder = divmod(a - u, dx)
            require(remainder != 0 or k < 0 or b != v + k * dy,
                    f"Future color conflict: {label}")


def verify_ant():
    """Check the original board, blank control and all 25 one-square changes."""
    seed = 21594781
    _check_ant_start(seed, 233232)
    _check_ant_start(0, 9977)
    # Row-major from the top left. Bit 0 is the first square, 1 means black.
    scores = (
        11647, 1238,  4976,   585, 21288,
         6535, 1703,  2484,  2078,   389,
         9784, 2027,   855,  1473,   425,
         7802, 7324, 39993,  7245,  1714,
         2253,  624,   613,   589,   754,
    )
    require(len(scores) == 25, "Incomplete ant table")
    for bit, onset in enumerate(scores):
        _check_ant_start(seed ^ (1 << bit), onset)
    require(sum(t < 1000 for t in scores) == 8, "Wrong count below 1,000")
    require([(i, t) for i, t in enumerate(scores) if t < 400] == [(9, 389)],
            "Wrong winning square or score")


if __name__ == "__main__":
    verify_cubes()
    print("Cubes: exactly two solutions, trapped cells 1 and 0, diagonal counts 1 and 2")
    print(verify_circle())
    verify_ant()
    print("Ant: 27 starts certified, only row 2 column 5 beats 400 steps (389)")
