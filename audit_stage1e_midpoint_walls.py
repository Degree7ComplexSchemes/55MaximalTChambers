"""Audit the degree-four vertex moves in the Stage 1e certificates."""
from collections import Counter, defaultdict
from itertools import combinations
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PACKAGE = ROOT / "stage1_20261207e" / "out"
PRIOR = ROOT / "input"


def square_pairs(x, neighbors):
    return [(a, b) for a, b in combinations(sorted(neighbors), 2)
            if all(i + j == 2 * k for i, j, k in zip(a, b, x))]


def stars(triangles):
    result = defaultdict(set)
    for t in triangles:
        for p in t:
            result[p].update(set(t) - {p})
    return result


def transverse_neighbors_have_same_parity(x, pair, neighbors):
    a, b = sorted(neighbors - set(pair))
    assert all((i - j) % 2 == 0 for i, j in zip(a, b)), (x, pair, neighbors)


def determinant(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def check_support(triangles, heights):
    checks = 0
    for a, b, c in triangles:
        orientation = determinant(a, b, c)
        assert abs(orientation) == 1
        for p, h in heights.items():
            if p in (a, b, c):
                continue
            affine_height = orientation * (
                determinant(p, b, c) * heights[a] +
                determinant(a, p, c) * heights[b] +
                determinant(a, b, p) * heights[c]
            )
            assert h > affine_height
            checks += 1
    return checks


def run():
    connections = json.loads((PACKAGE / "tcurve_connections_all.json").read_text())
    original = json.loads((PACKAGE / "tcurve_connections.json").read_text())
    assert all(connections[k][:len(original[k])] == original[k]
               for k in ("orbits", "triangulations", "connections"))
    assert connections["isolated"] == original["isolated"]
    assert connections["points"] == original["points"]
    for name in ("tcurve_connections.json", "tcurve_excursions.json", "tcurve_signature_witnesses.json"):
        assert (PACKAGE / name).read_bytes() == (PRIOR / name).read_bytes(), name
    points = list(map(tuple, connections["points"]))
    index = {p: i for i, p in enumerate(points)}
    triangulations = [stars([list(map(tuple, t)) for t in rec["triangles"]])
                      for rec in connections["triangulations"]]
    result = Counter()
    for edge in connections["connections"]:
        for segment in edge["segments"]:
            tid = segment["tri"]
            adjacency = triangulations[tid]
            height = connections["triangulations"][tid]["heights"]
            mask = segment["start"]
            for i in segment["flips"]:
                x = points[i]
                if min(*x, 7 - sum(x)) > 0:
                    neighbors = adjacency[x]
                    pairs = square_pairs(x, neighbors)
                    assert len(neighbors) == 4 and pairs
                    opposite = [(a, b) for a, b in pairs
                                if ((mask >> index[a]) ^ (mask >> index[b])) & 1]
                    assert opposite
                    result["connection interior moves"] += 1
                    if len(pairs) == 2:
                        result["connection interior moves with two midpoint pairs"] += 1
                        first_height = min(height[index[a]] + height[index[b]] for a, b in pairs)
                        if not any(height[index[a]] + height[index[b]] == first_height
                                   for a, b in opposite):
                            result["connection interior moves needing two-cell repair at supplied heights"] += 1
                        if len(opposite) == 1:
                            result["two midpoint pairs with only one opposite-sign pair"] += 1
                            a, b = opposite[0]
                            if height[index[a]] + height[index[b]] == first_height == sum(
                                    height[index[p]] for p in neighbors - {a, b}):
                                result["ties needing a strict height perturbation"] += 1
                    else:
                        transverse_neighbors_have_same_parity(x, pairs[0], neighbors)
                mask ^= 1 << i
    local = json.loads((ROOT / "local_reductions.json").read_text())
    for record in local["cuts"]:
        adjacency = []
        for rec in record["triangulations"]:
            triangles = [tuple(map(tuple, t)) for t in rec["triangles"]]
            adjacency.append(stars(triangles))
            blocks = [rec["heights"]] if record["kind"] == "convex" else rec["heights"]
            for block in blocks:
                heights = {tuple(p): h for p, h in block}
                sub = [t for t in triangles if set(t) <= heights.keys()]
                assert sub
                result["strict local supporting plane checks"] += check_support(sub, heights)
        for reduction in record["reductions"]:
            for tid, x, y, kind in reduction["moves"]:
                if kind == "I":
                    pairs = square_pairs((x, y), adjacency[tid][x, y])
                    assert pairs
                    result["local interior moves"] += 1
                    if len(pairs) == 2:
                        result["local interior moves with two midpoint pairs"] += 1
                    else:
                        transverse_neighbors_have_same_parity((x, y), pairs[0], adjacency[tid][x, y])
    assert result["connection interior moves needing two-cell repair at supplied heights"] == 0
    print(dict(result))
    print("Original census orbits, triangulations, and chains are unchanged prefixes.")


if __name__ == "__main__":
    run()
