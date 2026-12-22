"""Marked abelian extensions and partial measurements on their finite Ext group."""
from itertools import combinations
from math import gcd, lcm, prod

from sympy import Matrix, ZZ, diag, zeros
from sympy.matrices.normalforms import (
    hermite_normal_form, smith_normal_decomp, smith_normal_form,
)


def _require(condition, msg="invalid integral request"):
    if not condition:
        raise ValueError(msg)


def _vector(x, size=None):
    _require(type(x) is list and (size is None or len(x) == size))
    _require(all(type(i) is int for i in x), "expected exact JSON integers")
    return x


def _parse(q):
    keys = {"lower", "upper", "block", "readings", "probes", "candidates", "budget"}
    _require(type(q) is dict and {"lower", "upper"} <= q.keys() <= keys)
    _require(("block" in q) != ("readings" in q), "supply either block or readings")
    a, b = _vector(q["lower"]), _vector(q["upper"])
    _require(a and b and all(x == 0 or x >= 2 for x in a) and all(x >= 2 for x in b))
    g = [gcd(x, y) for x in a for y in b]
    probes, options = q.get("probes", []), q.get("candidates", [])
    _require(type(probes) is list and type(options) is list)
    _require(len(options) <= 10, "exact catalogue search supports up to ten candidates")
    for rows, candidate in ((probes, False), (options, True)):
        for row in rows:
            keys = {"weights", "modulus"} | ({"cost"} if candidate else set())
            _require(type(row) is dict and row.keys() == keys)
            m, w = row["modulus"], _vector(row["weights"], len(g))
            _require(type(m) is int and m >= 2)
            _require(all((u * d) % m == 0 for u, d in zip(w, g)),
                     "probe depends on the representative of a marked class")
            if candidate:
                _require(type(row["cost"]) is int and row["cost"] >= 0)
    budget = q.get("budget", sum(t["cost"] for t in options))
    _require(type(budget) is int and budget >= 0)
    actual = None
    if "block" in q:
        c = q["block"]
        _require(type(c) is list and len(c) == len(a))
        flat = [x for row in c for x in _vector(row, len(b))]
        actual = [-x % d for x, d in zip(flat, g)]
        readings = _observe(actual, probes)
    else:
        readings = _vector(q["readings"], len(probes))
        _require(all(0 <= x < p["modulus"] for x, p in zip(readings, probes)),
                 "readings must be canonical residues")
    return a, b, g, probes, options, budget, actual, readings


def _observe(x, probes):
    return [sum(a*b for a, b in zip(x, p["weights"])) % p["modulus"] for p in probes]


def _solve(g, probes, readings):
    """Solve W x + M z = y. A failed Smith divisibility test is a dual witness."""
    if not probes:
        return [0] * len(g), None
    w = Matrix([p["weights"] for p in probes])
    m = diag(*(p["modulus"] for p in probes))
    s, u, v = smith_normal_decomp(w.row_join(m), domain=ZZ)
    y = u * Matrix(readings)
    t = zeros(v.rows, 1)
    for i, yi in enumerate(y):
        d = abs(int(s[i, i]))
        if yi % d:
            return None, {"combination": list(map(int, u.row(i))),
                          "modulus": d, "residue": int(yi % d)}
        t[i] = yi // s[i, i]
    return [int(x) % d for x, d in zip(v*t, g)], None


def _invariants(matrix):
    return [abs(int(i)) for i in smith_normal_form(matrix, domain=ZZ).diagonal()
            if abs(i) > 1]


def _extension(a, b, x):
    c = Matrix(len(a), len(b), x)
    presentation = diag(*a, *b)
    presentation[:len(a), len(a):] = -c
    return {"class": x, "splits": not any(x),
            "middle": {"free_rank": a.count(0), "torsion": _invariants(presentation)}}


def _dual(g, probes):
    # Character coordinates for the pairing sum_i x_i v_i / g_i.
    mat = diag(*g)
    for p in probes:
        col = Matrix([d*w // p["modulus"] for d, w in zip(g, p["weights"])])
        mat = mat.row_join(col)
    return mat


def _ambiguity(g, basis):
    s, u, _ = smith_normal_decomp(basis, domain=ZZ)
    inv = u.inv()
    factors, generators, repair = [], [], []
    for j in range(len(g)):
        h = abs(int(s[j, j]))
        if h == 1:
            continue
        factors.append(h)
        generators.append([(d * int(u[j, i]) // h) % d for i, d in enumerate(g)])
        v = [int(c) % d for c, d in zip(inv.col(j), g)]
        m = lcm(*(d // gcd(c, d) for c, d in zip(v, g)))
        repair.append({"weights": [c*m // d for c, d in zip(v, g)], "modulus": m})
    return {"count": prod(factors), "invariant_factors": factors,
            "kernel_generators": generators, "minimum_extra_probes": len(factors),
            "repair": repair, "dual_basis": [list(map(int, row)) for row in basis.tolist()]}


def _choose(g, probes, options, budget):
    # Same column lattice implies identical gains under every continuation.
    initial = hermite_normal_form(_dual(g, probes))
    states = {tuple(initial): (0, (), initial)}
    for i, option in enumerate(options):
        column = _dual(g, [option]).col(-1)
        for cost, ids, h in list(states.values()):
            updated = cost + option["cost"]
            if updated > budget:
                continue
            new = hermite_normal_form(h.row_join(column))
            key, selected = tuple(new), ids + (i,)
            old = states.get(key)
            if old is None or (updated, len(selected), selected) < (old[0], len(old[1]), old[1]):
                states[key] = (updated, selected, new)
    cost, ids, chosen = min(states.values(), key=lambda t: (
        prod(t[2].diagonal()), t[0], len(t[1]), t[1]))
    return initial, cost, list(ids), chosen


def build(request: dict) -> dict:
    a, b, g, probes, options, budget, actual, readings = _parse(request)
    x, obstruction = _solve(g, probes, readings)
    out = {"class_moduli": g, "rank_only_count": prod(g), "readings": readings,
           "consistent": x is not None}
    if obstruction:
        return {**out, "fiber_count": 0, "obstruction": obstruction}
    base, cost, ids, chosen = _choose(g, probes, options, budget)
    ambiguity = _ambiguity(g, base)
    # Use an observation-derived representative even when the true class was supplied.
    out.update({"representative": _extension(a, b, x), "ambiguity": ambiguity,
                "fiber_count": ambiguity["count"],
                "design": {"indices": ids, "cost": cost,
                           "remaining": _ambiguity(g, chosen)}})
    if actual is not None:
        out["source"] = _extension(a, b, actual)
        out["design"]["additional_readings"] = _observe(actual, [options[i] for i in ids])
    anchor = x if actual is None else actual
    if ambiguity["count"] > 1:
        offset = ambiguity["kernel_generators"][0]
        out["collision"] = _extension(a, b, [(p+q) % d for p, q, d in zip(anchor, offset, g)])
    return out


def _strict_equal(x, y):
    if type(x) is not type(y):
        return False
    if type(x) is dict:
        return x.keys() == y.keys() and all(_strict_equal(x[k], y[k]) for k in x)
    if type(x) is list:
        return len(x) == len(y) and all(_strict_equal(i, j) for i, j in zip(x, y))
    return x == y


def _check_kernel(g, probes, data):
    # Direct Smith presentation, independent of the optimizer's HNF states.
    raw = _dual(g, probes)
    factors = _invariants(raw)
    _require(data["invariant_factors"] == factors, "wrong kernel type")
    _require(data["count"] == prod(factors), "wrong kernel cardinality")
    _require(_invariants(_dual(g, probes + data["repair"])) == [], "incomplete repair")
    for i, generator in enumerate(data["kernel_generators"]):
        _require(not any(_observe(generator, probes)), "offset is visible")
        _require(lcm(*(d // gcd(c, d) for c, d in zip(generator, g))) == factors[i],
                 "wrong generator order")
        for j, p in enumerate(data["repair"]):
            reading = _observe(generator, [p])[0]
            _require(reading * factors[i] == (p["modulus"] if i == j else 0),
                     "generator and repair fail dual pairing")


def verify(request: dict, result: dict) -> None:
    """Enforce deterministic replay, then independently check witnesses and optimality."""
    _require(_strict_equal(build(request), result), "integral receipt differs from replay")
    _, _, g, probes, options, budget, actual, readings = _parse(request)
    if not result["consistent"]:
        o = result["obstruction"]
        u, m = Matrix([o["combination"]]), o["modulus"]
        raw = Matrix([p["weights"] for p in probes]).row_join(diag(*(p["modulus"] for p in probes)))
        _require(all(c % m == 0 for c in u*raw) and
                 (u*Matrix(readings))[0] % m == o["residue"] != 0, "bad obstruction")
        return
    x = result["representative"]["class"]
    _require(_observe(x, probes) == readings, "incorrect solution")
    if "collision" in result:
        z = result["collision"]["class"]
        _require(z != (x if actual is None else actual) and _observe(z, probes) == readings,
                 "invalid collision")
    design = result["design"]
    _check_kernel(g, probes, result["ambiguity"])
    _check_kernel(g, probes + [options[i] for i in design["indices"]], design["remaining"])
    best = (design["remaining"]["count"], design["cost"], len(design["indices"]),
            tuple(design["indices"]))
    for n in range(len(options) + 1):
        for ids in combinations(range(len(options)), n):
            cost = sum(options[i]["cost"] for i in ids)
            if cost <= budget:
                count = prod(_invariants(_dual(g, probes + [options[i] for i in ids])))
                _require(best <= (count, cost, n, ids), "better feasible design exists")


def examples() -> dict:
    out = {f"integral_d5_c{i}": {"lower": [5], "upper": [5], "block": [[i]]}
           for i in range(5)}
    out["integral_free_lower"] = {"lower": [0], "upper": [5], "block": [[1]]}
    out["integral_selective"] = {
        "lower": [4, 6], "upper": [12], "block": [[2], [3]],
        "probes": [{"modulus": 2, "weights": [1, 1]}],
        "candidates": [{"modulus": 4, "weights": [1, 0], "cost": 2},
                       {"modulus": 3, "weights": [0, 1], "cost": 1},
                       {"modulus": 6, "weights": [0, 1], "cost": 3},
                       {"modulus": 2, "weights": [1, 0], "cost": 1}],
        "budget": 3}
    out["integral_inconsistent"] = {
        "lower": [4], "upper": [4], "readings": [1, 2],
        "probes": [{"modulus": 2, "weights": [1]}, {"modulus": 4, "weights": [1]}]}
    return out
