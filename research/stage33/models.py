"""Independent exact grounded networks, axial trusses, and hidden-node ambiguity."""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations

from identifiability import BoxImage, Problem, dot, rat, require, strings


def zero(n):
    return [[Q(0) for _ in range(n)] for _ in range(n)]


def outer(v):
    return [[a * b for b in v] for a in v]


def msum(items):
    items = list(items)
    require(bool(items) and bool(items[0]) and bool(items[0][0]), "empty matrix sum")
    n, m = len(items[0]), len(items[0][0])
    require(
        all(len(a) == n and all(len(row) == m for row in a) for a in items),
        "matrix sum shape",
    )
    return [[sum(a[i][j] for a in items) for j in range(m)] for i in range(n)]


def scale(a, k):
    return [[k * v for v in row] for row in a]


def symvec(a):
    n = len(a)
    require(n and all(len(r) == n for r in a), "square matrix required")
    require(
        all(a[i][j] == a[j][i] for i in range(n) for j in range(n)),
        "non-symmetric matrix",
    )
    return tuple(a[i][j] for i in range(n) for j in range(i, n))


def pairs(n):
    return tuple((i, j) for i in range(n) for j in range(i, n))


def spd(a):
    """Exact LDL^T without pivoting, checks positive definiteness."""
    n = len(a)
    symvec(a)
    mat = [list(row) for row in a]
    for i in range(n):
        if mat[i][i] <= 0:
            return False
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                mat[j][k] -= mat[j][i] * mat[i][k] / mat[i][i]
    return True


def stiffness(elements, weights):
    require(all(w > 0 for w in weights), "nonpositive element coefficient")
    return msum(scale(a, w) for a, w in zip(elements, weights, strict=True))


def spring_elements(n, edges):
    """Scalar displacement nodes 0..n-1; -1 is a grounded node."""
    out = []
    for a, b in edges:
        require(-1 <= a < n and -1 <= b < n and a != b, "bad edge")
        v = [Q(0)] * n
        if a >= 0:
            v[a] -= 1
        if b >= 0:
            v[b] += 1
        out.append(outer(v))
    return tuple(out)


def truss_elements(nodes, edges, grounded):
    """Axial bar stiffness k * v v^T / length^2; k is axial force/displacement."""
    dofs = [(i, j) for i in range(len(nodes)) if i not in grounded for j in (0, 1)]
    out = []
    for a, b in edges:
        delta = [rat(nodes[b][j]) - rat(nodes[a][j]) for j in (0, 1)]
        length2 = dot(delta, delta)
        require(length2 > 0, "zero length bar")
        v = [delta[j] * (int(i == b) - int(i == a)) for i, j in dofs]
        out.append(scale(outer(v), 1 / length2))
    return tuple(out)


@dataclass(frozen=True)
class Family:
    name: str
    elements: tuple
    nominal: tuple
    local: Q = Q(1, 100)
    common: Q = Q(1, 200)

    def __post_init__(self):
        elements = tuple(
            tuple(tuple(rat(v) for v in row) for row in x) for x in self.elements
        )
        nominal = tuple(rat(v) for v in self.nominal)
        local, common = rat(self.local), rat(self.common)
        require(
            bool(elements) and len(elements) == len(nominal), "element weight shape"
        )
        require(all(w > 0 for w in nominal), "nonpositive nominal")
        require(
            local >= 0 and common >= 0 and local + common < Q(4, 5), "bad uncertainty"
        )
        n = len(elements[0])
        for k in elements:
            require(len(k) == n, "element dimension")
            symvec(k)
            pivot = next((i for i in range(n) if k[i][i] > 0), None)
            if pivot is None:
                require(
                    all(v == 0 for row in k for v in row), "element not rank-one PSD"
                )
            else:
                require(
                    all(
                        k[i][j] * k[pivot][pivot] == k[i][pivot] * k[pivot][j]
                        for i in range(n)
                        for j in range(n)
                    ),
                    "element not rank-one PSD",
                )
        require(spd(stiffness(elements, nominal)), "unrestrained mechanism")
        object.__setattr__(self, "elements", elements)
        object.__setattr__(self, "nominal", nominal)
        object.__setattr__(self, "local", local)
        object.__setattr__(self, "common", common)

    @property
    def n(self):
        return len(self.elements[0])

    def image(self, damage=None, loss=(Q(0), Q(0))):
        """Exact additive nominal-relative loss model, not a multiplicative box relaxation.

        k_i = nominal_i*(1+g*common+l_i*local - I(i=damage)*loss).
        Loss independent of baseline parameters. All admitted stiffnesses are SPD.
        """
        a, b = map(rat, loss)
        require(
            0 <= a <= b and b + self.local + self.common < 1, "loss outside SPD domain"
        )
        require(damage is not None or a == b == 0, "missing damage location")
        require(
            damage is None or type(damage) is int and 0 <= damage < len(self.nominal),
            "bad damage index",
        )
        base = [
            w * (1 - (a + b) / 2) if i == damage else w
            for i, w in enumerate(self.nominal)
        ]
        center = symvec(stiffness(self.elements, base))
        nominal = symvec(stiffness(self.elements, self.nominal))
        gens = [tuple(self.common * x for x in nominal)]
        gens.extend(
            tuple(self.local * w * x for x in symvec(k))
            for k, w in zip(self.elements, self.nominal, strict=True)
        )
        if damage is not None and b > a:
            gens.append(
                tuple(
                    -self.nominal[damage] * (b - a) / 2 * x
                    for x in symvec(self.elements[damage])
                )
            )
        return BoxImage(center, tuple(gens))


def networks():
    edges = tuple((-1, i) for i in range(5)) + tuple((i, (i + 1) % 5) for i in range(5))
    el = spring_elements(5, edges)
    # Healthy B legitimately has a 5% smaller nominal ground spring at port 0.
    # An A specimen with 5% loss at that spring may be observationally identical.
    a = Family("ring-A", el, (Q(1),) * 10)
    b = Family("ring-B", el, (Q(19, 20),) + (Q(1),) * 9)
    return a, b


def trusses():
    nodes = ((0, 0), (4, 0), (0, 3), (4, 3), (2, 5))
    other = ((0, 0), (4, 0), (0, 3), (4, 3), (Q(21, 10), 5))
    edges = ((0, 2), (1, 3), (0, 3), (1, 2), (2, 3), (2, 4), (3, 4), (0, 4), (1, 4))
    weights = tuple(Q(10 + i % 3, 10) for i in range(len(edges)))
    return (
        Family("truss-A", truss_elements(nodes, edges, {0, 1}), weights),
        Family("truss-B", truss_elements(other, edges, {0, 1}), weights),
    )


def observation_maps(n):
    p = pairs(n)
    m = len(p)
    all_rows = tuple(tuple(Q(i == j) for j in range(m)) for i in range(m))
    diag = tuple(row for row, (i, j) in zip(all_rows, p, strict=True) if i == j)
    # Mixed quadratic forms u^T K u, exact linear map of symmetric entries.
    # Use unit ports and neighboring sums; cross terms are weighted by two.
    commands = [tuple(Q(i == j) for i in range(n)) for j in range(n)]
    commands.extend(tuple(Q(i in (j, (j + 1) % n)) for i in range(n)) for j in range(n))
    mixed = tuple(
        tuple(u[i] * u[j] * (1 if i == j else 2) for i, j in p) for u in commands
    )
    return {"full": all_rows, "diagonal": diag, "mixed_work": mixed}


def problem(h, d, rows, error):
    h, d = h.project(rows), d.project(rows)
    # Instrument errors are introduced AFTER the measurement map.
    return Problem(
        h, d, (error,) * len(rows), (error,) * len(rows), (Q(1),) * len(rows)
    )


def eliminate_last(a):
    n = len(a)
    require(n > 1 and a[-1][-1] > 0, "bad interior block")
    return [
        [a[i][j] - a[i][-1] * a[-1][j] / a[-1][-1] for j in range(n - 1)]
        for i in range(n - 1)
    ]


def hidden_star(weights):
    """Three observed ports, one hidden junction and a grounded fourth arm."""
    require(len(weights) == 4 and all(w > 0 for w in weights), "invalid star")
    return stiffness(spring_elements(4, ((0, 3), (1, 3), (2, 3), (-1, 3))), weights)


def clique_weights(weights):
    return tuple(
        weights[i] * weights[j] / sum(weights) for i, j in combinations(range(4), 2)
    )


def grounded_clique(weights):
    # Fourth terminal is ground, not an observed port.
    edges = tuple((i, -1 if j == 3 else j) for i, j in combinations(range(4), 2))
    return stiffness(spring_elements(3, edges), weights)


def hidden_witness():
    """Exact topology collision at 20% internal-arm loss, zero observation noise."""
    pristine = (Q(1), Q(2), Q(3), Q(4))
    damaged = (Q(4, 5), *pristine[1:])
    nominal = clique_weights(pristine)
    equivalent = clique_weights(damaged)
    direct = grounded_clique(equivalent)
    star = hidden_star(damaged)
    require(spd(star) and spd(direct), "non-SPD witness")
    require(eliminate_last(star) == direct, "Kron equivalence failed")
    require(
        eliminate_last(hidden_star(pristine)) != direct,
        "damage did not change port response",
    )
    # Healthy clique with independent +/-25% manufacturing uncertainty.
    params = tuple((v / w - 1) * 4 for v, w in zip(equivalent, nominal, strict=True))
    require(all(abs(v) <= 1 for v in params), "equivalent healthy topology outside box")
    reconstruct = tuple(w * (1 + p / 4) for w, p in zip(nominal, params, strict=True))
    require(reconstruct == equivalent, "bad healthy parameters")
    return {
        "pristine_star_weights": strings(pristine),
        "damaged_star_weights": strings(damaged),
        "damage_fraction": "1/5",
        "healthy_clique_nominal": strings(nominal),
        "healthy_clique_parameters": strings(params),
        "healthy_clique_weights": strings(equivalent),
        "common_full_condensed_stiffness": [strings(r) for r in direct],
        "noise": "0",
        "status": "COLLISION",
        "scope": (
            "exact hidden-node topology ambiguity; all static linear port interventions coincide"
        ),
    }
