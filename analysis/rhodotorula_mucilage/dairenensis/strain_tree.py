"""UPGMA tree from a `mash triangle` distance file (PHYLIP lower-triangular). Newick on stdout.

Mash distances are on whole assemblies, so this shows which strains are close relatives; it is not a phylogeny.

    mash triangle -E sketches... > tri.txt;  python3 strain_tree.py tri.txt
"""

import sys

from scipy.cluster.hierarchy import linkage, to_tree
from scipy.spatial.distance import squareform


def read_triangle(path):
    with open(path) as handle:
        lines = [ln.rstrip("\n") for ln in handle if ln.strip()]
    n = int(lines[0])
    names, rows = [], []
    for ln in lines[1 : n + 1]:
        f = ln.split("\t")
        names.append(f[0])
        rows.append([float(x) for x in f[1:]])
    mat = [[0.0] * n for _ in range(n)]
    for i, row in enumerate(rows):
        for j, d in enumerate(row):
            mat[i][j] = mat[j][i] = d
    return names, mat


def newick(names, mat):
    root = to_tree(linkage(squareform(mat, checks=False), method="average"))

    def walk(node, parent_height):
        length = parent_height - node.dist
        if node.is_leaf():
            return f"{names[node.id]}:{length:.5f}"
        return (
            f"({walk(node.get_left(), node.dist)},{walk(node.get_right(), node.dist)}):{length:.5f}"
        )

    return walk(root, root.dist) + ";"


def main(argv=None):
    names, mat = read_triangle((argv or sys.argv[1:])[0])
    print(newick(names, mat))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
