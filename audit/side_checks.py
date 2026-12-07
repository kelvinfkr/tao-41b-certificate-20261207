#!/usr/bin/env python3
"""Audit the pinned C41b input and translate it for the public referee kernel."""

import argparse
from decimal import Decimal
from fractions import Fraction as Q
from hashlib import sha256
from math import ceil, lcm
from pathlib import Path
import gzip
import json
import re
import zlib

CANDIDATE = (
    "cc179d49653ac993bc1944e60be07d4f4db36f1ce9dc0401ccb70b11d3b36f0f",
    "b6972820a028f5452f2e9698aa75654c0c91068a5fe85989aaccc5a0382dda66",
)
PUBLIC = (
    "9321c1c51a99b72cd9ac0cce954c45d8b3664a121f4871d24705ea0f0fc7eea0",
    "26c5440053728f26bd8733cfd7b82a8776d880165e42ff0384d83c2e8b076f6a",
)
ENCODING = "preorder bytes: 0 = leaf, d+1 = bisect coordinate d at its midpoint (lower half first)"
PARAMETERS = (
    "p[0] = h_0 (corner height of corridor 0, whose corner x is fixed to 0); "
    "p[2k-1], p[2k] = x_k, h_k (outer-corner coordinates of corridor k)"
)
CLAIM = "C41b (ambidextrous moving sofa) upper bound"
FIELDS = {
    "problem", "T", "T_decimal", "constraints", "parameters", "root_box",
    "tree_file", "tree_encoding", "tree_sha256", "n_nodes", "n_leaves",
}


def require(test, message):
    if not test:
        raise ValueError(message)


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, f"duplicate JSON field {key}")
        result[key] = value
    return result


def bad_constant(value):
    raise ValueError(f"non-JSON number {value}")


def rational(value):
    require(isinstance(value, str) and re.fullmatch(r"-?(0|[1-9]\d*)(/[1-9]\d*)?", value),
            "invalid exact rational string")
    result = Q(value)
    require(str(result) == value, "noncanonical rational")
    return result


def digest(data):
    return sha256(data).hexdigest()


def validate_header(cert, expected_target):
    require(isinstance(cert, dict) and cert.keys() == FIELDS, "wrong header fields")
    require(cert["problem"] == CLAIM and cert["parameters"] == PARAMETERS,
            "wrong problem or coordinate definitions")
    require(cert["tree_file"] == "tree.bin.gz" and cert["tree_encoding"] == ENCODING,
            "wrong tree file or encoding")
    require(re.fullmatch(r"[0-9a-f]{64}", cert["tree_sha256"]), "invalid tree hash")
    nodes, leaves = cert["n_nodes"], cert["n_leaves"]
    require(type(nodes) is int and type(leaves) is int and leaves > 0 and nodes == 2 * leaves - 1,
            "invalid claimed tree counts")
    target = rational(cert["T"])
    require(target == expected_target and type(cert["T_decimal"]) is Decimal
            and Q(cert["T_decimal"]) == target, "wrong target or decimal")

    normal_c, normal_s = Q(992, 1217), Q(705, 1217)
    expected = [
        ("L", normal_c, normal_s), ("R", normal_s, normal_c),
        ("L", normal_s, normal_c), ("R", normal_c, normal_s),
    ]
    require(isinstance(cert["constraints"], list) and len(cert["constraints"]) == 4,
            "wrong constraint count")
    directions = []
    for hall in cert["constraints"]:
        require(isinstance(hall, dict) and hall.keys() == {"type", "cos", "sin"},
                "wrong corridor fields")
        c, s = rational(hall["cos"]), rational(hall["sin"])
        require(0 < c < 1 and 0 < s < 1 and c*c+s*s == 1, "non-unit or non-acute angle")
        require(target > 1/c and target > 1/s, "strip inequality failed")
        directions.append((hall["type"], c, s))
    require(directions == expected, "wrong turn order or complementary angles")
    require(normal_c > normal_s and target > 0 and target*target > 2 and target >= Q(5, 3),
            "angle order, forbidden slice or stock threshold failed")

    require(isinstance(cert["root_box"], list) and len(cert["root_box"]) == 7,
            "wrong root dimensions")
    root = []
    for pair in cert["root_box"]:
        require(isinstance(pair, list) and len(pair) == 2, "wrong interval shape")
        lo, hi = map(rational, pair)
        require(lo < hi, "empty or reversed interval")
        root.append((lo, hi))
    spans = []
    for k, (turn, c, s) in enumerate(directions):
        reach = 1 + s + c
        heights = (-s-c, Q(1)) if turn == "L" else (Q(0), reach)
        require(root[2*k] == heights, "wrong height interval")
        left, right = reach*c/s, reach*s/c
        spans.append((left, right) if turn == "L" else (right, left))
    observed_x = [root[k] for k in (1, 3, 5)]
    require(observed_x == [(Q(-17, 5), Q(17, 5))] + [(Q(-51, 10), Q(17, 10))]*2,
            "different root from the frozen claim")
    left0, right0 = spans[0]
    necessary = []
    for (lo, hi), (left, right) in zip(observed_x, spans[1:]):
        need_lo, need_hi = target-right-left0, right0+left-target
        require(lo <= need_lo <= need_hi <= hi, "root misses admissible horizontal corner")
        necessary.append((need_lo, need_hi, lo+right+left0, right0+left-hi))
    return root, spans[0], necessary


def load_certificate(cert_path, tree_path, pinned, target):
    header = cert_path.read_bytes()
    compressed = tree_path.read_bytes()
    require((digest(header), digest(compressed)) == pinned, "input digest mismatch")
    cert = json.loads(header, object_pairs_hook=unique_object, parse_float=Decimal,
                      parse_constant=bad_constant)
    root, span, necessary = validate_header(cert, target)
    require(cert["tree_sha256"] == pinned[1], "tree hash in JSON differs")
    decoder = zlib.decompressobj(16 + zlib.MAX_WBITS)
    tree = decoder.decompress(compressed, cert["n_nodes"]+1)
    require(decoder.eof and not decoder.unused_data and not decoder.unconsumed_tail
            and len(tree) == cert["n_nodes"], "gzip member or raw length mismatch")
    return cert, root, span, necessary, tree


def inspect_tree(tree, requested_leaf=None):
    axes = [0]*7
    maxima = [0]*7
    path = []
    leaf_path = None
    leaves = 0
    depth = 0
    pos = 0

    def visit():
        nonlocal pos, leaves, leaf_path, depth
        require(pos < len(tree), "missing child")
        tag = tree[pos]
        pos += 1
        if tag == 0:
            leaves += 1
            depth = max(depth, len(path))
            if leaves == requested_leaf:
                leaf_path = tuple(path)
            return
        require(1 <= tag <= 7 and len(path) < 256, "illegal split or excessive depth")
        d = tag-1
        axes[d] += 1
        maxima[d] = max(maxima[d], axes[d])
        path.append((d, 0))
        visit()
        path[-1] = (d, 1)
        visit()
        path.pop()
        axes[d] -= 1

    visit()
    require(pos == len(tree), "bytes after complete tree")
    require(requested_leaf is None or leaf_path is not None, "requested leaf not found")
    return leaves, depth, maxima, leaf_path


def verify_refinement(public, candidate):
    pos = enlarged = 0
    for tag in public:
        if tag:
            require(candidate[pos] == tag, f"replacement of public split at new byte {pos}")
            pos += 1
        else:
            enlarged += candidate[pos] != 0
            pending = 1
            while pending:
                pending += 1 if candidate[pos] else -1
                pos += 1
    require(pos == len(candidate), "candidate adds nodes outside the public tree")
    return enlarged


def exact_leaf(root, path):
    box = list(root)
    for axis, upper in path:
        lo, hi = box[axis]
        mid = (lo+hi)/2
        box[axis] = (mid, hi) if upper else (lo, mid)
    return box


def integer(value):
    require(value.denominator == 1, "non-integral grid value")
    return value.numerator


def write_kernel_input(path, target, root, span, maxima, tree, leaves):
    scale = lcm(*(endpoint.denominator * 2**(maxima[d]+1)
                  for d, interval in enumerate(root) for endpoint in interval))
    fence = ceil(max(span)) + 1
    require(scale*fence <= 2**32, "referee grid exceeds range")
    endpoints = [integer(scale*endpoint) for interval in root for endpoint in interval]
    require(max(map(abs, endpoints)) <= 2**32, "referee endpoints exceed range")
    with path.open("wb") as stream:
        stream.write(f"{target} {scale} 992 705 1217 {fence} {leaves}\n".encode())
        stream.write((" ".join(map(str, endpoints)) + "\n").encode())
        stream.write(tree)
    print(f"referee grid scale={scale}, fence={fence}")


def write_controls(base, cert_path, tree):
    """The stock C program reads each control through its normal hash path."""
    cert = json.loads(cert_path.read_bytes())
    for name, raw, node_count, leaf_count in [
        ("truncated", tree[:-1], cert["n_nodes"], cert["n_leaves"]),
        ("collapsed", b"\0", 1, 1),
    ]:
        directory = base / name
        directory.mkdir(parents=True, exist_ok=True)
        compressed = gzip.compress(raw, mtime=0)
        modified = dict(cert, tree_sha256=digest(compressed), n_nodes=node_count,
                        n_leaves=leaf_count)
        (directory / "cert.json").write_text(json.dumps(modified, indent=2) + "\n")
        (directory / "tree.bin.gz").write_bytes(compressed)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("public_header", type=Path)
    parser.add_argument("public_tree", type=Path)
    parser.add_argument("output", type=Path)
    opts = parser.parse_args()
    target, public_target = Q(4317, 2500), Q(1727, 1000)
    cert_path = opts.candidate / "cert.json"
    cert, root, span, needed, tree = load_certificate(
        cert_path, opts.candidate / "tree.bin.gz", CANDIDATE, target)
    pcert, proot, _, _, public_tree = load_certificate(
        opts.public_header, opts.public_tree, PUBLIC, public_target)
    manifest = (opts.candidate / "SHA256SUMS").read_text().splitlines()
    require(manifest == [f"{CANDIDATE[0]}  cert.json", f"{CANDIDATE[1]}  tree.bin.gz",
                         "bb23a703e6ddad0622f3815f82a5e29cca3f74f90e6609111789d799d69947e7  refine.log"],
            "candidate manifest differs")
    ancillary = opts.candidate / "refine.log"
    if ancillary.exists():
        require(digest(ancillary.read_bytes()) == manifest[-1].split()[0], "ancillary log hash")
    require(root == proot and cert["constraints"] == pcert["constraints"], "different geometry")
    leaves, depth, maxima, _ = inspect_tree(tree)
    public_leaves, _, _, _ = inspect_tree(public_tree)
    require((leaves, public_leaves) == (cert["n_leaves"], pcert["n_leaves"]), "leaf count differs")
    enlarged = verify_refinement(public_tree, tree)
    opts.output.mkdir(parents=True, exist_ok=True)
    write_kernel_input(opts.output / "referee.in", target, root, span, maxima, tree, leaves)
    write_controls(opts.output, cert_path, tree)

    print(f"target improvement={public_target-target}; T-1/s={target-Q(1217,705)}; "
          f"T-1/c={target-Q(1217,992)}; T^2-2={target**2-2}")
    print(f"first corridor fence offsets={span[0]},{span[1]}")
    for k, (lo, hi, lower_overlap, upper_overlap) in enumerate(needed, 2):
        print(f"corridor {k} needs ({lo},{hi}); outside-root overlap ceilings "
              f"{lower_overlap},{upper_overlap}")
    print(f"candidate raw SHA-256={digest(tree)}; nodes={len(tree)}, leaves={leaves}, "
          f"maximum depth={depth}, coordinate maxima={maxima}")
    print(f"public nodes={len(public_tree)}, leaves={public_leaves}; "
          f"refined public leaves={enlarged}")
    wrong_order = json.loads(cert_path.read_bytes(), parse_float=Decimal)
    wrong_order["constraints"][1], wrong_order["constraints"][2] = (
        wrong_order["constraints"][2], wrong_order["constraints"][1])
    try:
        validate_header(wrong_order, target)
    except ValueError as exc:
        require(str(exc) == "wrong turn order or complementary angles", "unexpected control failure")
        print(f"REJECT swapped legal directions: {exc}")
    else:
        raise ValueError("swapped turn order passed")


if __name__ == "__main__":
    main()
