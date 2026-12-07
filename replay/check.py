"""Exact replay of a two-angle, two-turn 41b box certificate."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from fractions import Fraction as Q
import gzip
from hashlib import sha256
import io
import json
from math import lcm
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile


PUBLIC_HEADER = "9321c1c51a99b72cd9ac0cce954c45d8b3664a121f4871d24705ea0f0fc7eea0"
PUBLIC_TREE = "26c5440053728f26bd8733cfd7b82a8776d880165e42ff0384d83c2e8b076f6a"
KERNEL_SHA = "60d77fe3688da4c1f4411a1b1b8928cedbf36ff509fc9bfdb2af537debe04496"
MAX_TREE_BYTES = 64 * 1024 * 1024
DIMENSION = 7
Box = tuple[tuple[Q, Q], ...]


def need(condition, message):
    if not condition:
        raise ValueError(message)


def rational(value):
    need(type(value) in (str, int), "rational fields must be strings or integers")
    return Q(value)


def read_root(document, target=None):
    declared = rational(document["T"])
    target = declared if target is None else target
    rows = document["constraints"]
    need([row["type"] for row in rows] == list("LRLR"), "turn order must be LRLR")
    angles = tuple((rational(row["cos"]), rational(row["sin"])) for row in rows)
    c, s = angles[0]
    need(0 < s <= c and c*c + s*s == 1, "nonunit or unordered angle")
    need(angles == ((c, s), (s, c), (s, c), (c, s)), "angles must be complementary")
    need(target > 0 and target*target > 2 and target*s >= 1 and target*c >= 1,
         "target does not satisfy the strip bounds")
    root = tuple(tuple(map(rational, interval)) for interval in document["root_box"])
    need(len(root) == DIMENSION and all(len(interval) == 2 and interval[0] < interval[1]
                                       for interval in root), "invalid root")
    long_offset = (1+s+c)*c/s
    short_offset = (1+s+c)*s/c
    spans = ((long_offset, short_offset),) * 2 + ((short_offset, long_offset),) * 2
    for k, (left, right) in enumerate(spans):
        required_h = (-s-c, Q(1)) if k % 2 == 0 else (Q(0), 1+s+c)
        lo, hi = root[2*k]
        need(lo <= required_h[0] and hi >= required_h[1], "root misses the required heights")
        if k:
            lo, hi = root[2*k-1]
            need(lo <= target-right-long_offset and hi >= short_offset+left-target,
                 "root misses a required horizontal interval")
    return target, c, s, root, 2 + long_offset.__ceil__()


def scan_tree(tree):
    """Verify every child and find the deepest bisection along any coordinate."""
    pending = [(0,) * DIMENSION]
    max_depth = 0
    for tag in tree:
        need(pending and tag <= DIMENSION, "extra node or out-of-range split")
        depth = pending.pop()
        if tag:
            index = tag - 1
            new_depth = depth[index] + 1
            max_depth = max(max_depth, new_depth)
            child = depth[:index] + (new_depth,) + depth[index+1:]
            pending.extend((child, child))
    need(not pending, "missing child")
    return max_depth


def bisect(root, axis):
    i = axis - 1
    lo, hi = root[i]
    midpoint = (lo + hi) / 2
    return (root[:i] + ((lo, midpoint),) + root[i+1:],
            root[:i] + ((midpoint, hi),) + root[i+1:])


def subtree_end(tree, start):
    remaining = 1
    for i in range(start, len(tree)):
        remaining += 1 if tree[i] else -1
        if not remaining:
            return i + 1
    raise ValueError("missing subtree")


@dataclass(frozen=True)
class Shard:
    address: str
    root: Box
    start: int
    stop: int
    leaf_offset: int
    leaf_count: int


def partition(tree, root, prefix_depth):
    """Return a left-to-right antichain covering every leaf exactly once."""
    shards = []
    leaf_offset = 0

    def visit(start, box, address):
        nonlocal leaf_offset
        tag = tree[start]
        if not tag or len(address) == prefix_depth:
            stop = subtree_end(tree, start)
            leaf_count = (stop - start + 1) // 2
            shards.append(Shard(address, box, start, stop, leaf_offset, leaf_count))
            leaf_offset += leaf_count
            return stop
        left, right = bisect(box, tag)
        mid = visit(start+1, left, address+"0")
        return visit(mid, right, address+"1")

    need(visit(0, root, "") == len(tree), "tree has extra nodes")
    return shards


@dataclass(frozen=True)
class Certificate:
    target: Q
    cosine: Q
    sine: Q
    root: Box
    fence: int
    scale: int
    tree: bytes
    packed_hash: str

    def payload(self, shard):
        denom = lcm(self.cosine.denominator, self.sine.denominator)
        header = [self.target, self.scale, self.cosine*denom, self.sine*denom,
                  denom, self.fence, shard.leaf_count]
        header += [point*self.scale for interval in shard.root for point in interval]
        return (" ".join(map(str, header)) + "\n").encode() + self.tree[shard.start:shard.stop]


def read_certificate(path, target=None, public=False):
    raw_header = path.read_bytes()
    document = json.loads(raw_header)
    target, c, s, root, fence = read_root(document, target)
    filename = document["tree_file"]
    need(type(filename) is str and filename not in (".", "..") and
         Path(filename).name == filename, "tree must be a sibling file")
    packed = (path.parent / filename).read_bytes()
    packed_hash = sha256(packed).hexdigest()
    if public:
        need(sha256(raw_header).hexdigest() == PUBLIC_HEADER and packed_hash == PUBLIC_TREE,
             "wrong pinned public input")
    need(packed_hash == document["tree_sha256"], "tree SHA-256 mismatch")
    with gzip.GzipFile(fileobj=io.BytesIO(packed)) as stream:
        tree = stream.read(MAX_TREE_BYTES + 1)
    need(len(tree) <= MAX_TREE_BYTES, "tree exceeds replay size limit")
    nodes, leaves = len(tree), tree.count(0)
    need(type(document["n_nodes"]) is int and type(document["n_leaves"]) is int and
         (nodes, leaves) == (document["n_nodes"], document["n_leaves"]), "tree count mismatch")
    max_depth = scan_tree(tree)
    scale = lcm(*(point.denominator for interval in root for point in interval)) << (max_depth+1)
    need(scale*fence <= 2**32 and
         max(abs(point)*scale for interval in root for point in interval) <= 2**32 and
         lcm(c.denominator,s.denominator) <= 2048, "root exceeds the kernel's integer domain")
    return Certificate(target, c, s, root, fence, scale, tree, packed_hash)


def build_kernel(destination):
    source = Path(__file__).resolve().parent / "vendor" / "geometry.c"
    need(sha256(source.read_bytes()).hexdigest() == KERNEL_SHA, "unexpected geometry source")
    flags = shlex.split(os.getenv("CFLAGS", ""))
    link = shlex.split(os.getenv("LDFLAGS", ""))
    prefix = os.getenv("TAO_GMP_PREFIX")
    if prefix:
        flags.append(f"-I{Path(prefix)/'include'}")
        link.append(f"-L{Path(prefix)/'lib'}")
    subprocess.run([*shlex.split(os.getenv("CC", "cc")),
                    "-std=c11", "-O3", "-Wall", "-Wextra", "-Werror",
                    *flags, str(source), *link, "-lgmp", "-o", str(destination)], check=True)


def replay_shard(cert, shard, kernel):
    result = subprocess.run([str(kernel.resolve())], input=cert.payload(shard), capture_output=True)
    if result.returncode:
        details = (result.stdout + result.stderr).decode(errors="replace").strip().splitlines()
        raise ValueError(f"subtree {shard.address or 'root'} rejected: {' '.join(details[-2:])}")
    stdout = result.stdout.decode()
    counts = re.search(r"^ACCEPT nodes=(\d+) leaves=(\d+) fat=(\d+) joint_or_arm=(\d+)$",
                       stdout, re.M)
    witness = re.search(r"^maximum=(\S+) leaf_one_based=(\d+)$", stdout, re.M)
    need(counts is not None and witness is not None, "incomplete exact replay receipt")
    nodes, leaves, fat, joint = map(int, counts.groups())
    maximum, index = Q(witness[1]), int(witness[2])
    need(nodes == shard.stop-shard.start and leaves == shard.leaf_count and
         fat+joint == leaves and 1 <= index <= leaves and 0 <= maximum < cert.target,
         "inconsistent exact replay receipt")
    return {"address": shard.address or "root", "nodes": nodes, "leaves": leaves,
            "fat": fat, "joint_or_arm": joint, "maximum": str(maximum),
            "leaf_one_based": shard.leaf_offset+index}


def describe_shard(cert, shard):
    spec = [cert.packed_hash, str(cert.target), shard.address,
            [[str(point) for point in interval] for interval in shard.root],
            shard.start, shard.stop]
    work_id = sha256(json.dumps(spec,separators=(",",":")).encode()).hexdigest()
    return {"work_id": work_id, "address": shard.address or "root",
            "nodes": shard.stop-shard.start,
            "leaf_begin": shard.leaf_offset+1, "leaves": shard.leaf_count}


def check(path, kernel, jobs=1, prefix_depth=0, target=None, public=False):
    cert = read_certificate(path, target, public)
    return check_certificate(cert, kernel, jobs, prefix_depth)


def check_certificate(cert, kernel, jobs=1, prefix_depth=0, selected=None):
    need(0 <= prefix_depth <= 12 and jobs > 0, "invalid shard depth or worker count")
    shards = partition(cert.tree, cert.root, prefix_depth)
    if selected is not None:
        chosen = [shard for shard in shards if selected == (shard.address or "root")]
        need(len(chosen) == 1, "requested shard is absent from the plan")
        shard = chosen[0]
        return {"scope":"single exact subtree", "tree_sha256":cert.packed_hash,
                "target":str(cert.target), **describe_shard(cert,shard),
                **replay_shard(cert,shard,kernel)}
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        receipts = list(pool.map(lambda shard: replay_shard(cert, shard, kernel), shards))
    worst = max(receipts, key=lambda row: Q(row["maximum"]))
    totals = {key: sum(row[key] for row in receipts)
              for key in ("leaves", "nodes", "fat", "joint_or_arm")}
    totals["nodes"] += len(shards)-1
    need(totals["nodes"] == len(cert.tree) and totals["leaves"] == cert.tree.count(0),
         "shards do not exhaust the root")
    return dict(totals, maximum=worst["maximum"], leaf_one_based=worst["leaf_one_based"],
                tree_sha256=cert.packed_hash, target=str(cert.target),
                scope="exact conditional box comparison", shards=receipts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    parser.add_argument("--target", type=Q)
    parser.add_argument("--public", action="store_true", help="require the pinned Pinho input")
    parser.add_argument("--prefix-depth", default=0, type=int)
    parser.add_argument("--jobs", default=1, type=int)
    execution = parser.add_mutually_exclusive_group()
    execution.add_argument("--plan", action="store_true", help="list stable exact subtree IDs")
    execution.add_argument("--shard", help="run one address from the matching plan")
    args = parser.parse_args()
    try:
        need(0 <= args.prefix_depth <= 12 and args.jobs > 0, "invalid shard depth or worker count")
        cert = read_certificate(args.certificate, args.target, args.public)
        if args.plan:
            receipt = {"tree_sha256":cert.packed_hash,"target":str(cert.target),
                       "shards":[describe_shard(cert,shard) for shard in
                                 partition(cert.tree,cert.root,args.prefix_depth)]}
        else:
            with tempfile.TemporaryDirectory(prefix="tao-sofa41-") as tmp:
                kernel = Path(tmp) / "geometry"
                build_kernel(kernel)
                receipt = check_certificate(cert,kernel,args.jobs,args.prefix_depth,args.shard)
    except (OSError, EOFError, ValueError, KeyError, TypeError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"REJECT: {error}\n")
    print(json.dumps(receipt, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
