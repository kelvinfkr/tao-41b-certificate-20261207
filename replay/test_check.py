import copy
from fractions import Fraction as Q
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import tempfile
import unittest

from check import (
    Certificate, Shard, build_kernel, check, describe_shard, partition, read_certificate,
    read_root, replay_shard, scan_tree,
)


def sample_document():
    a = {"type": "L", "cos": "992/1217", "sin": "705/1217"}
    b = {"type": "R", "cos": "705/1217", "sin": "992/1217"}
    return {
        "T": "1727/1000",
        "constraints": [a, b, dict(b, type="L"), dict(a, type="R")],
        "root_box": [["-1697/1217", "1"], ["-17/5", "17/5"], ["0", "2914/1217"],
                     ["-51/10", "17/10"], ["-1697/1217", "1"], ["-51/10", "17/10"],
                     ["0", "2914/1217"]],
        "tree_file": "tree.gz",
    }


def write_tree(directory, document, tree):
    packed = gzip.compress(tree, mtime=0)
    (directory / "tree.gz").write_bytes(packed)
    header = directory / "cert.json"
    header.write_text(json.dumps(dict(document, tree_sha256=sha256(packed).hexdigest(),
                                     n_nodes=len(tree), n_leaves=tree.count(0))))
    return header


class CertificateTests(unittest.TestCase):
    def test_exact_geometry_root(self):
        target, c, s, root, fence = read_root(sample_document())
        self.assertEqual((target, target-1/s), (Q(1727,1000), Q(107,141000)))
        self.assertEqual((c*c+s*s, len(root), fence), (1, 7, 6))

    def test_reject_bad_angles_order_and_target(self):
        for key, changed, message in [
            ("sin", "706/1217", "nonunit"),
            ("type", "R", "turn order"),
        ]:
            candidate = sample_document()
            candidate["constraints"][0] = dict(candidate["constraints"][0], **{key: changed})
            with self.assertRaisesRegex(ValueError, message):
                read_root(candidate)
        with self.assertRaisesRegex(ValueError, "strip bounds"):
            read_root(sample_document(), Q(1726,1000))

    def test_reject_root_shrink(self):
        for position, message in [(0,"heights"), (1,"horizontal")]:
            candidate = copy.deepcopy(sample_document())
            candidate["root_box"][position][0] = "-1/2"
            with self.assertRaisesRegex(ValueError, message):
                read_root(candidate)

    def test_parse_and_partition(self):
        tree = bytes([1, 2, 0, 0, 1, 0, 0])
        root = tuple((Q(0), Q(1)) for _ in range(7))
        self.assertEqual(scan_tree(tree), 2)
        shards = partition(tree, root, 2)
        self.assertEqual([x.address for x in shards], ["00","01","10","11"])
        self.assertEqual([x.leaf_offset for x in shards], [0,1,2,3])
        self.assertEqual([x.leaf_count for x in shards], [1,1,1,1])
        self.assertEqual(shards[0].root[:2], ((Q(0), Q(1,2)), (Q(0), Q(1,2))))
        self.assertEqual(shards[-1].root[0], (Q(3,4), Q(1)))

    def test_split_corruption_and_truncation(self):
        for tree in (bytes([8]), bytes([1,0]), bytes([0,0]), b""):
            with self.assertRaises(ValueError):
                scan_tree(tree)

    def test_authentication_and_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            path = write_tree(directory, sample_document(), bytes([3,0,0]))
            self.assertEqual(read_certificate(path).tree.count(0), 2)
            with self.assertRaisesRegex(ValueError, "pinned public input"):
                read_certificate(path, public=True)
            document = json.loads(path.read_bytes())
            path.write_text(json.dumps(dict(document, n_leaves=3)))
            with self.assertRaisesRegex(ValueError, "tree count mismatch"):
                read_certificate(path)
            path.write_text(json.dumps(dict(document, tree_sha256="0"*64)))
            with self.assertRaisesRegex(ValueError, "tree SHA-256 mismatch"):
                read_certificate(path)


@unittest.skipUnless(os.getenv("TAO_SOFA_GMP_TEST"), "set TAO_SOFA_GMP_TEST=1 for C/GMP checks")
class GeometryTests(unittest.TestCase):
    def test_verified_leaf_and_rejected_collapsed_root(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            kernel = directory / "geometry"
            build_kernel(kernel)
            root = tuple((Q(0), Q(1,128)) for _ in range(7))
            cert = Certificate(Q(1727,1000), Q(992,1217), Q(705,1217), root,
                               6, 256, b"\x00", "")
            shard = Shard("",root,0,1,0,1)
            leaf = replay_shard(cert,shard,kernel)
            self.assertLess(Q(leaf["maximum"]), cert.target)
            self.assertEqual(leaf["address"],"root")
            self.assertEqual(describe_shard(cert,shard)["work_id"],
                             describe_shard(cert,shard)["work_id"])
            alternate = Certificate(Q(1728,1000),cert.cosine,cert.sine,root,
                                    6,256,b"\x00","")
            self.assertNotEqual(describe_shard(cert,shard)["work_id"],
                                describe_shard(alternate,shard)["work_id"])
            path = write_tree(directory, sample_document(), bytes([0]))
            with self.assertRaisesRegex(ValueError, "leaf does not close"):
                check(path, kernel)


if __name__ == "__main__":
    unittest.main()
