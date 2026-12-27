from __future__ import annotations

from dataclasses import replace
from hashlib import sha256
from pathlib import Path
import tempfile
import unittest

import numpy as np

from math_ai.certificates.fixed_graph_runner_support import sha256_file
from math_ai.certificates.fixed_n9_integer_budget_core import (
    IntegerBudgetProfile,
    audit_witnesses,
    three_block_partitions,
    validate_residual_batch,
)


def tiny_profile(*, budget: int, target: int, base: int, height: int) -> IntegerBudgetProfile:
    return IntegerBudgetProfile(
        name="optimization-test",
        budget=budget,
        target=target,
        low=0,
        high=height,
        base=base,
        height=height,
        shifted_matrices=1,
        residual_rows=1,
        cut_limit=(budget * budget - 80 * base) // 4,
        residual_file="residual.bin",
        witness_file="witness.npy",
        generator_log="generator.log",
        residual_sha256="0" * 64,
        generator_kind="test",
    )


class CertificateOptimizationTests(unittest.TestCase):
    def test_streaming_sha256_matches_the_bytes_oracle(self) -> None:
        payload = bytes(range(256)) * 8_192
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "certificate.bin"
            path.write_bytes(payload)

            self.assertEqual(
                sha256_file(path, chunk_size=4_093),
                sha256(payload).hexdigest(),
            )
            with self.assertRaisesRegex(ValueError, "chunk_size"):
                sha256_file(path, chunk_size=0)

    def test_shared_partition_enumerator_preserves_witness_indices(self) -> None:
        partitions = three_block_partitions()
        digest = sha256(b"".join(bytes(labels) for labels in partitions)).hexdigest()
        self.assertEqual(len(partitions), 3025)
        self.assertEqual(
            digest,
            "448d4cf5a2e2ddd5709e11cdefbd87f1521b3e98f3fefb3f25a088e74fd1cfa4",
        )
        self.assertEqual(partitions[0], (0, 0, 0, 0, 0, 0, 0, 1, 2))
        self.assertEqual(partitions[-1], (0, 1, 2, 2, 2, 2, 2, 2, 2))

    def test_residual_validation_rejects_uint64_to_int64_wraparound(self) -> None:
        wrapped = (1 << 63) + 1
        profile = tiny_profile(budget=2, target=2, base=0, height=wrapped)
        residual = np.zeros((1, 36), dtype=np.uint64)
        residual[0, :2] = wrapped

        with self.assertRaisesRegex(OverflowError, "signed int64"):
            validate_residual_batch(residual, profile)

    def test_residual_validation_sums_large_rows_without_int64_overflow(self) -> None:
        target = int(np.iinfo(np.int64).max)
        profile = tiny_profile(budget=1 << 33, target=target, base=0, height=target)
        residual = np.zeros((1, 36), dtype=np.int64)
        residual[0, 0] = target

        validate_residual_batch(residual, profile)

    def test_witness_indices_are_checked_in_each_audit_batch(self) -> None:
        labels = three_block_partitions()
        balanced = next(
            index
            for index, row in enumerate(labels)
            if sorted(row.count(block) for block in range(3)) == [3, 3, 3]
        )
        profile = replace(tiny_profile(budget=20, target=0, base=5, height=0), residual_rows=2)
        residual = np.zeros((2, 36), dtype=np.uint8)
        witness = np.asarray([balanced, 3025], dtype=np.int16)

        with self.assertRaisesRegex(ValueError, "witness index"):
            audit_witnesses(residual, witness, profile, batch_size=1)

    def test_witness_audit_checks_residual_invariants_in_the_same_pass(self) -> None:
        labels = three_block_partitions()
        balanced = next(
            index
            for index, row in enumerate(labels)
            if sorted(row.count(block) for block in range(3)) == [3, 3, 3]
        )
        profile = tiny_profile(budget=20, target=1, base=5, height=1)
        residual = np.zeros((1, 36), dtype=np.uint8)
        residual[0, 1] = 1
        witness = np.asarray([balanced], dtype=np.int16)

        with self.assertRaisesRegex(ValueError, "monotonicity"):
            audit_witnesses(residual, witness, profile, batch_size=1)


if __name__ == "__main__":
    unittest.main()
