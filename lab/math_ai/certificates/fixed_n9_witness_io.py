"""Read-only input handling and run-local checkpoints for n=9 witnesses."""

from __future__ import annotations

from pathlib import Path
import shutil

import numpy as np

from math_ai import workspace as _ws


def open_resumable_witness(path: Path, rows: int) -> np.ndarray:
    """Open a witness mmap without ever mutating its archived input object.

    Existing complete input arrays remain read-only.  An incomplete archived
    array is copied byte-for-byte to the active run before resuming; new arrays
    are created directly under the active run directory.
    """

    if rows <= 0:
        raise ValueError("witness row count must be positive")
    output = _ws.output_path(path)
    if output.is_file():
        witness = np.load(output, mmap_mode="r+")
        if witness.shape != (rows,) or witness.dtype != np.int16:
            raise ValueError("run-local witness has an unexpected shape or dtype")
        return witness

    if _ws.data_is_file(path):
        source = _ws.input_path(path)
        witness = np.load(source, mmap_mode="r")
        if witness.shape != (rows,) or witness.dtype != np.int16:
            raise ValueError("stored witness has an unexpected shape or dtype")
        if not np.any(witness == -2):
            return witness
        shutil.copyfile(source, output)
        resumed = np.load(output, mmap_mode="r+")
        if resumed.shape != (rows,) or resumed.dtype != np.int16:
            raise ValueError("copied witness has an unexpected shape or dtype")
        return resumed

    witness = np.lib.format.open_memmap(output, mode="w+", dtype=np.int16, shape=(rows,))
    witness[:] = -2
    witness.flush()
    return witness
