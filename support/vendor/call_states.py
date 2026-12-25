"""Unmodified function bodies from the SMFNet authors, used under MIT (see LICENSE).

Copyright (c) 2026 Till Schwämmle
https://github.com/kundajelab/SMFNet_paper_analysis_code/blob/52c61298b2fcee5e00228955ef9f3fa026b9f2b5/Processing_code/state_calling/call_states.py
Retained lines 16-19, 21-24 and 32-183. Omitted the Numba decorator, CLI,
plotting and file writer. Use ordinary range for serial CPU execution.
"""
from builtins import range as prange

import numpy as np

OC_BORDER_VAL = 50
AC_BORDER_VAL = 20
OC_THRESH = 70.0
AC_THRESH = 80.0
CHUNK_READS = 2048
BLOCK_MB = 256
MATRIX_ORDER = "auto"
SUBGROUP = "predicted"


def stretches(matrix, positions, border, accessible=False):
    #Each row is a molecule; columns correspond to the measured positions.
    n_reads, n_positions = matrix.shape
    stretch_matrix = matrix.astype(np.float64)
    stretch_lengths = np.zeros((n_reads, n_positions), dtype=np.float64)
    for read_index in prange(n_reads):
        valid_columns = np.empty(n_positions, dtype=np.int64)
        n_valid = 0
        for column_index in range(n_positions):
            if matrix[read_index, column_index] != -1:
                valid_columns[n_valid] = column_index
                n_valid += 1
        #At least three measured sites are needed to estimate a stretch.
        if n_valid < 3:
            continue
        run_start = 0
        while run_start < n_valid:
            value = matrix[read_index, valid_columns[run_start]]
            #Intermediate codes distinguish short footprints from nucleosomes.
            if accessible:
                if value == -2:
                    value = 0
                elif value == -3 or value == -5:
                    value = 1
            run_end = run_start
            while run_end + 1 < n_valid:
                next_value = matrix[read_index, valid_columns[run_end + 1]]
                if accessible:
                    if next_value == -2:
                        next_value = 0
                    elif next_value == -3 or next_value == -5:
                        next_value = 1
                if next_value != value:
                    break
                run_end += 1
            #Extend a run to the midpoint of its flanking measured sites.
            if value == (0 if accessible else 1):
                first_column, last_column = (
                    valid_columns[run_start],
                    valid_columns[run_end],
                )
                left = (
                    positions[first_column]
                    if first_column == 0
                    else positions[first_column]
                    - (positions[first_column] - positions[first_column - 1]) / 2
                )
                right = (
                    positions[last_column]
                    if last_column == n_positions - 1
                    else positions[last_column]
                    + (positions[last_column + 1] - positions[last_column]) / 2
                )
                length = right - left + 1
                touches_missing_or_edge = (
                    first_column == 0
                    or matrix[read_index, first_column - 1] == -1
                    or last_column == n_positions - 1
                    or matrix[read_index, last_column + 1] == -1
                )
                trimmed = length < border and touches_missing_or_edge
                if not trimmed:
                    stretch_lengths[read_index, first_column] = length
                replacement = (-1 if accessible else -5) if trimmed else length
                for column_index in range(first_column, last_column + 1):
                    if not accessible or matrix[read_index, column_index] == 0:
                        stretch_matrix[read_index, column_index] = replacement
            run_start = run_end + 1
    flat_lengths = stretch_lengths.ravel()
    return stretch_matrix, flat_lengths[flat_lengths > 0]


def occupied_classes(matrix, threshold):
    positive = matrix > 0
    matrix[positive & (matrix < threshold)] = -2
    matrix[positive & (matrix >= threshold)] = -3
    return matrix


def final_classes(matrix, threshold):
    positive = matrix > 0
    matrix[positive & (matrix < threshold)] = 1
    matrix[positive & (matrix >= threshold)] = 0
    matrix[matrix == -2] = 2
    matrix[matrix == -3] = 3
    matrix[matrix == -5] = -1
    return matrix.astype(np.int8)


def regions(h5, subgroup):
    if "smf_mat" in h5 and "smf_pos" in h5:
        for name in h5["smf_mat"]:
            read_ids = h5["read_id"].get(name) if "read_id" in h5 else None
            yield name, h5["smf_mat"][name], h5["smf_pos"][name], read_ids
    elif "region_ids" in h5 and "regions" in h5:
        seen = set()
        for region_index, name in enumerate(h5["region_ids"].asstr()):
            if name in seen:
                raise ValueError(f"Duplicate region ID: {name}")
            seen.add(name)
            group = h5["regions"][f"{region_index:08d}"][subgroup]
            yield name, group["smf"], group["positions"], group.get("read_id")
    else:
        raise ValueError(
            "Expected smf_mat/smf_pos or region_ids/regions/<index>/predicted"
        )


def blocks(h5):
    for name, dataset, positions, read_ids in regions(h5, SUBGROUP):
        if "/" in name:
            raise ValueError(f"Region ID contains an HDF5 path separator: {name}")
        positions = np.asarray(positions, dtype=np.float64)
        if (
            positions.ndim != 1
            or not np.isfinite(positions).all()
            or np.any(np.diff(positions) <= 0)
        ):
            raise ValueError(f"{name}: positions must be finite, strictly increasing")
        if dataset.ndim != 2:
            raise ValueError(f"{name}: matrix must be two dimensional")
        transpose = MATRIX_ORDER == "positions-by-reads"
        if MATRIX_ORDER == "auto":
            transpose = (
                dataset.shape[1] != positions.size
                and dataset.shape[0] == positions.size
            )
        shape = dataset.shape[::-1] if transpose else dataset.shape
        if shape[1] != positions.size:
            raise ValueError(
                f"{name}: matrix {shape} does not match {positions.size} positions"
            )
        #Cap intermediate arrays to roughly the selected memory budget.
        block_size = min(
            CHUNK_READS,
            max(1, BLOCK_MB * 1024**2 // max(40 * positions.size, 1)),
        )
        if shape[0] == 0:
            yield name, shape, positions, read_ids, 0, np.empty(shape, dtype=np.int8)
        for start in range(0, shape[0], block_size):
            matrix = (
                dataset[:, start : start + block_size].T
                if transpose
                else dataset[start : start + block_size]
            )
            if not np.isin(matrix, [-1, 0, 1]).all():
                raise ValueError(
                    f"{name}: expected hard calls -1/0/1, found other values"
                )
            yield name, shape, positions, read_ids, start, np.ascontiguousarray(
                matrix, dtype=np.int8
            )
