"""Exact reconstruction of the 3 by 3 matrix-multiplication tensor."""

from __future__ import annotations

from collections.abc import Sequence


Matrix = Sequence[Sequence[int]]


def verify_brent_equations(u: Matrix, v: Matrix, w: Matrix, rank: int) -> int:
    checked = 0
    for left_index in range(9):
        output_row, shared_left = divmod(left_index, 3)
        for right_index in range(9):
            shared_right, output_column = divmod(right_index, 3)
            for output_index in range(9):
                row, column = divmod(output_index, 3)
                observed = sum(
                    u[term][left_index] * v[term][right_index] * w[output_index][term]
                    for term in range(rank)
                )
                required = int(
                    shared_left == shared_right
                    and output_row == row
                    and output_column == column
                )
                if observed != required:
                    raise ValueError(
                        "Brent equation mismatch at "
                        f"({left_index},{right_index},{output_index}): "
                        f"{observed} != {required}"
                    )
                checked += 1
    if checked != 729:
        raise ValueError(f"Brent equation count: {checked}")
    return checked
