import math
import random
import time


def validate_matrix(matrix):
    """Validate that the input is a non-empty square (n x n) matrix of finite real numbers."""
    if not isinstance(matrix, list) or len(matrix) == 0:
        raise ValueError("Matrix must be a non-empty 2D list.")

    n = len(matrix)
    for row in matrix:
        if not isinstance(row, list) or len(row) != n:
            raise ValueError(
                f"Matrix must be square ({n}x{n}); found a row of invalid length."
            )
        for value in row:
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise ValueError("Matrix entries must be real numbers.")
            if not math.isfinite(value):
                raise ValueError("Matrix entries must be finite (no NaN or infinity).")


def get_minor(matrix, row_to_remove, col_to_remove):
    """Return the (n-1)x(n-1) submatrix after removing the given row and column."""
    minor = []
    for r in range(len(matrix)):
        if r == row_to_remove:
            continue
        new_row = []
        for c in range(len(matrix[r])):
            if c == col_to_remove:
                continue
            new_row.append(matrix[r][c])
        minor.append(new_row)
    return minor


def determinant_laplace(matrix):
    """
    Standard Laplace (cofactor) expansion along the first row using explicit submatrices.
    Time: Theta(n!), Auxiliary Space: Theta(n^3).
    """
    validate_matrix(matrix)
    return _laplace_recursive(matrix)


def _laplace_recursive(matrix):
    n = len(matrix)

    # Base case 1: 1x1 matrix
    if n == 1:
        return matrix[0][0]

    # Base case 2: 2x2 matrix
    if n == 2:
        return matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]

    # Recursive case: expand along row 0
    det = 0
    for col in range(n):
        sign = 1 if col % 2 == 0 else -1
        minor = get_minor(matrix, 0, col)
        det += sign * matrix[0][col] * _laplace_recursive(minor)

    return det


def determinant_laplace_optimized(matrix):
    """
    Space-optimized Laplace expansion using an array-backed active-column linked list.
    Eliminates submatrix allocation while preserving strict Theta(n!) time.
    Time: Theta(n!), Auxiliary Space: Theta(n).
    """
    validate_matrix(matrix)
    n = len(matrix)

    # 1-based column indices with sentinel head at index 0:
    # next_col[0] -> 1 -> 2 -> ... -> n -> 0 (end)
    next_col = list(range(1, n + 1)) + [0]
    return _laplace_linked(matrix, 0, next_col, n)


def _laplace_linked(matrix, row, next_col, remaining):
    # Base case 1: 1x1 submatrix
    if remaining == 1:
        c0 = next_col[0]
        return matrix[row][c0 - 1]

    # Base case 2: 2x2 submatrix (O(1) active column lookup)
    if remaining == 2:
        c0 = next_col[0]
        c1 = next_col[c0]
        return (
            matrix[row][c0 - 1] * matrix[row + 1][c1 - 1]
            - matrix[row][c1 - 1] * matrix[row + 1][c0 - 1]
        )

    # Recursive case: traverse only active columns in left-to-right order
    det = 0
    sign = 1
    prev = 0
    col = next_col[0]

    while col != 0:
        # Unlink current column in O(1)
        next_col[prev] = next_col[col]

        det += sign * matrix[row][col - 1] * _laplace_linked(
            matrix, row + 1, next_col, remaining - 1
        )

        # Restore column on backtrack in O(1)
        next_col[prev] = col

        sign = -sign
        prev = col
        col = next_col[col]

    return det


def determinant_gaussian(matrix):
    """
    Reference O(n^3) determinant via Gaussian elimination with partial pivoting.
    Used for cross-checking correctness and contrasting runtime scaling.
    A pivot with absolute value below 1e-12 is treated as zero (singular matrix).
    """
    validate_matrix(matrix)
    n = len(matrix)
    a = [[float(x) for x in row] for row in matrix]  # work on a copy
    det = 1.0

    for col in range(n):
        pivot = max(range(col, n), key=lambda r: abs(a[r][col]))
        if abs(a[pivot][col]) < 1e-12:
            return 0.0
        if pivot != col:
            a[col], a[pivot] = a[pivot], a[col]
            det = -det
        det *= a[col][col]
        for r in range(col + 1, n):
            factor = a[r][col] / a[col][col]
            for c in range(col, n):
                a[r][c] -= factor * a[col][c]

    return det


def run_tests():
    """Verify correctness across all three algorithms on standard, random, and invalid inputs."""
    test_cases = [
        ("1x1 Matrix", [[7]], 7),
        ("2x2 Matrix", [[4, 6], [3, 8]], 14),
        ("3x3 Matrix", [[6, 1, 1], [4, -2, 5], [2, 8, 7]], -306),
        (
            "4x4 Matrix",
            [
                [3, 2, 0, 1],
                [4, 0, 1, 2],
                [3, 0, 2, 1],
                [9, 2, 3, 1],
            ],
            24,
        ),
        (
            "3x3 Singular Matrix",
            [[1, 2, 3], [4, 5, 6], [7, 8, 9]],
            0,
        ),
    ]

    print("=== Correctness Verification ===")
    for name, mat, expected in test_cases:
        std = determinant_laplace(mat)
        opt = determinant_laplace_optimized(mat)
        gauss = determinant_gaussian(mat)
        ok = (std == expected) and (opt == expected) and (abs(gauss - expected) < 1e-9)
        status = "PASS" if ok else "FAIL"
        print(
            f"[{status}] {name}: std={std}, opt={opt}, gauss={gauss:.2f}, expected={expected}"
        )

    # Randomized cross-check: Standard Laplace vs. Optimized Laplace vs. Gaussian Elimination
    rng = random.Random(42)
    mismatches = 0
    trials = 0
    for n in range(1, 7):
        for _ in range(50):
            mat = [[rng.randint(-9, 9) for _ in range(n)] for _ in range(n)]
            trials += 1
            d_std = determinant_laplace(mat)
            d_opt = determinant_laplace_optimized(mat)
            d_gauss = determinant_gaussian(mat)
            if d_std != d_opt or abs(d_std - d_gauss) > 1e-6:
                mismatches += 1
    status = "PASS" if mismatches == 0 else "FAIL"
    print(
        f"[{status}] Random cross-check (Std vs Opt vs Gauss): {trials} matrices, {mismatches} mismatches"
    )

    # Edge-case validation check across all entry points
    invalid_cases = [
        ("Empty Matrix", []),
        ("Non-Square Matrix", [[1, 2, 3], [4, 5, 6]]),
        ("Jagged Matrix", [[1, 2], [3]]),
        ("Boolean Entry Matrix", [[1, True], [3, 4]]),
        ("Non-Numeric Matrix", [[1, "a"], [3, 4]]),
        ("NaN Matrix", [[1, float("nan")], [3, 4]]),
        ("Infinite Matrix", [[1, float("inf")], [3, 4]]),
    ]
    for name, mat in invalid_cases:
        all_raised = True
        for fn in (determinant_laplace, determinant_laplace_optimized, determinant_gaussian):
            try:
                fn(mat)
                all_raised = False
            except ValueError:
                pass
        status = "PASS" if all_raised else "FAIL"
        print(f"[{status}] {name}: raised ValueError across all 3 methods")


def _best_time_ms(func, matrix, repeats):
    """Minimum wall-clock time (ms) over several runs to reduce timer and OS noise."""
    best = float("inf")
    for _ in range(repeats):
        start = time.perf_counter()
        func(matrix)
        best = min(best, (time.perf_counter() - start) * 1000)
    return best


def run_benchmark(max_n=9):
    """Compare empirical runtime of Standard Laplace, O(n)-Space Laplace, and Gaussian Elimination."""
    print("\n=== Empirical Runtime Benchmark (Python) ===")
    print(
        f"{'n':>3} | {'Std Laplace (ms)':>16} | {'T(n)/T(n-1)':>11} | "
        f"{'Opt Laplace (ms)':>16} | {'Speedup':>8} | {'Gauss (ms)':>10}"
    )
    print("-" * 79)

    previous_std = None
    for n in range(2, max_n + 1):
        matrix = [
            [(i + 1) * (j + 2) + (1 if i == j else 0) for j in range(n)]
            for i in range(n)
        ]
        repeats = 20 if n <= 6 else (5 if n <= 8 else 2)

        std_ms = _best_time_ms(determinant_laplace, matrix, repeats)
        opt_ms = _best_time_ms(determinant_laplace_optimized, matrix, repeats)
        gauss_ms = _best_time_ms(determinant_gaussian, matrix, repeats)

        ratio = "-" if previous_std is None else f"{std_ms / previous_std:.2f}x"
        speedup = f"{std_ms / opt_ms:.2f}x" if opt_ms > 0 else "-"
        print(
            f"{n:>3} | {std_ms:>16.4f} | {ratio:>11} | "
            f"{opt_ms:>16.4f} | {speedup:>8} | {gauss_ms:>10.4f}"
        )
        previous_std = std_ms


if __name__ == "__main__":
    run_tests()
    run_benchmark(max_n=9)
