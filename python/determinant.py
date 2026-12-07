import time


def validate_matrix(matrix):
    """Validate that the input is a non-empty square (n x n) matrix."""
    if not isinstance(matrix, list) or len(matrix) == 0:
        raise ValueError("Matrix must be a non-empty 2D list.")

    n = len(matrix)
    for row in matrix:
        if not isinstance(row, list) or len(row) != n:
            raise ValueError(
                f"Matrix must be square ({n}x{n}); found a row of invalid length."
            )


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
    Compute the determinant of a square matrix recursively
    using Laplace (cofactor) expansion along the first row.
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


def run_tests():
    """Verify correctness on standard matrices and edge cases."""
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
        result = determinant_laplace(mat)
        status = "PASS" if result == expected else "FAIL"
        print(f"[{status}] {name}: computed={result}, expected={expected}")

    # Edge-case validation check
    invalid_cases = [
        ("Empty Matrix", []),
        ("Non-Square Matrix", [[1, 2, 3], [4, 5, 6]]),
        ("Jagged Matrix", [[1, 2], [3]]),
    ]
    for name, mat in invalid_cases:
        try:
            determinant_laplace(mat)
            print(f"[FAIL] {name}: expected ValueError")
        except ValueError:
            print(f"[PASS] {name}: raised ValueError as expected")


def run_benchmark(max_n=9):
    """Measure empirical runtime growth for matrix sizes 2..max_n."""
    print("\n=== Empirical Runtime Benchmark (Python) ===")
    print(f"{'n':>3} | {'Time (ms)':>14}")
    print("-" * 21)

    for n in range(2, max_n + 1):
        matrix = [
            [(i + 1) * (j + 2) + (1 if i == j else 0) for j in range(n)]
            for i in range(n)
        ]
        start = time.perf_counter()
        determinant_laplace(matrix)
        elapsed_ms = (time.perf_counter() - start) * 1000
        print(f"{n:>3} | {elapsed_ms:>14.4f}")


if __name__ == "__main__":
    run_tests()
    run_benchmark(max_n=9)
