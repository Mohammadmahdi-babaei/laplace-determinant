public class Determinant {

    /**
     * Validate that the matrix is non-null, non-empty, and square (n x n).
     */
    public static void validateMatrix(double[][] matrix) {
        if (matrix == null || matrix.length == 0) {
            throw new IllegalArgumentException("Matrix must be non-null and non-empty.");
        }

        int n = matrix.length;
        for (int i = 0; i < n; i++) {
            if (matrix[i] == null || matrix[i].length != n) {
                throw new IllegalArgumentException(
                    "Matrix must be square (" + n + "x" + n + ")."
                );
            }
        }
    }

    /**
     * Build the (n-1)x(n-1) submatrix by excluding rowToRemove and colToRemove.
     */
    public static double[][] getMinor(double[][] matrix, int rowToRemove, int colToRemove) {
        int n = matrix.length;
        double[][] minor = new double[n - 1][n - 1];

        int minorRow = 0;
        for (int r = 0; r < n; r++) {
            if (r == rowToRemove) {
                continue;
            }
            int minorCol = 0;
            for (int c = 0; c < n; c++) {
                if (c == colToRemove) {
                    continue;
                }
                minor[minorRow][minorCol] = matrix[r][c];
                minorCol++;
            }
            minorRow++;
        }

        return minor;
    }

    /**
     * Public entry point: validates input and computes determinant via Laplace expansion.
     */
    public static double determinantLaplace(double[][] matrix) {
        validateMatrix(matrix);
        return laplaceRecursive(matrix);
    }

    private static double laplaceRecursive(double[][] matrix) {
        int n = matrix.length;

        // Base case 1: 1x1 matrix
        if (n == 1) {
            return matrix[0][0];
        }

        // Base case 2: 2x2 matrix
        if (n == 2) {
            return matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0];
        }

        // Recursive case: cofactor expansion along row 0
        double det = 0.0;
        for (int col = 0; col < n; col++) {
            double sign = (col % 2 == 0) ? 1.0 : -1.0;
            double[][] minor = getMinor(matrix, 0, col);
            det += sign * matrix[0][col] * laplaceRecursive(minor);
        }

        return det;
    }

    private static void verifyCase(String name, double[][] matrix, double expected) {
        double computed = determinantLaplace(matrix);
        boolean passed = Math.abs(computed - expected) < 1e-9;
        System.out.printf("[%s] %s: computed=%.2f, expected=%.2f%n",
                passed ? "PASS" : "FAIL", name, computed, expected);
    }

    public static void runTests() {
        System.out.println("=== Correctness Verification ===");

        verifyCase("1x1 Matrix", new double[][]{{7}}, 7);
        verifyCase("2x2 Matrix", new double[][]{{4, 6}, {3, 8}}, 14);
        verifyCase("3x3 Matrix", new double[][]{
            {6, 1, 1},
            {4, -2, 5},
            {2, 8, 7}
        }, -306);
        verifyCase("4x4 Matrix", new double[][]{
            {3, 2, 0, 1},
            {4, 0, 1, 2},
            {3, 0, 2, 1},
            {9, 2, 3, 1}
        }, 24);
        verifyCase("3x3 Singular Matrix", new double[][]{
            {1, 2, 3},
            {4, 5, 6},
            {7, 8, 9}
        }, 0);

        double[][][] invalidMatrices = {
            {},
            {{1, 2, 3}, {4, 5, 6}},
            {{1, 2}, {3}}
        };
        String[] invalidNames = {"Empty Matrix", "Non-Square Matrix", "Jagged Matrix"};

        for (int i = 0; i < invalidMatrices.length; i++) {
            try {
                determinantLaplace(invalidMatrices[i]);
                System.out.println("[FAIL] " + invalidNames[i] + ": expected IllegalArgumentException");
            } catch (IllegalArgumentException e) {
                System.out.println("[PASS] " + invalidNames[i] + ": raised IllegalArgumentException as expected");
            }
        }
    }

    public static void runBenchmark(int maxN) {
        System.out.println("\n=== Empirical Runtime Benchmark (Java) ===");
        System.out.printf("%3s | %14s%n", "n", "Time (ms)");
        System.out.println("---------------------");

        for (int n = 2; n <= maxN; n++) {
            double[][] matrix = new double[n][n];
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    matrix[i][j] = (i + 1) * (j + 2) + (i == j ? 1 : 0);
                }
            }

            long start = System.nanoTime();
            determinantLaplace(matrix);
            double elapsedMs = (System.nanoTime() - start) / 1_000_000.0;
            System.out.printf("%3d | %14.4f%n", n, elapsedMs);
        }
    }

    public static void main(String[] args) {
        runTests();
        runBenchmark(10);
    }
}
