import java.util.Random;

public class Determinant {

    /** Prevents the JIT compiler from eliminating benchmark calls as dead code. */
    private static volatile double sink;

    /**
     * Validate that the matrix is non-null, non-empty, square (n x n), and finite.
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
            for (int j = 0; j < n; j++) {
                if (Double.isNaN(matrix[i][j]) || Double.isInfinite(matrix[i][j])) {
                    throw new IllegalArgumentException(
                        "Matrix entries must be finite (no NaN or infinity)."
                    );
                }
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
     * Standard Laplace expansion with explicit submatrix allocation.
     * Time: Theta(n!), Auxiliary Space: Theta(n^3).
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

    /**
     * Space-optimized Laplace expansion using an array-backed active-column linked list.
     * Eliminates submatrix allocation while preserving strict Theta(n!) time.
     * Time: Theta(n!), Auxiliary Space: Theta(n).
     */
    public static double determinantLaplaceOptimized(double[][] matrix) {
        validateMatrix(matrix);
        int n = matrix.length;

        // 1-based column indices with sentinel head at index 0:
        // nextCol[0] -> 1 -> 2 -> ... -> n -> 0 (end)
        int[] nextCol = new int[n + 1];
        for (int i = 0; i < n; i++) {
            nextCol[i] = i + 1;
        }
        nextCol[n] = 0;

        return laplaceLinked(matrix, 0, nextCol, n);
    }

    private static double laplaceLinked(double[][] matrix, int row, int[] nextCol, int remaining) {
        // Base case 1: 1x1 submatrix
        if (remaining == 1) {
            int c0 = nextCol[0];
            return matrix[row][c0 - 1];
        }

        // Base case 2: 2x2 submatrix (O(1) active column lookup)
        if (remaining == 2) {
            int c0 = nextCol[0];
            int c1 = nextCol[c0];
            return matrix[row][c0 - 1] * matrix[row + 1][c1 - 1]
                 - matrix[row][c1 - 1] * matrix[row + 1][c0 - 1];
        }

        // Recursive case: traverse only active columns in left-to-right order
        double det = 0.0;
        double sign = 1.0;
        int prev = 0;
        int col = nextCol[0];

        while (col != 0) {
            // Unlink current column in O(1)
            nextCol[prev] = nextCol[col];

            det += sign * matrix[row][col - 1]
                 * laplaceLinked(matrix, row + 1, nextCol, remaining - 1);

            // Restore column on backtrack in O(1)
            nextCol[prev] = col;

            sign = -sign;
            prev = col;
            col = nextCol[col];
        }

        return det;
    }

    /**
     * Reference O(n^3) determinant via Gaussian elimination with partial pivoting.
     * Used for cross-checking correctness and contrasting runtime scaling.
     * A pivot with absolute value below 1e-12 is treated as zero (singular matrix).
     */
    public static double determinantGaussian(double[][] matrix) {
        validateMatrix(matrix);
        int n = matrix.length;
        double[][] a = new double[n][];
        for (int i = 0; i < n; i++) {
            a[i] = matrix[i].clone(); // work on a copy
        }

        double det = 1.0;
        for (int col = 0; col < n; col++) {
            int pivot = col;
            for (int r = col + 1; r < n; r++) {
                if (Math.abs(a[r][col]) > Math.abs(a[pivot][col])) {
                    pivot = r;
                }
            }
            if (Math.abs(a[pivot][col]) < 1e-12) {
                return 0.0;
            }
            if (pivot != col) {
                double[] tmp = a[col];
                a[col] = a[pivot];
                a[pivot] = tmp;
                det = -det;
            }
            det *= a[col][col];
            for (int r = col + 1; r < n; r++) {
                double factor = a[r][col] / a[col][col];
                for (int c = col; c < n; c++) {
                    a[r][c] -= factor * a[col][c];
                }
            }
        }

        return det;
    }

    private static void verifyCase(String name, double[][] matrix, double expected) {
        double std = determinantLaplace(matrix);
        double opt = determinantLaplaceOptimized(matrix);
        double gauss = determinantGaussian(matrix);
        boolean passed = Math.abs(std - expected) < 1e-9
                      && Math.abs(opt - expected) < 1e-9
                      && Math.abs(gauss - expected) < 1e-9;
        System.out.printf("[%s] %s: std=%.2f, opt=%.2f, gauss=%.2f, expected=%.2f%n",
                passed ? "PASS" : "FAIL", name, std, opt, gauss, expected);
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

        // Randomized cross-check: Standard Laplace vs. Optimized Laplace vs. Gaussian Elimination
        Random rng = new Random(42);
        int trials = 0;
        int mismatches = 0;
        for (int n = 1; n <= 6; n++) {
            for (int t = 0; t < 50; t++) {
                double[][] m = new double[n][n];
                for (int i = 0; i < n; i++) {
                    for (int j = 0; j < n; j++) {
                        m[i][j] = rng.nextInt(19) - 9;
                    }
                }
                trials++;
                double dStd = determinantLaplace(m);
                double dOpt = determinantLaplaceOptimized(m);
                double dGauss = determinantGaussian(m);
                if (Math.abs(dStd - dOpt) > 1e-6 || Math.abs(dStd - dGauss) > 1e-6) {
                    mismatches++;
                }
            }
        }
        System.out.printf("[%s] Random cross-check (Std vs Opt vs Gauss): %d matrices, %d mismatches%n",
                mismatches == 0 ? "PASS" : "FAIL", trials, mismatches);

        double[][][] invalidMatrices = {
            {},
            {{1, 2, 3}, {4, 5, 6}},
            {{1, 2}, {3}},
            {{1, Double.NaN}, {3, 4}},
            {{1, Double.POSITIVE_INFINITY}, {3, 4}}
        };
        String[] invalidNames = {
            "Empty Matrix", "Non-Square Matrix", "Jagged Matrix", "NaN Matrix", "Infinite Matrix"
        };

        for (int i = 0; i < invalidMatrices.length; i++) {
            boolean allRaised = true;
            try { determinantLaplace(invalidMatrices[i]); allRaised = false; }
            catch (IllegalArgumentException ignored) {}
            try { determinantLaplaceOptimized(invalidMatrices[i]); allRaised = false; }
            catch (IllegalArgumentException ignored) {}
            try { determinantGaussian(invalidMatrices[i]); allRaised = false; }
            catch (IllegalArgumentException ignored) {}

            System.out.printf("[%s] %s: raised IllegalArgumentException across all 3 methods%n",
                    allRaised ? "PASS" : "FAIL", invalidNames[i]);
        }
    }

    private static double[][] benchmarkMatrix(int n) {
        double[][] matrix = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                matrix[i][j] = (i + 1) * (j + 2) + (i == j ? 1 : 0);
            }
        }
        return matrix;
    }

    /** Minimum wall-clock time (ms) over several runs to reduce timer and scheduler noise. */
    private static double bestTimeMs(int mode, double[][] matrix, int repeats) {
        double best = Double.MAX_VALUE;
        for (int k = 0; k < repeats; k++) {
            long start = System.nanoTime();
            if (mode == 0) {
                sink = determinantLaplace(matrix);
            } else if (mode == 1) {
                sink = determinantLaplaceOptimized(matrix);
            } else {
                sink = determinantGaussian(matrix);
            }
            best = Math.min(best, (System.nanoTime() - start) / 1_000_000.0);
        }
        return best;
    }

    public static void runBenchmark(int maxN) {
        // JIT warm-up so small-n timings are not dominated by interpreter startup
        double[][] warmupMatrix = benchmarkMatrix(7);
        for (int w = 0; w < 200; w++) {
            sink = determinantLaplace(warmupMatrix);
            sink = determinantLaplaceOptimized(warmupMatrix);
            sink = determinantGaussian(warmupMatrix);
        }

        System.out.println("\n=== Empirical Runtime Benchmark (Java) ===");
        System.out.printf("%3s | %16s | %11s | %16s | %8s | %10s%n",
                "n", "Std Laplace (ms)", "T(n)/T(n-1)", "Opt Laplace (ms)", "Speedup", "Gauss (ms)");
        System.out.println("-------------------------------------------------------------------------------");

        double previousStd = -1.0;
        for (int n = 2; n <= maxN; n++) {
            double[][] matrix = benchmarkMatrix(n);
            int repeats = (n <= 6) ? 20 : (n <= 8 ? 5 : 3);

            double stdMs = bestTimeMs(0, matrix, repeats);
            double optMs = bestTimeMs(1, matrix, repeats);
            double gaussMs = bestTimeMs(2, matrix, repeats);

            String ratio = (previousStd < 0) ? "-" : String.format("%.2fx", stdMs / previousStd);
            String speedup = (optMs > 0.0) ? String.format("%.2fx", stdMs / optMs) : "-";
            System.out.printf("%3d | %16.4f | %11s | %16.4f | %8s | %10.4f%n",
                    n, stdMs, ratio, optMs, speedup, gaussMs);
            previousStd = stdMs;
        }
    }

    public static void main(String[] args) {
        runTests();
        runBenchmark(10);
    }
}
