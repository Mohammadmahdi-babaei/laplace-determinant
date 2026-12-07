# Matrix Determinant via Laplace Expansion

![Python](https://img.shields.io/badge/Python-3.x-3776AB?style=flat-square&logo=python&logoColor=white)
![Java](https://img.shields.io/badge/Java-11%2B-ED8B00?style=flat-square&logo=openjdk&logoColor=white)
![Time Complexity](https://img.shields.io/badge/Time_Complexity-%CE%98(n!)-B91C1C?style=flat-square)
![Space Complexity](https://img.shields.io/badge/Space_Complexity-%CE%98(n%C2%B3)_%7C_%CE%98(n)-1D4ED8?style=flat-square)
![Reference](https://img.shields.io/badge/Reference-O(n%C2%B3)_Gauss-0F766E?style=flat-square)
![Status](https://img.shields.io/badge/Status-Verified-15803D?style=flat-square)
![License](https://img.shields.io/badge/License-MIT-475569?style=flat-square)

---

## Abstract

This repository provides clean, self-contained implementations of the **Laplace (cofactor) expansion** algorithm for computing the determinant of an $n \times n$ matrix in both **Python** and **Java**, accompanied by a rigorous asymptotic complexity proof, cross-algorithm verification, and empirical runtime benchmarks. Each language implements three methods side by side:

1. **Standard Laplace Expansion** ($\Theta(n!)$ time, $\Theta(n^3)$ auxiliary space) using explicit minor submatrices.
2. **Space-Optimized Laplace Expansion** ($\Theta(n!)$ time, $\Theta(n)$ auxiliary space) using an array-backed active-column linked list that eliminates heap allocation without degrading asymptotic time.
3. **Gaussian Elimination with Partial Pivoting** ($O(n^3)$ time, $O(n^2)$ auxiliary space) serving as an independent numerical reference for 300-matrix randomized cross-checking and runtime scaling comparison.

---

## Repository Architecture

```text
laplace-determinant/
├── assets/
│   └── benchmark_chart.png  # 3-way empirical runtime and asymptotic scaling visualization
├── java/
│   └── Determinant.java     # Standard & O(n)-space Laplace, Gaussian reference, tests, JIT benchmark (Java)
├── python/
│   └── determinant.py       # Standard & O(n)-space Laplace, Gaussian reference, tests, benchmark (Python)
├── .gitignore               # Excludes compiled bytecode (__pycache__, *.class) and local IDE metadata
├── LICENSE                  # MIT License
└── README.md                # Mathematical derivation, complexity proofs, benchmarks, and usage guide
```

---

## Mathematical Foundation

For an $n \times n$ square matrix $A = [a_{i,j}]$, the determinant computed via Laplace expansion along the first row ($i = 0$) is defined recursively as:

$$\det(A) = \sum_{j=0}^{n-1} (-1)^{j} \cdot a_{0,j} \cdot \det(M_{0,j})$$

Where:
- $a_{0,j}$ is the entry in row $0$ and column $j$.
- $(-1)^{j}$ is the alternating cofactor sign factor for row $0$.
- $M_{0,j}$ is the $(n-1) \times (n-1)$ **minor submatrix** formed by removing row $0$ and column $j$ from $A$.

### Base Cases

- For $n = 1$:

$$\det([a_{0,0}]) = a_{0,0}$$

- For $n = 2$:

$$\det\begin{pmatrix} a_{0,0} & a_{0,1} \\ a_{1,0} & a_{1,1} \end{pmatrix} = a_{0,0}a_{1,1} - a_{0,1}a_{1,0}$$

---

## Complexity Analysis

### 1. Time Complexity: $\Theta(n!)$

At each recursive call of order $n \ge 3$, the standard algorithm iterates across all $n$ columns of the first row. In each iteration, it constructs an $(n-1) \times (n-1)$ submatrix in $c(n-1)^2$ operations and invokes a recursive call of size $n - 1$.

The exact recurrence relation is:

$$T(n) = n \cdot T(n - 1) + c \cdot n(n - 1)^2, \quad T(2) = c_0$$

#### Tight Asymptotic Proof (Telescoping via $n!$)

Dividing both sides by $n!$:

$$\frac{T(n)}{n!} = \frac{T(n - 1)}{(n - 1)!} + c \cdot \frac{(n - 1)^2}{(n - 1)!} = \frac{T(n - 1)}{(n - 1)!} + c \cdot \frac{n - 1}{(n - 2)!}$$

Summing from $k = 3$ to $n$ telescopes the left-hand side:

$$\frac{T(n)}{n!} = \frac{T(2)}{2!} + c \sum_{k=3}^{n} \frac{k - 1}{(k - 2)!}$$

Substituting $m = k - 2$:

$$\sum_{m=1}^{\infty} \frac{m + 1}{m!} = \sum_{m=1}^{\infty} \frac{1}{(m - 1)!} + \sum_{m=1}^{\infty} \frac{1}{m!} = e + (e - 1) = 2e - 1 \approx 4.4366$$

Because the series converges to a finite constant:

$$\frac{T(n)}{n!} = \Theta(1) \implies T(n) = \Theta(n!)$$

> **Analytical Note:** A common misconception is claiming $O(n^2 \cdot n!)$ due to submatrix construction. As shown above, the submatrix allocation cost at shallower levels is absorbed into the constant factor $(2e - 1)$, leaving the tight bound strictly $\Theta(n!)$.

---

### 2. Space Complexity: Standard $\Theta(n^3)$ vs. Optimized $\Theta(n)$ vs. Gaussian $O(n^2)$

| Method | Mechanism | Time Complexity | Auxiliary Space | Constant-Factor Profile |
| :--- | :--- | :---: | :---: | :--- |
| **Standard Laplace** (`determinantLaplace`) | Explicit $(n-k) \times (n-k)$ minor copies | $\Theta(n!)$ | $\Theta(n^3)$ | High (repeated heap allocations per recursive call) |
| **Optimized Laplace** (`determinantLaplaceOptimized`) | Array-backed active-column linked list (`nextCol[]`) | $\Theta(n!)$ | $\Theta(n)$ | Zero minor copies (~3x–3.8x faster in Python, ~14x–23x faster in Java for $n \ge 5$) |
| **Gaussian Elimination** (`determinantGaussian`) | Partial pivoting on a copied $n \times n$ matrix | $O(n^3)$ | $O(n^2)$ | Orders of magnitude faster for $n \ge 5$ |

#### Standard Variant ($\Theta(n^3)$ Auxiliary Space)

- **Call Stack Depth:** At most $n - 1$ active frames (orders $n, n - 1, \dots, 2$, terminating at the $2 \times 2$ base case).
- **Active Submatrix Memory:** Only one root-to-leaf branch of the recursion tree is active at any instant. Along the deepest execution path, the stack holds submatrices of dimensions $(n-1)^2, (n-2)^2, \dots, 2^2$:

$$S_{\text{std}}(n) = O(n) + \sum_{k=2}^{n-1} k^2 = O(n) + \left(\frac{(n - 1)n(2n - 1)}{6} - 1\right) = \Theta(n^3)$$

#### Active-Column Linked-List Optimization ($\Theta(n)$ Space, Strict $\Theta(n!)$ Time)

A naive boolean mask (`boolean[] usedCols`) lowers space to $\Theta(n)$ but degrades time complexity to $\Theta(n \cdot n!)$ because each of the $\frac{n!}{2}$ base-case leaves must scan all $n$ entries to locate the remaining two columns.

To preserve **strict $\Theta(n!)$ time** while achieving **$\Theta(n)$ auxiliary space**, the optimized variant maintains a lightweight array-backed singly linked list (`nextCol[]` of length $n + 1$, with sentinel head `0`) tracking active columns in left-to-right order:
- Removing a column prior to recursion takes $O(1)$ (`nextCol[prev] = nextCol[col]`).
- Restoring the column on backtrack takes $O(1)$ (`nextCol[prev] = col`).
- Retrieving the final two columns at the $2 \times 2$ base case takes $O(1)$ (`c0 = nextCol[0]`, `c1 = nextCol[c0]`).

---

### 3. Practical Scaling Comparison

Laplace expansion is suitable for theoretical study and small matrices ($n \le 10$). For production numerical computing, **LU Decomposition** or **Gaussian Elimination** computes determinants in $O(n^3)$ time.

| Matrix Size ($n$) | Laplace Expansion ($n!$) | Gaussian Elimination ($\approx \frac{2}{3}n^3$) | Practical Feasibility (Laplace) |
| :---: | :---: | :---: | :--- |
| $3$ | $6$ | $18$ | Instantaneous |
| $5$ | $120$ | $83$ | Instantaneous |
| $8$ | $40,320$ | $341$ | Milliseconds |
| $10$ | $3,628,800$ | $667$ | Sub-second in Java, several seconds in Python |
| $12$ | $479,001,600$ | $1,152$ | Seconds in Java, minutes in Python |
| $15$ | $1.31 \times 10^{12}$ | $2,250$ | Impractical (hours to days) |
| $20$ | $2.43 \times 10^{18}$ | $5,333$ | Computationally infeasible |

---

## Empirical Benchmarks & Visualization

![Empirical Runtime and Asymptotic Scaling Benchmark](assets/benchmark_chart.png)

### 1. Measured 3-Way Runtime Results (Python 3, Best of Repeats)

| $n$ | Standard Laplace (ms) | Ratio $T(n)/T(n-1)$ | Optimized Laplace (ms) | Opt Speedup | Gaussian Elimination (ms) |
| :---: | ---: | :---: | ---: | :---: | ---: |
| 2 | `0.0039` | — | `0.0050` | `0.77x` | `0.0118` |
| 3 | `0.0165` | `4.25x` | `0.0101` | `1.63x` | `0.0200` |
| 4 | `0.0723` | `4.39x` | `0.0296` | `2.44x` | `0.0303` |
| 5 | `0.3165` | `4.38x` | `0.1146` | `2.76x` | `0.0454` |
| 6 | `1.8839` | `5.95x` | `0.5551` | `3.39x` | `0.0566` |
| 7 | `14.8267` | `7.87x` | `4.2286` | `3.51x` | `0.0894` |
| 8 | `124.0436` | `8.37x` | `35.2793` | `3.52x` | `0.1192` |
| 9 | `1058.6164` | `8.53x` | `277.6062` | `3.81x` | `0.1375` |

### 2. Measured 3-Way Runtime Results (Java / OpenJDK 17, Best of Repeats After JIT Warm-Up)

Best of several runs after a 200-iteration JIT warm-up (absolute timings vary by hardware; small-$n$ timings are close to timer resolution):

| $n$ | Standard Laplace (ms) | Ratio $T(n)/T(n-1)$ | Optimized Laplace (ms) | Opt Speedup | Gaussian Elimination (ms) |
| :---: | ---: | :---: | ---: | :---: | ---: |
| 2 | `0.0001` | — | `0.0002` | `0.86x` | `0.0005` |
| 3 | `0.0007` | `5.66x` | `0.0002` | `4.32x` | `0.0007` |
| 4 | `0.0026` | `3.53x` | `0.0003` | `8.32x` | `0.0008` |
| 5 | `0.0194` | `7.52x` | `0.0010` | `19.01x` | `0.0012` |
| 6 | `0.1181` | `6.09x` | `0.0084` | `14.08x` | `0.0018` |
| 7 | `0.8037` | `6.80x` | `0.0340` | `23.65x` | `0.0021` |
| 8 | `5.9751` | `7.43x` | `0.4214` | `14.18x` | `0.0038` |
| 9 | `63.0145` | `10.55x` | `3.0360` | `20.76x` | `0.0018` |
| 10 | `551.8797` | `8.76x` | `37.3276` | `14.78x` | `0.0022` |

> **Empirical Observation:** Since $T(n) \approx n \cdot T(n-1)$, the ratio between consecutive matrix orders converges toward $n$ in both languages, directly confirming $\Theta(n!)$ growth. Eliminating submatrix allocation via the $\Theta(n)$-space linked list delivers a **~3x–3.8x** constant-factor speedup in Python (`1,058.6 ms` to `277.6 ms` at $n = 9$) and a much larger **~14x–23x** speedup in Java (`551.9 ms` to `37.3 ms` at $n = 10$) because JIT-compiled code avoids millions of `double[][]` heap allocations and GC pressure. Even so, both Laplace variants remain asymptotically factorial, whereas Gaussian elimination stays in the microsecond range (`0.0022 ms` at $n = 10$ in Java).

---

## Implementation Highlights & Edge-Case Handling

Both Python and Java implementations share identical validation contracts and test coverage:

- **Upfront Input Validation:** `validate_matrix` / `validateMatrix` runs once at each public entry point before recursion begins, avoiding redundant $O(n)$ validation overhead inside recursive calls.
- **Defensive Error Handling:** Rejects empty matrices, `null` inputs (Java), non-square dimensions ($m \times n$ where $m \neq n$), jagged arrays with inconsistent row lengths, boolean or non-numeric entries (Python), and `NaN` / infinite values (both).
- **Explicit Base Cases:** Terminates at $n = 1$ and $n = 2$ to avoid unnecessary work at recursion leaves.
- **Benchmark Rigor (Java):** Uses a `volatile double sink` field and a 200-iteration JIT warm-up loop so dead-code elimination and interpreter startup do not distort measurements.
- **Numeric Precision:** Python computes both Laplace variants using arbitrary-precision integers (exact for integer matrices), whereas Java and Gaussian elimination operate on IEEE-754 `double` values and compare results within a $10^{-6}$–$10^{-9}$ tolerance.

---

## Verification Suite

Both scripts execute an automated verification suite across all three methods:

| Test Case | Matrix Dimension | Expected Result | Validation Objective |
| :--- | :---: | :---: | :--- |
| Single Element | $1 \times 1$ | `7` | Base case $n = 1$ |
| Standard $2 \times 2$ | $2 \times 2$ | `14` | Base case $n = 2$ |
| General $3 \times 3$ | $3 \times 3$ | `-306` | Negative determinant and sign alternation |
| General $4 \times 4$ | $4 \times 4$ | `24` | Multi-level recursive cofactor expansion |
| Singular Matrix | $3 \times 3$ | `0` | Linearly dependent rows |
| Random Cross-Check | $n = 1 \dots 6$ | Std = Opt = Gauss | 300 seeded random integer matrices across all 3 methods |
| Empty / Non-Square / Jagged | Invalid | Exception | Structural boundary validation |
| Boolean / Non-Numeric / `NaN` / `Inf` | Invalid | Exception | Entry-level finiteness and type validation |

### Sample Verification Output

```text
=== Correctness Verification ===
[PASS] 1x1 Matrix: std=7, opt=7, gauss=7.00, expected=7
[PASS] 2x2 Matrix: std=14, opt=14, gauss=14.00, expected=14
[PASS] 3x3 Matrix: std=-306, opt=-306, gauss=-306.00, expected=-306
[PASS] 4x4 Matrix: std=24, opt=24, gauss=24.00, expected=24
[PASS] 3x3 Singular Matrix: std=0, opt=0, gauss=0.00, expected=0
[PASS] Random cross-check (Std vs Opt vs Gauss): 300 matrices, 0 mismatches
[PASS] Empty Matrix: raised ValueError across all 3 methods
[PASS] Non-Square Matrix: raised ValueError across all 3 methods
[PASS] Jagged Matrix: raised ValueError across all 3 methods
[PASS] Boolean Entry Matrix: raised ValueError across all 3 methods
[PASS] Non-Numeric Matrix: raised ValueError across all 3 methods
[PASS] NaN Matrix: raised ValueError across all 3 methods
[PASS] Infinite Matrix: raised ValueError across all 3 methods
```

---

## Execution & Reproducibility

### Prerequisites

- **Python:** Version 3.8 or higher
- **Java:** JDK 11 or higher (verified on OpenJDK 17)

### Clone the Repository

```bash
git clone https://github.com/Mohammadmahdi-babaei/laplace-determinant.git
cd laplace-determinant
```

### Run Python Implementation

```bash
python python/determinant.py
```

### Compile and Run Java Implementation

```bash
javac java/Determinant.java
java -cp java Determinant
```

Both commands execute the full correctness suite (including the 300-matrix random cross-check) followed by the 3-way empirical runtime benchmark. The Python benchmark stops at $n = 9$ and Java at $n = 10$ to keep runtime practical.

---

## License

Released under the [MIT License](LICENSE).

---

## Author

**Mohammadmahdi Babaei**
- GitHub: [@Mohammadmahdi-babaei](https://github.com/Mohammadmahdi-babaei)
- LinkedIn: [mohammadmahdi-babaie](https://www.linkedin.com/in/mohammadmahdi-babaie-7b2a4b3a8)
