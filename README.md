# Matrix Determinant via Laplace Expansion

![Python](https://img.shields.io/badge/Python-3.x-3776AB?style=flat-square&logo=python&logoColor=white)
![Java](https://img.shields.io/badge/Java-17%2B-ED8B00?style=flat-square&logo=openjdk&logoColor=white)
![Time Complexity](https://img.shields.io/badge/Time_Complexity-%CE%98(n!)-B91C1C?style=flat-square)
![Space Complexity](https://img.shields.io/badge/Space_Complexity-%CE%98(n%C2%B3)-1D4ED8?style=flat-square)
![Status](https://img.shields.io/badge/Status-Verified-15803D?style=flat-square)

---

## Abstract

This repository provides clean, recursive implementations of the **Laplace (cofactor) expansion** algorithm for computing the determinant of an $n \times n$ matrix in both **Python** and **Java**, accompanied by a rigorous asymptotic complexity analysis. Beyond demonstrating recursive decomposition and input validation, the documentation derives tight time and space bounds from the exact recurrence relation and contrasts factorial scaling against polynomial-time factorization methods.

---

## Repository Architecture

```text
laplace-determinant/
├── java/
│   └── Determinant.java     # Recursive Laplace expansion, test suite, and benchmark (Java)
├── python/
│   └── determinant.py       # Recursive Laplace expansion, test suite, and benchmark (Python)
├── .gitignore               # Excludes compiled bytecode and local editor metadata
└── README.md                # Mathematical derivation, complexity proofs, and execution guide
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

At each recursive call of order $n \ge 3$, the algorithm iterates across all $n$ columns of the first row. In each iteration, it constructs an $(n-1) \times (n-1)$ submatrix in $c(n-1)^2$ operations and invokes a recursive call of size $n - 1$.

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

### 2. Space Complexity: $\Theta(n^3)$

- **Call Stack Depth:** At most $n - 2$ active frames (from order $n$ down to the $2 \times 2$ base case).
- **Active Submatrix Memory:** Only one branch of the recursion tree is active at any instant. Along a root-to-leaf path, the stack holds submatrices of dimensions $(n-1)^2, (n-2)^2, \dots, 2^2$.

Summing the auxiliary memory along the deepest execution path:

$$S(n) = O(n) + \sum_{k=2}^{n-1} k^2 = O(n) + \left(\frac{(n - 1)n(2n - 1)}{6} - 1\right) = \Theta(n^3)$$

> **Optimization Trade-Off:** Replacing explicit submatrix allocation with a boolean column-mask array (`usedCols[]`) reduces auxiliary space to $\Theta(n)$ (recursion stack plus mask), while worst-case time complexity remains $\Theta(n!)$.

---

### 3. Practical Scaling Comparison

Laplace expansion is suitable for theoretical study and small matrices ($n \le 10$). For production numerical computing, **LU Decomposition** or **Gaussian Elimination** computes determinants in $O(n^3)$ time.

| Matrix Size ($n$) | Laplace Expansion ($n!$) | Gaussian Elimination ($\approx \frac{2}{3}n^3$) | Practical Feasibility (Laplace) |
| :---: | :---: | :---: | :--- |
| $3$ | $6$ | $18$ | Instantaneous |
| $5$ | $120$ | $83$ | Instantaneous |
| $8$ | $40,320$ | $341$ | Milliseconds |
| $10$ | $3,628,800$ | $667$ | Sub-second to seconds |
| $12$ | $479,001,600$ | $1,152$ | Minutes |
| $15$ | $1.31 \times 10^{12}$ | $2,250$ | Impractical (hours to days) |
| $20$ | $2.43 \times 10^{18}$ | $5,333$ | Computationally infeasible |

---

## Implementation Highlights & Edge-Case Handling

Both implementations follow identical structural logic for direct cross-language comparison:

- **Upfront Input Validation:** `validate_matrix` / `validateMatrix` runs once at the public entry point before recursion begins, preventing redundant $O(n)$ validation overhead inside recursive calls.
- **Defensive Error Handling:** Rejects empty matrices, `null` inputs (Java), non-square dimensions ($m \times n$ where $m \neq n$), and jagged arrays with inconsistent row lengths.
- **Explicit Base Cases:** Terminates at $n = 1$ and $n = 2$ to avoid unnecessary submatrix allocation at the leaves.

---

## Verification Suite

Both scripts execute an automated verification suite covering standard, singular, and invalid inputs:

| Test Case | Matrix Dimension | Expected Result | Validation Objective |
| :--- | :---: | :---: | :--- |
| Single Element | $1 \times 1$ | `7` | Base case $n = 1$ |
| Standard $2 \times 2$ | $2 \times 2$ | `14` | Base case $n = 2$ |
| General $3 \times 3$ | $3 \times 3$ | `-306` | Negative determinant and sign alternation |
| General $4 \times 4$ | $4 \times 4$ | `24` | Multi-level recursive cofactor expansion |
| Singular Matrix | $3 \times 3$ | `0` | Linearly dependent rows |
| Empty / Non-Square / Jagged | Invalid | Exception | Boundary and input validation |

---

## Execution & Reproducibility

### Prerequisites

- **Python:** Version 3.8 or higher
- **Java:** JDK 17 or higher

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

Both commands execute the correctness verification suite followed by an empirical runtime benchmark showing factorial growth as $n$ increases.

---

## Author

**Mohammadmahdi Babaei**
- GitHub: [@Mohammadmahdi-babaei](https://github.com/Mohammadmahdi-babaei)
- LinkedIn: [mohammadmahdi-babaie](https://www.linkedin.com/in/mohammadmahdi-babaie-7b2a4b3a8)
