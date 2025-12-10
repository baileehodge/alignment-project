# Project Report - Alignment

## Baseline

### Design Experience

Anna Egbert and I had a great discussion about the basics of the edit distance algorithm. I needed a refresher on the details of the process, so she gave me a great refresher on the algorithm, its' steps, and the reasons for its' steps. We referred to the Alignment homework assignment as an example to walk through together.

### Theoretical Analysis - Unrestricted Alignment

*All analyses assume that m and n are comparable, that basic arithmetic operations take constant time, and that the bandwidth, k, is more narrow than the full width of the matrix.*


#### Time

Steps:
- Create n by m matrix: O(nm)
- Initialize 1st row and column: O(n+m)
- Fill DP matrix with values: O(mn)
- Traceback to find shortest edit steps: O(m+n)  

Time complexity: **O(mn)**  
Annotated code:
```
def _align_unrestricted(seq1, seq2, match_award, indel_penalty, sub_penalty, gap):
    n = len(seq1)
    m = len(seq2)

    # CREATE N BY M MATRIX -- O(nm) TIME
    dp = [[0] * (n + 1) for _ in range(m + 1)]

    # INIT 1ST ROW/COL -- O(n+m) TIME
    for j in range(1, n + 1):
        dp[0][j] = dp[0][j - 1] + indel_penalty
    for i in range(1, m + 1):
        dp[i][0] = dp[i - 1][0] + indel_penalty

    # FILL MATRIX -- O(nm) TIME
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if seq2[i - 1] == seq1[j - 1]:
                diag_cost = dp[i - 1][j - 1] + match_award
            else:
                diag_cost = dp[i - 1][j - 1] + sub_penalty
            up_cost = dp[i - 1][j] + indel_penalty
            left_cost = dp[i][j - 1] + indel_penalty

            if diag_cost <= up_cost and diag_cost <= left_cost:
                dp[i][j] = diag_cost
            elif up_cost <= left_cost:
                dp[i][j] = up_cost
            else:
                dp[i][j] = left_cost

    align1, align2 = [], []
    i, j = m, n

    # TRACEBACK -- O(m+n) TIME
    while i > 0 or j > 0:
        if i == 0:
            align1.append(seq1[j - 1])
            align2.append(gap)
            j -= 1
        elif j == 0:
            align1.append(gap)
            align2.append(seq2[i - 1])
            i -= 1
        else:
            current = dp[i][j]

            if seq2[i - 1] == seq1[j - 1]:
                diag_cost = dp[i - 1][j - 1] + match_award
            else:
                diag_cost = dp[i - 1][j - 1] + sub_penalty
            up_cost = dp[i - 1][j] + indel_penalty
            left_cost = dp[i][j - 1] + indel_penalty

            if current == diag_cost:
                align1.append(seq1[j - 1])
                align2.append(seq2[i - 1])
                i -= 1
                j -= 1
            elif current == up_cost:
                align1.append(gap)
                align2.append(seq2[i - 1])
                i -= 1
            else:
                align1.append(seq1[j - 1])
                align2.append(gap)
                j -= 1
    return dp[m][n], "".join(reversed(align1)), "".join(reversed(align2))
```

#### Space
Structures:
- Nominal variables: O(1)
- DP matrix of n by m: O(nm)
- Two alignment strings: O(m+n) in worst case  

Space complexity: **O(nm)**  
Annotated code:  
```
def _align_unrestricted(seq1, seq2, match_award, indel_penalty, sub_penalty, gap):
    # NOMINAL VARIABLES -- O(1)
    n = len(seq1)
    m = len(seq2)

    # DP MATRIX OF SIZE N BY M -- O(nm) SPACE
    dp = [[0] * (n + 1) for _ in range(m + 1)]

    for j in range(1, n + 1):
        dp[0][j] = dp[0][j - 1] + indel_penalty
    for i in range(1, m + 1):
        dp[i][0] = dp[i - 1][0] + indel_penalty

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if seq2[i - 1] == seq1[j - 1]:
                diag_cost = dp[i - 1][j - 1] + match_award
            else:
                diag_cost = dp[i - 1][j - 1] + sub_penalty
            up_cost = dp[i - 1][j] + indel_penalty
            left_cost = dp[i][j - 1] + indel_penalty

            if diag_cost <= up_cost and diag_cost <= left_cost:
                dp[i][j] = diag_cost
            elif up_cost <= left_cost:
                dp[i][j] = up_cost
            else:
                dp[i][j] = left_cost

    # ALIGNMENT STRINGS -- O(n+m) WORST CASE
    align1, align2 = [], []

    # NOMINAL VARIABLES -- O(1)
    i, j = m, n

    while i > 0 or j > 0:
        if i == 0:
            align1.append(seq1[j - 1])
            align2.append(gap)
            j -= 1
        elif j == 0:
            align1.append(gap)
            align2.append(seq2[i - 1])
            i -= 1
        else:
            current = dp[i][j]

            if seq2[i - 1] == seq1[j - 1]:
                diag_cost = dp[i - 1][j - 1] + match_award
            else:
                diag_cost = dp[i - 1][j - 1] + sub_penalty
            up_cost = dp[i - 1][j] + indel_penalty
            left_cost = dp[i][j - 1] + indel_penalty

            if current == diag_cost:
                align1.append(seq1[j - 1])
                align2.append(seq2[i - 1])
                i -= 1
                j -= 1
            elif current == up_cost:
                align1.append(gap)
                align2.append(seq2[i - 1])
                i -= 1
            else:
                align1.append(seq1[j - 1])
                align2.append(gap)
                j -= 1
    return dp[m][n], "".join(reversed(align1)), "".join(reversed(align2))
```

### Empirical Data - Unrestricted Alignment


Baseline - Unrestricted Alignment:

| N    | time (ms) |
| ---- | --------- |
| 500  |     90.98 |
| 1000 |    367.54 |
| 1500 |    876.09 |
| 2000 |   1598.67 |
| 2500 |   2544.33 |
| 3000 |   3717.50 |

### Comparison of Theoretical and Empirical Results - Unrestricted Alignment

- Theoretical order of growth: O(mn) or O(n^2), assuming m and n are comparable.
- Empirical order of growth (if different from theoretical): approx. O(n^2)

![baseline_comparison.png](baseline_comparison.png)

Analysis: The empirical results closely follow the theoretical O(n²) curve. The slight variations could be caused by:

- Python interpreter overhead (constant factors)  
- Memory allocation and garbage collection  
- Cache effects for larger sequences  
- String operations during traceback  

The empirical data forms a quadratic curve, which matches our (scaled) theoretical prediction.


## Core

### Design Experience

Anna Egbert and I discussed how banded alignment restricts the search space to a diagonal band around the main diagonal. Key insights:

### Theoretical Analysis - Banded Alignment  

*All analyses assume that m and n are comparable, that basic arithmetic operations take constant time, and that the bandwidth, k, is more narrow than the full width of the matrix.*

#### Time
Steps:
- Initialize banded DP matrix -- O(km)  
- Inititalize 0 base cases -- O(k)  
- Fill DP matrix -- O(km)  
- Traceback to find least edit distance -- O(m+n)    

Time complexity: **O(kn)**  
Annotated code:  
```
def _align_banded(
    seq1, seq2, match_award, indel_penalty, sub_penalty, banded_width, gap
):
    n = len(seq1)
    m = len(seq2)
    k = 2 * banded_width + 1

    # INITIALIZE SMALL DP MATRIX -- O(km) TIME
    dp = [[float("inf")] * k for _ in range(m + 1)]

    def j_to_offset(i, j):
        return j - (i - banded_width)

    def in_band(i, j):
        return i - banded_width <= j <= i + banded_width

    # INIT BASE CASES -- O(k) TIME
    dp[0][banded_width] = 0
    for j in range(1, min(n + 1, banded_width + 1)):
        offset = j_to_offset(0, j)
        if 0 <= offset < k:
            dp[0][offset] = dp[0][offset - 1] + indel_penalty
    for i in range(1, min(m + 1, banded_width + 1)):
        offset = j_to_offset(i, 0)
        if 0 <= offset < k:
            dp[i][offset] = dp[i - 1][offset + 1] + indel_penalty

    # FILL DP MATRIX -- O(km) TIME
    for i in range(1, m + 1):
        j_start = max(1, i - banded_width)
        j_end = min(n, i + banded_width)

        for j in range(j_start, j_end + 1):
            offset = j_to_offset(i, j)

            if offset < 0 or offset >= k:
                continue

            if seq2[i - 1] == seq1[j - 1]:
                diag_cost = match_award
            else:
                diag_cost = sub_penalty

            diag_offset = j_to_offset(i - 1, j - 1)
            if 0 <= diag_offset < k:
                diag = dp[i - 1][diag_offset] + diag_cost
            else:
                diag = float("inf")

            up_offset = j_to_offset(i - 1, j)
            if 0 <= up_offset < k:
                up = dp[i - 1][up_offset] + indel_penalty
            else:
                up = float("inf")

            left_offset = j_to_offset(i, j - 1)
            if 0 <= left_offset < k:
                left = dp[i][left_offset] + indel_penalty
            else:
                left = float("inf")

            if diag <= up and diag <= left:
                dp[i][offset] = diag
            elif up <= left:
                dp[i][offset] = up
            else:
                dp[i][offset] = left

    final_offset = j_to_offset(m, n)
    if final_offset < 0 or final_offset >= k or dp[m][final_offset] == float("inf"):
        return float("inf"), None, None

    align1, align2 = [], []
    i, j = m, n


    # TRACEBACK -- O(m+n) TIME
    while i > 0 or j > 0:
        if i == 0:
            align1.append(seq1[j - 1])
            align2.append(gap)
            j -= 1
        elif j == 0:
            align1.append(gap)
            align2.append(seq2[i - 1])
            i -= 1
        elif not in_band(i, j):
            break
        else:
            offset = j_to_offset(i, j)
            current = dp[i][offset]

            if seq2[i - 1] == seq1[j - 1]:
                diag_cost = match_award
            else:
                diag_cost = sub_penalty

            diag_offset = j_to_offset(i - 1, j - 1)
            diag_val = (
                dp[i - 1][diag_offset] + diag_cost
                if 0 <= diag_offset < k
                else float("inf")
            )

            left_offset = j_to_offset(i, j - 1)
            left_val = (
                dp[i][left_offset] + indel_penalty
                if 0 <= left_offset < k
                else float("inf")
            )

            up_offset = j_to_offset(i - 1, j)
            up_val = (
                dp[i - 1][up_offset] + indel_penalty
                if 0 <= up_offset < k
                else float("inf")
            )

            if current == diag_val:
                align1.append(seq1[j - 1])
                align2.append(seq2[i - 1])
                i -= 1
                j -= 1
            elif current == up_val:
                align1.append(gap)
                align2.append(seq2[i - 1])
                i -= 1
            else:
                align1.append(seq1[j - 1])
                align2.append(gap)
                j -= 1
    return dp[m][final_offset], "".join(reversed(align1)), "".join(reversed(align2))
```

#### Space  
Structures:
- Initialize banded matrix -- O(km)
- Store alignment strings -- O(m+n)  

Space complexity: **O(kn)**  
Annotated code:  
```
def _align_banded(
    seq1, seq2, match_award, indel_penalty, sub_penalty, banded_width, gap
):
    # NOMINAL VARIABLES O(1)
    n = len(seq1)
    m = len(seq2)
    k = 2 * banded_width + 1

    # INIT BANDED DP MATRIX -- O(km) SPACE
    dp = [[float("inf")] * k for _ in range(m + 1)]

    def j_to_offset(i, j):
        return j - (i - banded_width)

    def in_band(i, j):
        return i - banded_width <= j <= i + banded_width

    dp[0][banded_width] = 0

    for j in range(1, min(n + 1, banded_width + 1)):
        offset = j_to_offset(0, j)
        if 0 <= offset < k:
            dp[0][offset] = dp[0][offset - 1] + indel_penalty
    for i in range(1, min(m + 1, banded_width + 1)):
        offset = j_to_offset(i, 0)
        if 0 <= offset < k:
            dp[i][offset] = dp[i - 1][offset + 1] + indel_penalty

    for i in range(1, m + 1):
        j_start = max(1, i - banded_width)
        j_end = min(n, i + banded_width)

        for j in range(j_start, j_end + 1):
            offset = j_to_offset(i, j)

            if offset < 0 or offset >= k:
                continue

            if seq2[i - 1] == seq1[j - 1]:
                diag_cost = match_award
            else:
                diag_cost = sub_penalty

            diag_offset = j_to_offset(i - 1, j - 1)
            if 0 <= diag_offset < k:
                diag = dp[i - 1][diag_offset] + diag_cost
            else:
                diag = float("inf")

            up_offset = j_to_offset(i - 1, j)
            if 0 <= up_offset < k:
                up = dp[i - 1][up_offset] + indel_penalty
            else:
                up = float("inf")

            left_offset = j_to_offset(i, j - 1)
            if 0 <= left_offset < k:
                left = dp[i][left_offset] + indel_penalty
            else:
                left = float("inf")

            if diag <= up and diag <= left:
                dp[i][offset] = diag
            elif up <= left:
                dp[i][offset] = up
            else:
                dp[i][offset] = left

    final_offset = j_to_offset(m, n)
    if final_offset < 0 or final_offset >= k or dp[m][final_offset] == float("inf"):
        return float("inf"), None, None

    # STORE ALIGNMENT STRINGS -- O(m+n) SPACE
    align1, align2 = [], []
    i, j = m, n

    while i > 0 or j > 0:
        if i == 0:
            align1.append(seq1[j - 1])
            align2.append(gap)
            j -= 1
        elif j == 0:
            align1.append(gap)
            align2.append(seq2[i - 1])
            i -= 1
        elif not in_band(i, j):
            break
        else:
            offset = j_to_offset(i, j)
            current = dp[i][offset]

            if seq2[i - 1] == seq1[j - 1]:
                diag_cost = match_award
            else:
                diag_cost = sub_penalty

            diag_offset = j_to_offset(i - 1, j - 1)
            diag_val = (
                dp[i - 1][diag_offset] + diag_cost
                if 0 <= diag_offset < k
                else float("inf")
            )

            left_offset = j_to_offset(i, j - 1)
            left_val = (
                dp[i][left_offset] + indel_penalty
                if 0 <= left_offset < k
                else float("inf")
            )

            up_offset = j_to_offset(i - 1, j)
            up_val = (
                dp[i - 1][up_offset] + indel_penalty
                if 0 <= up_offset < k
                else float("inf")
            )

            if current == diag_val:
                align1.append(seq1[j - 1])
                align2.append(seq2[i - 1])
                i -= 1
                j -= 1
            elif current == up_val:
                align1.append(gap)
                align2.append(seq2[i - 1])
                i -= 1
            else:
                align1.append(seq1[j - 1])
                align2.append(gap)
                j -= 1
    return dp[m][final_offset], "".join(reversed(align1)), "".join(reversed(align2))
```

### Empirical Data - Banded Alignment

| N     | time (ms) |
| ----- | --------- |
| 100   |     0.758 |
| 1000  |     8.125 |
| 5000  |    56.826 |
| 10000 |    93.884 |
| 15000 |   141.176 |
| 20000 |   189.053 |
| 25000 |   246.488 |
| 30000 |   287.078 |

### Comparison of Theoretical and Empirical Results - Banded Alignment

- Theoretical order of growth: O(kn) or O(n), assuming k in constant
- Empirical order of growth (if different from theoretical): approx. O(n)

![core_comparison.png](core_comparison.png)

The empirical results show a linear relationship between sequence length and runtime, confirming the O(kn) = O(n) theoretical analysis. Again, variations could be caused by:

- Python interpreter overhead (constant factors)  
- Memory allocation and garbage collection  
- Cache effects for larger sequences  
- String operations during traceback  

### Relative Performance Of Unrestricted Alignment versus Banded Alignment

The banded algorithm is dramatically faster than unrestricted for large sequences because it only computes some of the cells in the DP matrix (7 per row instead of n per row). As inputs double, time for the banded algorithm doubles, while time for the original algorithm would quadruple (approximately). The trade off is that the full-table algorithm is guaranteed to find the shortest path to alignment because it checks all candidates; the banded algorithm only checks the most likely candidates.

## Project Review

## Project Review

**Discussion Partner:** Anna Egbert  
**Date:** 11/1/25  
**Tiers Discussed:** Baseline and Core

**Reflection:** The project review was valuable for validating my work and seeing alternative approaches. Her use of a dictionary instead of an array (like I did) for the DP structure was a great choice. Discussing the same problem with someone who solved it differently revealed insights I wouldn't have discovered alone. It reinforced my newfound opinion that comparing implementations and discussing design decisions with peers is one of the fastest ways to improve code quality.