def align(
    seq1: str,
    seq2: str,
    match_award=-3,
    indel_penalty=5,
    sub_penalty=1,
    banded_width=-1,
    gap_open_penalty=0,
    gap="-",
) -> tuple[float, str | None, str | None]:
    """
    Align seq1 against seq2 using Needleman-Wunsch
    Put seq1 on left (j) and seq2 on top (i)
    => matrix[i][j]
    :param seq1: the first sequence to align; should be on the "left" of the matrix
    :param seq2: the second sequence to align; should be on the "top" of the matrix
    :param match_award: how many points to award a match
    :param indel_penalty: how many points to award a gap in either sequence
    :param sub_penalty: how many points to award a substitution
    :param banded_width: banded_width * 2 + 1 is the width of the banded alignment; -1 indicates full alignment
    :param gap_open_penalty: how much it costs to open a gap. If 0, there is no gap_open penalty
    :param gap: the character to use to represent gaps in the alignment strings
    """

    n = len(seq1)
    m = len(seq2)

    if m == 0 and n == 0:
        return 0, "", ""
    if m == 0:
        return indel_penalty * n, seq1, gap * n
    if n == 0:
        return indel_penalty * m, gap * m, seq2

    if banded_width != -1:
        if abs(m - n) > banded_width:
            return float("inf"), None, None


    if banded_width == -1:
        return _align_unrestricted(
            seq1, seq2, match_award, indel_penalty, sub_penalty, gap
        )
    else:
        return _align_banded(
            seq1, seq2, match_award, indel_penalty, sub_penalty, banded_width, gap
        )


def _align_unrestricted(seq1, seq2, match_award, indel_penalty, sub_penalty, gap):
    n = len(seq1)
    m = len(seq2)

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


def _align_banded(
    seq1, seq2, match_award, indel_penalty, sub_penalty, banded_width, gap
):
    n = len(seq1)
    m = len(seq2)
    k = 2 * banded_width + 1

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