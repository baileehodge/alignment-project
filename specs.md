Project Alignment
Overview
In this project, you will implement dynamic programming algorithms for computing the minimal cost of aligning DNA sequences and for extracting optimal alignments.

To start this project, download this zip: project-alignment.zipDownload project-alignment.zip

General Grading Requirements
See General Project Instructions for how this project will be graded.

See also Project Example Page for an example project.

[ ] Completed a Project Review (-5 if missing)
[ ] Compare your code and results with a classmate
[ ] Good Code Presentation (-5 if missing)
[ ] Good variable/function names,
[ ] Good whitespace
[ ] Consistent style etc.
[ ] Good Code Structure (-5 if missing)
[ ] No deep nesting
[ ] No excessively long functions
[ ] No inappropriately duplicated code etc.
[ ] Good Report Presentation (-5 if missing)
[ ] No poor whitespace
[ ] Correct grammar
[ ] Correct spelling/typos
[ ] All plots/images labeled appropriately (axes, title) etc.
For more details about design experiences and project reviews, please reference the General Project Instructions.

Baseline
Requirements
You must complete all the following requirements to receive baseline credit:

[ ] Design experience
[ ] State your discussion partner
[ ] Provide a brief summary of your conversation
[ ] Implement the Unrestricted Alignment algorithm
[ ] Pass baseline tests
[ ] Complete an analysis of Unrestricted Alignment
[ ] Theoretical time of Unrestricted Alignment
[ ] Include annotated code in report
[ ] Annotate all non-trivial parts of your code
[ ] Provide explanation of time complexity
[ ] State all assumptions clearly
[ ] Bold final time complexity
[ ] Theoretical space of Unrestricted Alignment
[ ] Include annotated code in report
[ ] Annotate all non-trivial parts of your code
[ ] Provide explanation of space complexity
[ ] State all assumptions clearly
[ ] Bold final space complexity
[ ] Empirical data of Unrestricted Alignment
[ ] Fill in empirical runtimes table
[ ] Comparison of Theoretical and Empirical Results of Unrestricted Alignment
[ ] Provide plot comparing theoretical time complexity to observed runtimes
[ ] If theoretical and empirical results match:
[ ] Simply state this
[ ] If they do not match:
[ ] Provide a plot showing a theoretical time complexity that more closely follows the observed runtimes
[ ] Provide a brief discussion explaining what sections of your code might account for the difference.
Design
Before implementing the baseline requirements, design your strategy.

Consider the following questions:

Do I understand how the unbanded alignment algorithm works?
Can I do it by hand?
Can I explain it to another person?
What will my implementation of the algorithm look like?
What data structures will I select? What are the pros/cons of the data structures?
What functions might be useful?
Have I considered the implications of my unrestricted algorithm implementation for the banded algorithm in the core tier?
Baseline Guidance
Implement the basic edit-distance algorithm as discussed in the book and class with an unrestricted alignment (unrestricted in the number of inserts/deletes that can occur consecutively).

You will compute the optimal alignment score and the character-by-character alignment of the sequences.

Use the parameters (indel_penalty, sub_penalty, match_award) for your cost values.

Substitutions, which are single character mismatches, are penalized sub_penalty unit(s)
Insertions/Deletions ("indels"), which create gaps, are penalized indel_penalty unit(s)
Matches are rewarded match_award unit(s)
The default values are the Needleman/Wunsch cost values where

Substitutions have a penalty of 1
Indels have a penalty of 5
Matches have a reward of 3
The Needleman/Wunsch cost values are optimized to create alignment sequences that reflect what is most likely to occur in DNA sequences. A substitution is much more likely than an insertion or deletion, so there is a much smaller penalty for a substitution.

Your unrestricted algorithm must run in at most O(nm) time and space, where n and m are the lengths of the two sequences.

Note that if you are failing the test_large_dna_alignment in the baseline tests, you may have a performance issue. If it times out, you probably didn't keep the space and time complexity of your algorithm within the requirements.

Note: For full credit on core, you must make an effort to avoid duplicating significant logic between the unrestricted and banded algorithms. You may consider designing your unrestricted algorithm with this in mind.

Test File Inputs
You are using dynamic programming to align multiple DNA sequences (taxa), two at a time. In light of the SARS outbreak a few years ago, we have chosen to use the SARS virus as one of our DNA sequences. SARS is a coronavirus, and we have also provided the genomes for several other coronaviruses.

The test files are real gene sequences.

Provided Framework
You can manually run your algorithm using main.py:

python main.py ATCTGG ATGGG
Score: -6
ATCTGG
AT-GGG
Tie Breaking
In case there is more than one optimal alignment, break ties with the following preference order: diagonal, left, top (put sequence 1 on the left of the matrix and sequence 2 on the top of the matrix).

Gathering Empirical Data
You are required to gather empirical data for your report. You may choose how you do this.

You may also find the following code helpful.

from pathlib import Path
import time

def read_sequence(file: Path) -> str:
return ''.join(file.read_text().splitlines())

align_times = {}
for N in [500, 1000, 1500, 2000, 2500, 3000]:
seq1 = read_sequence(Path('test_files/bovine_coronavirus.txt'))[:N]
seq2 = read_sequence(Path('test_files/murine_hepatitus.txt'))[:N]
start = time.time()
score, aseq1, aseq2 = align(seq1, seq2)
end = time.time()
align_times[N] = end - start
print(N)
print(align_times)
You might also consider modifying the helper scripts from prior projects.

Baseline Partial Credit
You can receive partial credit if you complete all the following:

Implement the Unrestricted Alignment algorithm as described in these instructions
Pass all baseline tests
Empirical Data for Unrestricted Alignment
Core
Requirements
You must complete all the following requirements to receive core credit:

[ ] Design experience
[ ] State your discussion partner
[ ] Provide a brief summary of your conversation
[ ] Implement the Banded Alignment Algorithm
[ ] Make an effort to avoids significant duplication between unrestricted and banded algorithms
[ ] Pass all core tests
[ ] Complete an analysis of the Banded Alignment
[ ] Theoretical time of the Banded Alignment
[ ] Include annotated code in report
[ ] Annotate all non-trivial parts of your code
[ ] Provide explanation of time complexity
[ ] State all assumptions clearly
[ ] Bold final time complexity
[ ] Theoretical space of the Banded Alignment
[ ] Include annotated code in report
[ ] Annotate all non-trivial parts of your code
[ ] Provide explanation of space complexity
[ ] State all assumptions clearly
[ ] Bold final space complexity
[ ] Empirical data of the Banded Alignment
[ ] Fill in empirical runtimes table
[ ] Comparison of Theoretical and Empirical Results of the Banded Alignment
[ ] Provide plot comparing theoretical time complexity to observed runtimes
[ ] If theoretical and empirical results match:
[ ] Simply state this
[ ] If they do not match:
[ ] Provide a plot showing a theoretical time complexity that more closely follows the observed runtimes
[ ] Provide a brief discussion explaining what sections of your code might account for the difference.
[ ] Briefly remark on the relative performance between the two algorithms.
Design
Before implementing the core requirements, design your strategy.

Consider the following questions:

Do I understand how the alignment banded algorithm works?
Can I do it by hand?
Can I explain it to another person?
What will my implementation of the algorithm look like?
What data structures will I select? What are the pros/cons of the data structures?
What functions might be useful?
Core Guidance
Implement the same algorithm as above, except you will do a banded alignment of the sequences. A banded alignment means that you will only consider alignments in which the ith character from sequence A and the ith character from sequence B are within some distance d of one another (represented by the parameter banded_width in the code). Restricting ourselves to such alignments means that we will only compute scores for a band around the diagonal of the scoring matrix, with bandwidth 2d+1. For this project, set d=3, so that your bandwidth k is 7 (see image below). Call this the "banded algorithm." While optimal in its limited space, it will not always give the overall optimal alignment.

Your banded algorithm must run in at most O(kn) time and O(kn) space, where k is the bandwidth and n is the length of the shorter sequence. (DON’T store your kn values inside an nm matrix)!

Note that for banded alignments, sequences with significant length discrepancies cannot be aligned. In such cases, return math.inf, None, None from align.

Note that if you are failing the test_massive_dna_alignment_banded in the core tests, you may have a performance issue. If it times out, you probably didn't keep the space and time complexity of your algorithm within the requirements.
