"""
Script for gathering empirical data using the test files
(bovine_coronavirus.txt and murine_hepatitus.txt)
"""

from pathlib import Path
import time
import matplotlib.pyplot as plt
from alignment import align


def read_sequence(file: Path) -> str:
    """Read sequence from file, removing newlines"""
    return "".join(file.read_text().splitlines())


def baseline_empirical_data():
    """Gather empirical timing data for unrestricted alignment"""
    print("=" * 70)
    print("BASELINE: Unrestricted Alignment Empirical Data")
    print("=" * 70)

    # Load sequences from test files
    test_files = Path("test_files")
    seq1_full = read_sequence(test_files / "bovine_coronavirus.txt")
    seq2_full = read_sequence(test_files / "murine_hepatitus.txt")

    print(f"\nUsing sequences:")
    print(f"  bovine_coronavirus.txt (length: {len(seq1_full)})")
    print(f"  murine_hepatitus.txt (length: {len(seq2_full)})")
    print()

    # Test different sizes as specified in report template
    test_sizes = [500, 1000, 1500, 2000, 2500, 3000]
    results = []

    print(f"{'N':>6} | {'Time (ms)':>12} | {'Score':>8}")
    print("-" * 35)

    for N in test_sizes:
        seq1 = seq1_full[:N]
        seq2 = seq2_full[:N]

        # Time the alignment using perf_counter for higher precision
        start = time.perf_counter()
        score, aseq1, aseq2 = align(seq1, seq2)
        elapsed = (time.perf_counter() - start) * 1000  # Convert to ms

        results.append((N, elapsed, score))
        print(f"{N:>6} | {elapsed:>12.3f} | {score:>8.0f}")

    return results


def core_empirical_data():
    """Gather empirical timing data for banded alignment"""
    print("\n" + "=" * 70)
    print("CORE: Banded Alignment Empirical Data (bandwidth=3)")
    print("=" * 70)

    # Load sequences from test files
    test_files = Path("test_files")
    seq1_full = read_sequence(test_files / "bovine_coronavirus.txt")
    seq2_full = read_sequence(test_files / "murine_hepatitus.txt")

    print(f"\nUsing sequences:")
    print(f"  bovine_coronavirus.txt (length: {len(seq1_full)})")
    print(f"  murine_hepatitus.txt (length: {len(seq2_full)})")
    print()

    # Test different sizes as specified in report template
    test_sizes = [100, 1000, 5000, 10000, 15000, 20000, 25000, 30000]
    results = []

    print(f"{'N':>6} | {'Time (ms)':>12} | {'Score':>8}")
    print("-" * 35)

    for N in test_sizes:
        seq1 = seq1_full[:N]
        seq2 = seq2_full[:N]

        # Time the alignment with banded_width=3 using perf_counter for higher precision
        start = time.perf_counter()
        score, aseq1, aseq2 = align(seq1, seq2, banded_width=3)
        elapsed = (time.perf_counter() - start) * 1000  # Convert to ms

        results.append((N, elapsed, score))
        print(f"{N:>6} | {elapsed:>12.3f} | {score:>8.0f}")

    return results


def plot_complexity_comparison(baseline_results, core_results):
    """Create plots comparing theoretical and empirical complexity"""

    # Extract data
    baseline_N = [r[0] for r in baseline_results]
    baseline_time = [r[1] for r in baseline_results]

    core_N = [r[0] for r in core_results]
    core_time = [r[1] for r in core_results]

    # Create figure with two subplots
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

    # Baseline plot
    ax1.plot(
        baseline_N, baseline_time, "bo-", label="Empirical", linewidth=2, markersize=8
    )

    # Theoretical O(n²) - scale to match data
    if len(baseline_N) > 0 and baseline_time[-1] > 0:
        scale_factor = baseline_time[-1] / (baseline_N[-1] ** 2)
        theoretical_baseline = [scale_factor * n**2 for n in baseline_N]
        ax1.plot(
            baseline_N,
            theoretical_baseline,
            "r--",
            label="Theoretical O(n²)",
            linewidth=2,
        )

    ax1.set_xlabel("Sequence Length (n)", fontsize=12)
    ax1.set_ylabel("Time (ms)", fontsize=12)
    ax1.set_title("Baseline: Unrestricted Alignment", fontsize=14, fontweight="bold")
    ax1.legend(fontsize=10)
    ax1.grid(True, alpha=0.3)

    # Core plot
    ax2.plot(core_N, core_time, "go-", label="Empirical", linewidth=2, markersize=8)

    # Theoretical O(kn) where k=7
    if len(core_N) > 0 and core_time[-1] > 0:
        k = 7  # bandwidth = 2*3 + 1 = 7
        scale_factor = core_time[-1] / (k * core_N[-1])
        theoretical_core = [scale_factor * k * n for n in core_N]
        ax2.plot(
            core_N, theoretical_core, "r--", label="Theoretical O(kn), k=7", linewidth=2
        )

    ax2.set_xlabel("Sequence Length (n)", fontsize=12)
    ax2.set_ylabel("Time (ms)", fontsize=12)
    ax2.set_title(
        "Core: Banded Alignment (bandwidth=3)", fontsize=14, fontweight="bold"
    )
    ax2.legend(fontsize=10)
    ax2.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig("complexity_comparison.png", dpi=300, bbox_inches="tight")
    print("\n✓ Plot saved as 'complexity_comparison.png'")

    # Create speedup comparison plot
    fig, ax = plt.subplots(figsize=(10, 6))

    # Find common N values
    common_N = sorted(set(baseline_N) & set(core_N))
    if len(common_N) > 0:
        baseline_dict = dict(zip(baseline_N, baseline_time))
        core_dict = dict(zip(core_N, core_time))

        speedup = [baseline_dict[n] / core_dict[n] for n in common_N]

        ax.plot(common_N, speedup, "mo-", linewidth=2, markersize=8)
        ax.axhline(y=1, color="r", linestyle="--", label="No speedup", linewidth=1)
        ax.set_xlabel("Sequence Length (n)", fontsize=12)
        ax.set_ylabel("Speedup (Unrestricted / Banded)", fontsize=12)
        ax.set_title(
            "Performance Improvement: Banded vs Unrestricted",
            fontsize=14,
            fontweight="bold",
        )
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=10)

        # Add speedup values as text annotations
        for n, s in zip(common_N, speedup):
            ax.annotate(
                f"{s:.1f}×",
                xy=(n, s),
                xytext=(0, 5),
                textcoords="offset points",
                ha="center",
                fontsize=9,
            )

        plt.tight_layout()
        plt.savefig("speedup_comparison.png", dpi=300, bbox_inches="tight")
        print("✓ Plot saved as 'speedup_comparison.png'")


def print_summary_table(baseline_results, core_results):
    """Print a comparison table for the report"""
    print("\n" + "=" * 70)
    print("SUMMARY TABLE (Copy to Report)")
    print("=" * 70)

    print("\nBaseline - Unrestricted Alignment:")
    print("| N    | time (ms) |")
    print("| ---- | --------- |")
    for n, t, _ in baseline_results:
        print(f"| {n:<4} | {t:>9.2f} |")

    print("\nCore - Banded Alignment:")
    print("| N     | time (ms) |")
    print("| ----- | --------- |")
    for n, t, _ in core_results:
        print(f"| {n:<5} | {t:>9.3f} |")

    # Speedup comparison
    print("\nSpeedup Comparison (for overlapping N values):")
    print("| N    | Unrestricted (ms) | Banded (ms) | Speedup |")
    print("|------|-------------------|-------------|---------|")

    baseline_dict = dict((n, t) for n, t, _ in baseline_results)
    core_dict = dict((n, t) for n, t, _ in core_results)
    common_N = sorted(set(baseline_dict.keys()) & set(core_dict.keys()))

    for n in common_N:
        unrestricted_time = baseline_dict[n]
        banded_time = core_dict[n]
        # Avoid division by zero - if banded is too fast to measure, show minimum speedup
        if banded_time > 0:
            speedup = unrestricted_time / banded_time
            print(
                f"| {n:<4} | {unrestricted_time:>17.3f} | {banded_time:>11.3f} | {speedup:>6.1f}× |"
            )
        else:
            print(
                f"| {n:<4} | {unrestricted_time:>17.3f} | {banded_time:>11.3f} | {'N/A':>7} |"
            )


def main():
    """Run all analyses"""
    print("\n" + "=" * 70)
    print("SEQUENCE ALIGNMENT EMPIRICAL ANALYSIS")
    print("Using: bovine_coronavirus.txt & murine_hepatitus.txt")
    print("=" * 70)

    # Baseline empirical data
    baseline_results = baseline_empirical_data()

    # Core empirical data
    core_results = core_empirical_data()

    # Print summary tables
    print_summary_table(baseline_results, core_results)

    # Generate plots
    print("\n" + "=" * 70)
    print("Generating Plots...")
    print("=" * 70)
    plot_complexity_comparison(baseline_results, core_results)

    print("\n" + "=" * 70)
    print("ANALYSIS COMPLETE!")
    print("=" * 70)
    print("\nGenerated files:")
    print("  - complexity_comparison.png (side-by-side O(n²) vs O(n) plots)")
    print("  - speedup_comparison.png (shows increasing speedup with n)")
    print("\nCopy the summary tables above into your report!")
    print("Include the generated plots in your report as well.")


if __name__ == "__main__":
    main()
