from statistics import mean, stdev
import matplotlib.pyplot as plt


def plot_results(results, mean_coverages):
    """Plot mean accuracy and sample standard deviation across replicates.

    results[(target_coverage, k)] = list of replicate accuracies
    mean_coverages[target_coverage] = mean measured genome coverage (%)

    author: ethan lucsik
    """
    coverages = sorted(mean_coverages)
    k_values = sorted({k for coverage, k in results})

    averages = {key: mean(values) for key, values in results.items()}
    deviations = {key: stdev(values) for key, values in results.items()}

    # Figure 1: 3D relationship between coverage, k and accuracy.
    x, y, z = [], [], []
    for coverage in coverages:
        for k in k_values:
            x.append(mean_coverages[coverage])
            y.append(k)
            z.append(averages[(coverage, k)])

    fig = plt.figure(figsize=(9, 6))
    ax = fig.add_subplot(111, projection="3d")
    surface = ax.plot_trisurf(x, y, z, cmap="viridis", alpha=0.85,
                              vmin=0, vmax=100)
    ax.scatter(x, y, z, s=12)
    ax.set(xlabel="Genome coverage (%)",
           ylabel="K-mer length (bp)",
           zlabel="Mean assembly accuracy (%)",
           zlim=(0, 100), title="Genome assembly accuracy")
    fig.colorbar(surface, ax=ax, shrink=0.6, pad=0.12,
                 label="Mean accuracy (%)")
    fig.tight_layout()
    fig.savefig("assembly_accuracy_3d.png", dpi=200, bbox_inches="tight")

    # Figure 2: two subplots, with error bars of +/- one sample SD.
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 7))
    colors = plt.get_cmap("tab20").colors

    for i, coverage in enumerate(coverages):
        y = [averages[(coverage, k)] for k in k_values]
        error = [deviations[(coverage, k)] for k in k_values]
        ax1.errorbar(k_values, y, yerr=error, marker="o", capsize=3,
                     label=f"{mean_coverages[coverage]:.1f}%",
                     color=colors[i % len(colors)])

    ax1.set(xlabel="K-mer length (bp)",
            title="K-mer length vs. accuracy", xticks=k_values)
    ax1.legend(title="Mean coverage", loc="upper center",
               bbox_to_anchor=(0.5, -0.16), ncol=4, fontsize=8)
    ax1.tick_params(axis="x", labelsize=8)

    x = [mean_coverages[coverage] for coverage in coverages]
    for i, k in enumerate(k_values):
        y = [averages[(coverage, k)] for coverage in coverages]
        error = [deviations[(coverage, k)] for coverage in coverages]
        ax2.errorbar(x, y, yerr=error, marker="o", capsize=3,
                     label=f"k = {k}", color=colors[i % len(colors)])

    ax2.set(xlabel="Genome coverage (%)", title="Coverage vs. accuracy")
    ax2.legend(title="K-mer length", loc="upper center",
               bbox_to_anchor=(0.5, -0.16), ncol=4, fontsize=8)
    for axis in (ax1, ax2):
        axis.set(ylabel="Assembly accuracy (%)")
        axis.grid(alpha=0.3)
        axis.axhline(100, color="gray", linewidth=0.8, linestyle=":")

    fig.suptitle("Mean assembly accuracy +/- 1 SD across replicates")
    fig.tight_layout()
    fig.savefig("assembly_accuracy_2d.png", dpi=200, bbox_inches="tight")
    plt.show()
