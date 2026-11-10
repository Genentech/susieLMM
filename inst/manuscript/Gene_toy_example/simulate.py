#!/usr/bin/env python3
"""A 30-gene linear Gaussian SEM: independent noise becomes correlated expression."""

import argparse
import csv
import json
import os
from pathlib import Path
import tempfile

os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="gene-network-mpl-"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch
import numpy as np
from scipy.linalg import solve_triangular


GENES = [f"G{i:02d}" for i in range(1, 31)]
COLORS = ["#348C95", "#D69A37", "#9273AC"]


def make_network():
    """B[target, source]; strictly lower triangular, hence a DAG."""
    b = np.zeros((30, 30))
    for start in (0, 10, 20):
        for branch in range(3):
            mid = start + 1 + branch
            sign = -1 if start == 20 and branch == 2 else 1
            b[mid, start] = sign * 0.9
            for leaf in (start + 4 + 2 * branch, start + 5 + 2 * branch):
                b[leaf, mid] = 0.85
        # Two coherent feed-forward paths in each module.
        b[start + 4, start] = 0.25
        b[start + 6, start] = 0.25
    b[10, 0] = 0.25
    b[20, 10] = -0.25
    # Larger intrinsic variation at the three upstream regulators.
    d = np.full(30, 0.35)
    d[[0, 10, 20]] = 1.0
    return b, d


def implied_covariance(b, innovation_variance):
    transfer = solve_triangular(np.eye(len(b)) - b, np.eye(len(b)), lower=True)
    return transfer, (transfer * innovation_variance) @ transfer.T


def correlation(cov):
    sd = np.sqrt(np.diag(cov))
    return cov / np.outer(sd, sd)


def verify(b, d, transfer, sigma, innovations, cells):
    """Check algebra, orientation, path propagation, and positive definiteness."""
    assert np.allclose(b, np.tril(b, -1))
    m = np.eye(30) - b
    np.testing.assert_allclose(m @ sigma @ m.T, np.diag(d), atol=1e-12)
    np.testing.assert_allclose(sigma, sigma.T, atol=1e-12)
    assert np.linalg.eigvalsh(sigma).min() > 0
    recursive = np.zeros_like(cells)
    for target in range(30):
        recursive[:, target] = innovations[:, target] + recursive @ b[target]
    np.testing.assert_allclose(cells, recursive, atol=1e-12)
    _, disconnected = implied_covariance(np.zeros_like(b), d)
    np.testing.assert_allclose(disconnected, np.diag(d), atol=1e-12)
    # Hand-calculated two-gene cases check activation and inhibition signs.
    for weight in (-0.7, 0.7):
        _, small = implied_covariance(np.array([[0, 0], [weight, 0]]), np.array([2., 3.]))
        np.testing.assert_allclose(small, [[2, 2 * weight], [2 * weight, 3 + 2 * weight**2]])
    # G05 and G06 covary through shared ancestors without a direct edge.
    assert b[4, 5] == b[5, 4] == 0 and sigma[4, 5] > 0
    assert sigma[21, 23] < 0


def draw_network(ax, b):
    positions = {}
    for module, start in enumerate((0, 10, 20)):
        x = module * 3.5
        positions[start] = (x + 1.3, 3.0)
        for branch in range(3):
            positions[start + 1 + branch] = (x + 0.25 + branch * 1.05, 1.9)
            positions[start + 4 + 2 * branch] = (x + branch * 1.05, 0.6)
            positions[start + 5 + 2 * branch] = (x + 0.5 + branch * 1.05, 0.0)
        ax.text(x + 1.3, 3.7, f"Module {module + 1}", ha="center", color=COLORS[module], weight="bold")
    for target, source in zip(*np.nonzero(b)):
        positive = b[target, source] > 0
        bridge = target // 10 != source // 10
        arrow = FancyArrowPatch(
            positions[source], positions[target],
            arrowstyle="-|>" if positive else "-[", mutation_scale=8,
            shrinkA=11, shrinkB=12,
            connectionstyle="arc3,rad=-0.2" if bridge else "arc3,rad=0.03",
            linewidth=0.8 + abs(b[target, source]),
            color="#347C91" if positive else "#BD594C", alpha=0.8, zorder=1,
        )
        ax.add_patch(arrow)
    for gene, (x, y) in positions.items():
        ax.scatter(x, y, s=320, facecolor=COLORS[gene // 10], edgecolor="white", linewidth=0.8, zorder=2)
        ax.text(x, y, GENES[gene], ha="center", va="center", color="white", fontsize=6.8, zorder=3)
    ax.legend(handles=[Line2D([0], [0], color="#347C91", label="Activation"),
                       Line2D([0], [0], color="#BD594C", label="Inhibition")],
              loc="lower center", bbox_to_anchor=(0.5, -0.04), ncol=2, frameon=False, fontsize=9)
    ax.set(xlim=(-0.4, 10.4), ylim=(-0.8, 4.05))
    ax.axis("off")


def heatmap(ax, values, limit, label, cells=False):
    im = ax.imshow(values, cmap="RdBu_r", vmin=-limit, vmax=limit,
                   aspect="auto" if cells else "equal", interpolation="nearest")
    ticks = [0, 4, 9, 14, 19, 24, 29]
    ax.set_yticks(ticks, [GENES[i] for i in ticks])
    ax.set_ylabel("Gene")
    if cells:
        ax.set_xlabel("Independent unperturbed cells (first 80; unsorted)")
        ax.set_xticks([0, 19, 39, 59, 79], [1, 20, 40, 60, 80])
    else:
        ax.set_xticks(ticks, [GENES[i] for i in ticks], rotation=90)
        ax.set_xlabel("Gene")
    for boundary in (9.5, 19.5):
        ax.axhline(boundary, color="#555555", linewidth=0.6)
        if not cells:
            ax.axvline(boundary, color="#555555", linewidth=0.6)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(length=0, labelsize=8)
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.025, label=label)


def figures(out, b, sigma, empirical, cells, d, n_cells):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.titlesize": 12, "axes.titleweight": "bold",
                         "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 10.3), layout="constrained")
    draw_network(axes[0, 0], b)
    axes[0, 0].set_title("A   Hypothetical regulatory network", loc="left")
    expression_limit = max(1., float(np.ceil(np.abs(cells[:80]).max())))
    heatmap(axes[0, 1], cells[:80].T, expression_limit, "Expression deviation", cells=True)
    axes[0, 1].set_title("B   Baseline variation without perturbation", loc="left")
    cov_limit = float(max(np.abs(sigma).max(), np.abs(empirical).max()))
    heatmap(axes[1, 0], sigma, cov_limit, "Covariance")
    axes[1, 0].set_title(r"C   Network-implied $\Sigma$", loc="left")
    heatmap(axes[1, 1], empirical, cov_limit, "Covariance")
    axes[1, 1].set_title(f"D   Estimated from {n_cells:,} control cells", loc="left")
    fig.suptitle("Network wiring creates correlated baseline gene expression", fontsize=17, weight="bold")
    for ext in ("png", "pdf"):
        fig.savefig(out / f"gene_network_example.{ext}", dpi=200)
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.6), layout="constrained")
    limit = float(max(np.max(d), np.abs(sigma).max()))
    heatmap(axes[0], np.diag(d), limit, "Covariance")
    heatmap(axes[1], sigma, limit, "Covariance")
    heatmap(axes[2], correlation(sigma), 1, "Correlation")
    for ax, title in zip(axes, ["A   Edges removed: same intrinsic noise",
                               r"B   Edges present: $\Sigma$", "C   Edges present: correlation"]):
        ax.set_title(title, loc="left", fontsize=11)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"wiring_comparison.{ext}", dpi=200)
    plt.close(fig)


def write_matrix(path, values, row_names, column_names):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["id", *column_names])
        for name, row in zip(row_names, values):
            writer.writerow([name, *row])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n-cells", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "output")
    args = parser.parse_args()
    if args.n_cells < 80:
        parser.error("--n-cells must be at least 80 for the displayed cell panel")
    args.output.mkdir(parents=True, exist_ok=True)
    b, raw_d = make_network()
    transfer, raw_sigma = implied_covariance(b, raw_d)
    # One global scaling preserves gene-specific variances and all correlations.
    scale = float(np.mean(np.diag(raw_sigma)))
    d = raw_d / scale
    sigma = raw_sigma / scale
    rng = np.random.default_rng(args.seed)
    innovations = rng.normal(size=(args.n_cells, 30)) * np.sqrt(d)
    cells = innovations @ transfer.T
    verify(b, d, transfer, sigma, innovations, cells)
    empirical = np.cov(cells, rowvar=False, ddof=1)
    diagnostics = {
        "seed": args.seed, "n_genes": 30, "n_cells": args.n_cells,
        "n_edges": int(np.count_nonzero(b)), "n_inhibitory_edges": int(np.sum(b < 0)),
        "raw_mean_diagonal": scale, "mean_diagonal": float(np.diag(sigma).mean()),
        "minimum_eigenvalue": float(np.linalg.eigvalsh(sigma).min()),
        "sem_covariance_identity_max_error": float(np.abs((np.eye(30) - b) @ sigma @ (np.eye(30) - b).T - np.diag(d)).max()),
        "sample_covariance_relative_frobenius_error": float(np.linalg.norm(empirical - sigma) / np.linalg.norm(sigma)),
        "sample_correlation_rmse": float(np.sqrt(np.mean((correlation(empirical) - correlation(sigma))**2))),
        "unconnected_pair_G05_G06_correlation": float(correlation(sigma)[4, 5]),
        "opposite_branches_G22_G24_correlation": float(correlation(sigma)[21, 23]),
        "checks": "passed: DAG, covariance identity, positive definiteness, recursive propagation, disconnected and signed two-gene cases",
        "numpy_version": np.__version__, "matplotlib_version": matplotlib.__version__,
    }
    for name, matrix in {"edge_weights": b, "sigma_theoretical": sigma,
                         "sigma_empirical": empirical, "correlation_theoretical": correlation(sigma),
                         "correlation_empirical": correlation(empirical), "innovation_covariance": np.diag(d)}.items():
        write_matrix(args.output / f"{name}.csv", matrix, GENES, GENES)
    write_matrix(args.output / "control_cells.csv", cells,
                 [f"cell_{i:04d}" for i in range(1, args.n_cells + 1)], GENES)
    with (args.output / "edges.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["source", "target", "weight", "type"])
        for target, source in zip(*np.nonzero(b)):
            writer.writerow([GENES[source], GENES[target], b[target, source],
                             "activation" if b[target, source] > 0 else "inhibition"])
    (args.output / "diagnostics.json").write_text(json.dumps(diagnostics, indent=2) + "\n")
    figures(args.output, b, sigma, empirical, cells, d, args.n_cells)
    print(json.dumps(diagnostics, indent=2))
    print(f"Outputs: {args.output.resolve()}")


if __name__ == "__main__":
    main()
