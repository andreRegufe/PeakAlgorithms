"""Draws Xcalibur-style mass spectra around each detected target."""

import os
import re
import matplotlib
matplotlib.use("Agg")  # no display needed (works on servers, WSL and headless machines)
import matplotlib.pyplot as plt
import numpy as np


def _safe_name(text):
    """Removes characters that are not allowed in file names."""
    return re.sub(r'[\\/:*?"<>|\s]+', "_", str(text))


def plot_xcalibur_style(mz_array, int_array, target_mz, sample_name, target_id,
                        output_dir, window_da=7.0):
    """
    Draws the mass spectrum around the target, in relative abundance (0-100%),
    and saves it as SVG in output_dir.
    Overlapping labels are pushed up and linked to their peak by a dotted line.
    """
    # 1. Keep only the data inside the plotting window
    min_mz = target_mz - 1.0
    max_mz = target_mz + window_da

    idx_window = np.where((mz_array >= min_mz) & (mz_array <= max_mz))[0]
    if len(idx_window) == 0:
        return

    window_mzs = mz_array[idx_window]
    window_ints = int_array[idx_window]
    delta_mzs = window_mzs - target_mz

    # 2. Absolute intensity -> relative abundance (0-100%)
    rel_abundances = (window_ints / np.max(window_ints)) * 100

    # 3. Figure setup
    plt.style.use("default")
    plt.figure(figsize=(12, 5))

    # 4. Peaks as vertical lines
    plt.vlines(x=delta_mzs, ymin=0, ymax=rel_abundances, color="black", linewidth=1.5)

    # 5. Labels with anti-collision system
    placed_labels = []
    for delta, ab in zip(delta_mzs, rel_abundances):
        if ab >= 1.0:
            label = "0.0000" if abs(delta) < 0.0005 else f"{delta:+.4f}"

            y_pos = ab + 2  # ideal position, just above the peak

            # Push the label up while it overlaps a label already placed
            collision = True
            while collision:
                collision = False
                for px, py in placed_labels:
                    if abs(delta - px) < 0.12 and abs(y_pos - py) < 8:
                        y_pos = py + 9
                        collision = True
                        break

            # Dotted guide line when the label was pushed away from its peak
            if y_pos > ab + 3:
                plt.plot([delta, delta], [ab, y_pos], color="gray", linestyle=":", linewidth=1, zorder=1)

            plt.text(delta, y_pos, label, ha="left", va="bottom", fontsize=11.5, rotation=45, zorder=2)
            placed_labels.append((delta, y_pos))

    # 6. Axes
    plt.xlabel("Mass Difference (Da)", fontsize=12, fontweight="bold")
    plt.ylabel("Relative Abundance (%)", fontsize=12, fontweight="bold")
    plt.title(f"Target: {target_id} | Sample: {sample_name}\nTarget Base m/z: {target_mz:.4f}", fontsize=12)
    plt.xlim(-1.0, window_da)

    max_y_needed = max([y for _, y in placed_labels] + [100]) if placed_labels else 100
    plt.ylim(0, max_y_needed + 20)

    plt.gca().spines["top"].set_visible(False)
    plt.gca().spines["right"].set_visible(False)

    # 7. Save and close
    os.makedirs(output_dir, exist_ok=True)
    plt.tight_layout()
    file_name = f"{_safe_name(os.path.splitext(sample_name)[0])}_{_safe_name(target_id)}.svg"
    plt.savefig(os.path.join(output_dir, file_name), format="svg")
    plt.close()
