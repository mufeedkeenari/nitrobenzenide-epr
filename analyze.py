"""Compare nitrobenzenide spectra with and without potassium hyperfine splitting."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.special import voigt_profile

from spectra import FIELD_G_GHZ, field_profile, fourier_profile

DATA = Path(__file__).resolve().parent / "data"


def fit_scan(field, measured, frequency):
    step = (field[-1] - field[0]) / (len(field) - 1)
    anchor = FIELD_G_GHZ * frequency / 2.004
    held = np.floor((field - field[0]) / .30 + 1e-8).astype(int) % 5 == 2
    train = np.flatnonzero(~held)[::4]
    intensity = measured / np.max(np.abs(measured[~held]))
    x = (field - anchor) / 26
    baseline = np.column_stack((np.ones_like(field), x, x*x))
    length = 1 << (4 * len(field) - 1).bit_length()
    k = 2 * np.pi * np.fft.rfftfreq(length, d=step)
    lo = np.array([anchor-1.4, 8.6, 3.65, 3.05, .85, 0., .015, .015, .015, 0.])
    hi = np.array([anchor+1.4, 12.2, 4.45, 3.65, 1.33, 1.1, .70, .70, .70, .35])
    solutions, curves = {}, {}
    for label in ("no_potassium", "potassium"):
        active = np.arange(10) if label == "potassium" else np.delete(np.arange(10), 5)

        def project(free):
            theta = np.zeros(10)
            theta[active] = free
            line = fourier_profile(theta, k, field[0], length, len(field), step)
            design = np.column_stack((line, baseline))
            weights = np.linalg.lstsq(design[train], intensity[train], rcond=None)[0]
            return (design @ weights)[train] - intensity[train], theta, weights, design @ weights

        candidates = [
            np.array([anchor-.25, nitrogen, 4.03, 3.36, 1.07, split, width, width, width, .06])
            for nitrogen in (9.45, 9.95, 10.50, 11.15)
            for split, width in (((0., .25), (0., .49)) if label == "no_potassium"
                                 else ((.20, .19), (.43, .11)))
        ]
        if label == "potassium":
            unsplit = np.array(solutions["no_potassium"]["parameters"])
            for split in (.03, .15, .28, .44, .64):
                seed = unsplit.copy()
                seed[5] = split
                candidates.append(seed)
        trials = [least_squares(lambda p: project(p)[0], seed[active],
                               bounds=(lo[active], hi[active]), x_scale="jac", max_nfev=75)
                  for seed in candidates]
        best = min(trials, key=lambda result: result.cost)
        _, theta, weights, fft = project(best.x)
        direct = weights[0] * field_profile(field, theta) + baseline @ weights[1:]
        rms = lambda diff: float(np.sqrt(np.mean(diff**2)))
        gamma, sigma = np.median(theta[6:9]), theta[9]
        half = .5 * voigt_profile(0., sigma, gamma)
        width = brentq(lambda v: voigt_profile(v, sigma, gamma) - half, 0., 3.)
        solutions[label] = {
            "held_rms": rms((direct - intensity)[held]),
            "training_rms": rms((direct - intensity)[~held]),
            "potassium_spacing_gauss": float(theta[5]),
            "spacing_over_half_width": float(theta[5] / width),
            "fourier_direct_rms": rms(fft - direct),
            "optimizer_converged": bool(best.success),
            "parameters": theta.tolist(),
        }
        curves[label] = direct
    return solutions, (field - anchor, intensity, held, curves)


def plot(output, scans):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 1, figsize=(9.4, 7.7), sharex=True)
    for ax, (name, results, (field, measured, held, curves)) in zip(axes, scans):
        ax.plot(field, curves["no_potassium"], lw=1.3, ls="--", color="#bf632c", label="No K splitting")
        ax.plot(field, curves["potassium"], lw=1.2, color="#087d77", label="K splitting fitted")
        ax.scatter(field[held][::3], measured[held][::3], color="#253441", s=4,
                   alpha=.60, label="Withheld measurements")
        rms0 = results["no_potassium"]["held_rms"]
        rms1 = results["potassium"]["held_rms"]
        ax.set_title(f"{name}   ·   Held RMS {rms0:.3f} → {rms1:.3f}", loc="left", fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlim(-19, 19)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, ncols=3, loc="lower center", fontsize=9)
    axes[-1].set_xlabel("Magnetic field relative to the reference center (G)")
    fig.supylabel("EPR derivative signal (normalized)")
    fig.suptitle("Is potassium hyperfine splitting resolved?", weight="bold")
    fig.tight_layout(rect=(.02, .045, 1, .98))
    fig.savefig(output, dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("output"))
    args = parser.parse_args()
    metadata = json.loads((DATA / "sources.json").read_text(encoding="utf-8"))
    results, plots = {}, []
    for name, source in metadata["scans"].items():
        field, measured = np.loadtxt(DATA / f"{name}.csv", delimiter=",", skiprows=1, unpack=True)
        fit, curves = fit_scan(field, measured, source["microwave_frequency_ghz"])
        results[name] = fit
        plots.append((source["label"], fit, curves))
        print(name, {key: round(value["held_rms"], 5) for key, value in fit.items()}, flush=True)
    args.output.mkdir(exist_ok=True, parents=True)
    (args.output / "results.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    plot(args.output / "potassium-splitting.png", plots)


if __name__ == "__main__":
    main()
