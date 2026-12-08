"""Plot the saved Phase 3 trajectory and PESST-format heating histories."""

import argparse
import csv
import math
from pathlib import Path
import sys

import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parent


def read_trajectory(path):
    with path.open(newline="") as file:
        return [
            tuple(float(row[key]) for key in ("time_s", "V_m_s", "gamma_rad", "h_m"))
            for row in csv.DictReader(file)
        ]


def read_heating(path, trajectory):
    lines = path.read_text().splitlines()[1:]
    samples = [line.split() for line in lines if line.strip()]
    rows = []
    for fields in samples:
        try:
            time, _, _, speed, flux, load = map(float, fields)
        except ValueError:
            break  # An interrupted export can end in a partial row.
        if not all(map(math.isfinite, (time, speed, flux, load))):
            break
        rows.append((time, speed, flux, load))

    matched = rows[:len(trajectory)]
    if not matched or any(
        not math.isclose(t, traj_t, rel_tol=1e-9, abs_tol=1e-9)
        or not math.isclose(v, traj_v, rel_tol=1e-9, abs_tol=1e-9)
        for (t, v, _, _), (traj_t, traj_v, _, _) in zip(matched, trajectory)
    ):
        print(f"Skipping {path.name}: no matching time and velocity history.", file=sys.stderr)
        return []

    if len(matched) != len(trajectory) or len(matched) != len(samples):
        print(f"{path.name}: plotting {len(matched)} complete matching samples through "
              f"{matched[-1][0]:g} s.", file=sys.stderr)
    return matched


def plot_case(path):
    case = path.stem.removeprefix("trajectory_")
    trajectory = read_trajectory(path)
    if not trajectory:
        raise ValueError(f"{path.name} contains no trajectory samples")

    time, speed, angle, altitude = zip(*trajectory)
    speed_km_s = [v / 1000 for v in speed]
    altitude_km = [h / 1000 for h in altitude]
    angle_deg = [math.degrees(gamma) for gamma in angle]

    fig, axes = plt.subplots(3, 2, figsize=(11, 9), layout="constrained")
    fig.suptitle(f"Phase 3 entry trajectory · Case {case}", fontsize=17, fontweight="bold")
    speed_time, altitude_time, angle_time, altitude_speed, flux_time, load_time = axes.flat
    for ax in (altitude_time, angle_time, flux_time, load_time):
        ax.sharex(speed_time)

    for ax, x, y, xlabel, ylabel in (
        (speed_time, time, speed_km_s, "Time (s)", "Velocity (km/s)"),
        (altitude_time, time, altitude_km, "Time (s)", "Altitude (km)"),
        (angle_time, time, angle_deg, "Time (s)", "Flight-path angle (°)"),
        (altitude_speed, speed_km_s, altitude_km, "Velocity (km/s)", "Altitude (km)"),
    ):
        ax.plot(x, y, color="#244e78", linewidth=1.8)
        ax.set(xlabel=xlabel, ylabel=ylabel)
    angle_time.axhline(0, color="0.45", linewidth=0.8, linestyle=":")
    flux_time.set(xlabel="Time (s)", ylabel="Convective heat flux (W/cm²)")
    load_time.set(xlabel="Time (s)", ylabel="Cumulative heat load (J/cm²)")

    heating_dir = ROOT / "data" / "heating"
    for filenames, label, color in (
        ((f"heating_stag_{case}.txt", f"heating_{case}.txt"), "Stagnation", "#b84a22"),
        ((f"heating_ref_{case}.txt",), "x = 0.875 m", "#15776b"),
    ):
        for filename in filenames:
            heat_path = heating_dir / filename
            if not heat_path.is_file():
                continue
            heating = read_heating(heat_path, trajectory)
            if heating:
                heat_time, _, flux, load = zip(*heating)
                if len(heating) < len(trajectory):
                    label = f"{label} (through {heat_time[-1]:g} s)"
                for ax, values in ((flux_time, flux), (load_time, load)):
                    ax.plot(heat_time, [value / 1e4 for value in values], label=label,
                            color=color, linewidth=1.8, marker="." if len(heating) == 1 else None)
                break

    for ax in (flux_time, load_time):
        if ax.lines:
            ax.legend(frameon=False)
        else:
            ax.text(0.5, 0.5, "No matching heating data", ha="center", va="center",
                    transform=ax.transAxes)
    for ax in axes.flat:
        ax.grid(alpha=0.25)
        ax.spines[["top", "right"]].set_visible(False)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=int, nargs="*", help="case numbers (default: all saved cases)")
    parser.add_argument("--show", action="store_true", help="also open interactive plot windows")
    args = parser.parse_args()

    trajectory_dir = ROOT / "data" / "trajectory"
    if args.cases:
        paths = [trajectory_dir / f"trajectory_{case}.csv" for case in args.cases]
    else:
        paths = sorted(trajectory_dir.glob("trajectory_*.csv"))
    if not paths:
        parser.error(f"no trajectory CSVs found in {trajectory_dir}")

    output_dir = ROOT / "build" / "plots"
    output_dir.mkdir(parents=True, exist_ok=True)
    for path in paths:
        try:
            fig = plot_case(path)
        except (OSError, KeyError, ValueError) as error:
            parser.exit(1, f"Could not plot {path.name}: {error}\n")
        output = output_dir / f"{path.stem}.png"
        fig.savefig(output, dpi=180)
        print(f"Saved {output}")
        if not args.show:
            plt.close(fig)
    if args.show:
        plt.show()


if __name__ == "__main__":
    main()
