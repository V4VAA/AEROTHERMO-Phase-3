"""Compare Phase 3 trajectories and stagnation heating by body type."""

import argparse
import csv
import math
from pathlib import Path
import sys

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


ROOT = Path(__file__).resolve().parent
BODY_NAMES = {1: "Ellipsoid", 2: "Bi-parabolic"}


def read_results(path):
    with path.open(newline="", encoding="utf-8-sig") as file:
        rows = list(csv.DictReader(file))
    result = {}
    for row in rows:
        try:
            case = int(row["case"])
            row["type"] = int(row["type"])
            for key in ("V0_m_s", "gamma0_deg", "AoA_deg"):
                row[key] = float(row[key])
        except (KeyError, TypeError, ValueError) as error:
            raise ValueError(f"Invalid case row in {path}: {row}") from error
        if case in result or row["type"] not in BODY_NAMES:
            raise ValueError(f"Duplicate case or unknown body type in {path}: {row}")
        row["case"] = case
        result[case] = row
    if not result:
        raise ValueError(f"No cases found in {path}")
    return result


def read_trajectory(path, expected_case):
    rows = []
    with path.open(newline="", encoding="utf-8-sig") as file:
        for row in csv.DictReader(file):
            try:
                case = int(row["case"])
                point = tuple(float(row[key]) for key in ("time_s", "V_m_s", "gamma_rad", "h_m"))
            except (KeyError, TypeError, ValueError) as error:
                raise ValueError(f"Invalid trajectory row in {path}") from error
            if case != expected_case:
                raise ValueError(f"{path.name} contains case ID {case}, expected {expected_case}")
            if not all(map(math.isfinite, point)):
                raise ValueError(f"Non-finite trajectory value in {path}")
            rows.append(point)
    if not rows:
        raise ValueError(f"{path.name} contains no trajectory samples")
    return rows


def read_heating(path, trajectory, location):
    if not path.is_file():
        print(f"Missing {location} heating export: {path}", file=sys.stderr)
        return []

    rows = []
    interrupted = False
    with path.open(encoding="utf-8-sig", errors="replace") as file:
        next(file, None)  # PESST-format column header.
        for line in file:
            if not line.strip():
                continue
            fields = line.split()
            try:
                time, _, _, speed, flux, load = map(float, fields[:6])
            except (ValueError, IndexError):
                interrupted = True
                break
            if not all(map(math.isfinite, (time, speed, flux, load))):
                interrupted = True
                break
            index = len(rows)
            if index >= len(trajectory):
                print(f"{path.name}: extra rows beyond the trajectory were ignored.", file=sys.stderr)
                break
            trajectory_time, trajectory_speed, _, _ = trajectory[index]
            if (not math.isclose(time, trajectory_time, rel_tol=1e-9, abs_tol=1e-8)
                    or not math.isclose(speed, trajectory_speed, rel_tol=1e-9, abs_tol=1e-7)):
                print(f"Skipping {location} heating in {path.name}: "
                      f"time/speed mismatch at row {index + 1}.", file=sys.stderr)
                return []
            rows.append((time, speed, flux, load))

    if not rows:
        print(f"Skipping {path.name}: no complete matching heating samples.", file=sys.stderr)
    elif interrupted or len(rows) < len(trajectory):
        print(f"{path.name}: plotting {len(rows)} matching samples through {rows[-1][0]:g} s.",
              file=sys.stderr)
    return rows


def initial_conditions_label(result, initial_altitude_m):
    return (f"h₀={initial_altitude_m / 1000:g} km · "
            f"V₀={result['V0_m_s'] / 1000:.3f} km/s · "
            f"γ₀={result['gamma0_deg']:g}° · α={result['AoA_deg']:g}°")


def case_label(result, initial_altitude_m):
    return f"Case {result['case']} · {initial_conditions_label(result, initial_altitude_m)}"


def plot_individual_case(case, result, trajectory_dir, heating_dir):
    trajectory = read_trajectory(trajectory_dir / f"trajectory_{case}.csv", case)
    stagnation_heating = read_heating(
        heating_dir / f"heating_stag_{case}.txt", trajectory, "stagnation")
    reference_heating = read_heating(
        heating_dir / f"heating_ref_{case}.txt", trajectory, "x = 0.875 m reference")
    time, speed, angle, altitude = zip(*trajectory)
    speed_km_s = [value / 1000 for value in speed]
    altitude_km = [value / 1000 for value in altitude]
    angle_deg = [math.degrees(value) for value in angle]

    fig, axes = plt.subplots(4, 2, figsize=(12, 13), layout="constrained")
    fig.suptitle(
        f"Case {case} — initial conditions\n{initial_conditions_label(result, altitude[0])}",
        fontsize=15, fontweight="bold")
    for ax, x, y, title, xlabel, ylabel in (
        (axes[0, 0], time, speed_km_s, "Velocity vs time", "Time (s)", "Velocity (km/s)"),
        (axes[0, 1], time, altitude_km, "Altitude vs time", "Time (s)", "Altitude (km)"),
        (axes[1, 0], time, angle_deg, "Flight-path angle vs time", "Time (s)", "Angle (°)"),
        (axes[1, 1], speed_km_s, altitude_km, "Altitude vs velocity", "Velocity (km/s)", "Altitude (km)"),
    ):
        ax.plot(x, y, color="#244e78", linewidth=1.8)
        ax.set(title=title, xlabel=xlabel, ylabel=ylabel)

    axes[0, 1].axhline(0, color="0.45", linewidth=0.8, linestyle=":")
    axes[1, 0].axhline(0, color="0.45", linewidth=0.8, linestyle=":")
    axes[1, 1].axhline(0, color="0.45", linewidth=0.8, linestyle=":")
    for row, heating, location, color in (
        (2, stagnation_heating, "Stagnation", "#b84a22"),
        (3, reference_heating, "x = 0.875 m", "#15776b"),
    ):
        if heating:
            heat_time, _, heat_flux, heat_load = zip(*heating)
            axes[row, 0].plot(heat_time, [value / 1e4 for value in heat_flux],
                              color=color, linewidth=1.8)
            axes[row, 1].plot(heat_time, [value / 1e4 for value in heat_load],
                              color=color, linewidth=1.8)
        else:
            for ax in axes[row]:
                ax.text(0.5, 0.5, f"No matching {location} heating data",
                        ha="center", va="center", transform=ax.transAxes)
        axes[row, 0].set(title=f"{location} heat flux vs time", xlabel="Time (s)",
                         ylabel="Heat flux (W/cm²)")
        axes[row, 1].set(title=f"{location} cumulative heat load vs time", xlabel="Time (s)",
                         ylabel="Heat load (J/cm²)")
    for ax in axes.flat:
        ax.grid(alpha=0.25)
        ax.spines[["top", "right"]].set_visible(False)
    return fig


def plot_body_comparison(body_type, selected_cases, results, trajectory_dir, heating_dir):
    body_cases = [case for case in selected_cases if results[case]["type"] == body_type]
    if not body_cases:
        return None

    fig, axes = plt.subplots(4, 2, figsize=(17, 18), layout="constrained")
    fig.suptitle(f"Trajectory and heating comparison · {BODY_NAMES[body_type]}",
                 fontsize=18, fontweight="bold")
    palette = plt.get_cmap("tab10")
    handles = []

    for index, case in enumerate(body_cases):
        result = results[case]
        trajectory_path = trajectory_dir / f"trajectory_{case}.csv"
        trajectory = read_trajectory(trajectory_path, case)
        stagnation_heating = read_heating(
            heating_dir / f"heating_stag_{case}.txt", trajectory, "stagnation")
        reference_heating = read_heating(
            heating_dir / f"heating_ref_{case}.txt", trajectory, "x = 0.875 m reference")

        time, speed, angle, altitude = zip(*trajectory)
        speed_km_s = [value / 1000 for value in speed]
        altitude_km = [value / 1000 for value in altitude]
        angle_deg = [math.degrees(value) for value in angle]
        color = palette(index % 10)
        linestyle = "-"
        width = 1.65
        label = case_label(result, altitude[0])

        for ax, x, y in (
            (axes[0, 0], time, speed_km_s),
            (axes[0, 1], time, altitude_km),
            (axes[1, 0], time, angle_deg),
            (axes[1, 1], speed_km_s, altitude_km),
        ):
            ax.plot(x, y, color=color, linestyle=linestyle, linewidth=width, alpha=0.9)

        for row, heating in ((2, stagnation_heating), (3, reference_heating)):
            if heating:
                heat_time, _, heat_flux, heat_load = zip(*heating)
                axes[row, 0].plot(heat_time, [value / 1e4 for value in heat_flux],
                                  color=color, linestyle=linestyle,
                                  linewidth=width, alpha=0.9)
                axes[row, 1].plot(heat_time, [value / 1e4 for value in heat_load],
                                  color=color, linestyle=linestyle,
                                  linewidth=width, alpha=0.9)

        handles.append(Line2D([0], [0], color=color, linestyle=linestyle,
                              linewidth=width, label=label))

    axes[0, 0].set(title="Velocity vs time", xlabel="Time (s)", ylabel="Velocity (km/s)")
    axes[0, 1].set(title="Altitude vs time", xlabel="Time (s)", ylabel="Altitude (km)")
    axes[1, 0].set(title="Flight-path angle vs time", xlabel="Time (s)", ylabel="Angle (°)")
    axes[1, 1].set(title="Altitude vs velocity", xlabel="Velocity (km/s)", ylabel="Altitude (km)")
    axes[2, 0].set(title="Stagnation heat flux vs time", xlabel="Time (s)", ylabel="Heat flux (W/cm²)")
    axes[2, 1].set(title="Stagnation cumulative heat load vs time", xlabel="Time (s)", ylabel="Heat load (J/cm²)")
    axes[3, 0].set(title="x = 0.875 m heat flux vs time", xlabel="Time (s)", ylabel="Heat flux (W/cm²)")
    axes[3, 1].set(title="x = 0.875 m cumulative heat load vs time", xlabel="Time (s)", ylabel="Heat load (J/cm²)")
    axes[0, 1].axhline(0, color="0.45", linewidth=0.8, linestyle=":")
    axes[1, 1].axhline(0, color="0.45", linewidth=0.8, linestyle=":")
    axes[1, 0].axhline(0, color="0.45", linewidth=0.8, linestyle=":")
    for ax in axes.flat:
        ax.grid(alpha=0.25)
        ax.spines[["top", "right"]].set_visible(False)

    fig.legend(handles=handles, loc="outside lower center", ncol=2, fontsize=8,
               frameon=False)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=int, nargs="*",
                        help="case numbers to include (default: all cases in results.csv)")
    parser.add_argument("--mode", choices=("summary", "individual"), default="summary",
                        help="plot body summaries or one figure per case (default: summary)")
    parser.add_argument("--show", action="store_true", help="also open interactive plot windows")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "build" / "plots",
                        help="where to save PNG plots")
    args = parser.parse_args()

    try:
        results = read_results(ROOT / "results.csv")
    except (OSError, ValueError) as error:
        parser.error(str(error))
    selected_cases = args.cases or sorted(results)
    unknown = [case for case in selected_cases if case not in results]
    if unknown:
        parser.error(f"case numbers missing from results.csv: {unknown}")

    trajectory_dir = ROOT / "data" / "trajectory"
    heating_dir = ROOT / "data" / "heating"
    args.output_dir.mkdir(parents=True, exist_ok=True)
    outputs = []
    if args.mode == "individual":
        for case in selected_cases:
            try:
                fig = plot_individual_case(case, results[case], trajectory_dir, heating_dir)
            except (OSError, KeyError, ValueError) as error:
                parser.exit(1, f"Could not plot case {case}: {error}\n")
            output = args.output_dir / f"trajectory_case_{case}.png"
            fig.savefig(output, dpi=180)
            print(f"Saved {output}")
            outputs.append(output)
            if not args.show:
                plt.close(fig)
    else:
        for body_type, slug in ((1, "ellipsoid"), (2, "bi_parabolic")):
            try:
                fig = plot_body_comparison(body_type, selected_cases, results, trajectory_dir, heating_dir)
            except (OSError, KeyError, ValueError) as error:
                parser.exit(1, f"Could not plot {BODY_NAMES[body_type]} comparison: {error}\n")
            if fig is None:
                continue
            output = args.output_dir / f"trajectory_comparison_{slug}.png"
            fig.savefig(output, dpi=180)
            print(f"Saved {output}")
            outputs.append(output)
            if not args.show:
                plt.close(fig)
    if args.show:
        plt.show()
    if not outputs:
        parser.error("none of the selected cases had a recognized body type")


if __name__ == "__main__":
    main()
