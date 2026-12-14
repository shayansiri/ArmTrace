from pathlib import Path

import numpy as np
from matplotlib.figure import Figure


ROOT = Path(__file__).resolve().parent
INK = "#122535"
TEAL = "#007969"
ORANGE = "#c84921"


def read_trace(path, width):
    rows = np.loadtxt(path, delimiter=",", ndmin=2)
    if len(rows) < 2 or rows.shape[1] != width:
        raise ValueError(f"Expected at least two rows and {width} columns")
    if not np.isfinite(rows).all() or np.any(np.diff(rows[:, 0]) <= 0):
        raise ValueError("Check timestamps and missing values")
    return rows.T


def settling_time(time, force, target, tolerance):
    outside = np.flatnonzero(abs(force - target) > tolerance)
    first = outside[-1] + 1 if outside.size else 0
    return time[first] if first < len(time) else None


def canvas(title, subtitle, unit):
    fig = Figure(figsize=(12, 7), facecolor="#f9faf7")
    fig.text(.09, .90, "ARMTRACE       STANFORD ARM", color=TEAL, weight="bold", size=12)
    fig.text(.09, .79, title, size=28, color=INK, weight="bold")
    fig.text(.09, .73, subtitle, color="#405669", size=15)
    ax = fig.add_axes([.09, .14, .84, .48], facecolor="none")
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=9, colors=INK, labelsize=13)
    ax.grid(axis="y", color="#dbe3e1")
    ax.set_axisbelow(True)
    ax.set_xlabel(unit, color=INK, labelpad=13, size=13)
    return fig, ax


def save(fig, ax, name):
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1), frameon=False,
              fontsize=13, ncol=2, borderaxespad=0, labelcolor=INK)
    fig.savefig(ROOT / name, dpi=140, metadata={"Software": None})


def plot_force(rows):
    t, force = rows[:2]
    settled = settling_time(t, force, 20, .4)
    if settled is None:
        raise ValueError("Final sample outside the target band")
    fig, ax = canvas("Contact force in newtons",
                     f"Inside the two percent band from {settled * 1000:.0f} ms through the last sample",
                     "Milliseconds")
    ax.plot(t * 1000, force, color=TEAL, lw=4, label="Contact force")
    ax.axhline(20, color=ORANGE, ls="--", lw=2, label="Target")
    ax.set(ylim=(-1, 23), yticks=range(0, 21, 5), xlim=(0, t[-1] * 1000))
    save(fig, ax, "Contact.png")


def plot_joint(pd, gravity):
    fig, ax = canvas("Absolute error at joint three",
                     "Same gains and starting pose with gravity compensation switched on and off",
                     "Seconds")
    for run, color, label in [(pd, ORANGE, "PD"), (gravity, TEAL, "PD with gravity compensation")]:
        ax.plot(run[0], abs(run[-1]) * 1000, color=color, lw=3, label=label)
    ax.set(xlim=(0, 20), xticks=range(0, 21, 4), yticks=range(0, 3001, 500))
    ax.set_ylabel("Millimeters", color=INK, size=12)
    save(fig, ax, "Gravity.png")


if __name__ == "__main__":
    plot_force(read_trace(ROOT / "force_control_Bc320.csv", 11))
    plot_joint(read_trace(ROOT / "run_1.csv", 13), read_trace(ROOT / "run_2.csv", 13))
