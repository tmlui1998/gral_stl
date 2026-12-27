"""Create an animated plume view with GRAL buildings from buildings.dat."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LogNorm, PowerNorm
from mpl_toolkits.mplot3d.art3d import Poly3DCollection


PROJECT         = Path(__file__).resolve().parent
COMPUTATION     = PROJECT / "Computation"
INPUT_NPZ       = COMPUTATION / "gral_timeseries.npz"
DEPOSITION_NPZ  = COMPUTATION / "gral_deposition_timeseries.npz"
BUILDINGS_FILE  = COMPUTATION / "buildings.dat"
OUTPUT_GIF      = COMPUTATION / "gral_plume_with_buildings.gif"


def building_surfaces(rows, x_edges, y_edges, dx, dy, window):
    """Build top and exposed side polygons for buildings in the view window."""
    x_min, x_max, y_min, y_max = window
    heights = {}
    for x, y, height in zip(rows[:, 0], rows[:, 1], rows[:, 3]):
        if x < x_min or x > x_max or y < y_min or y > y_max or height <= 0:
            continue
        ix = int(round((x - x_edges[0]) / dx - 0.5))
        iy = int(round((y - y_edges[0]) / dy - 0.5))
        if 0 <= ix < len(x_edges) - 1 and 0 <= iy < len(y_edges) - 1:
            heights[(ix, iy)] = float(height)

    polygons = []
    for (ix, iy), height in heights.items():
        x0, x1 = x_edges[ix], x_edges[ix + 1]
        y0, y1 = y_edges[iy], y_edges[iy + 1]
        polygons.append([(x0, y0, height), (x1, y0, height),
                         (x1, y1, height), (x0, y1, height)])

        neighbours = [
            ((ix - 1, iy), [(x0, y0), (x0, y1)]),
            ((ix + 1, iy), [(x1, y1), (x1, y0)]),
            ((ix, iy - 1), [(x1, y0), (x0, y0)]),
            ((ix, iy + 1), [(x0, y1), (x1, y1)]),
        ]
        for neighbour, edge in neighbours:
            lower = heights.get(neighbour, 0.0)
            if lower >= height:
                continue
            (xa, ya), (xb, yb) = edge
            polygons.append([
                (xa, ya, lower), (xb, yb, lower),
                (xb, yb, height), (xa, ya, height),
            ])
    return polygons


def main():
    """Render the concentration plume, buildings, and deposition animation."""
    with np.load(INPUT_NPZ, allow_pickle=False) as data:
        concentration = np.asarray(data["C"], dtype=np.float64)
        z_levels      = np.asarray(data["z_levels_m"], dtype = np.float64)
        times         = np.asarray(data["times_s"], dtype = np.float64)
        x_edges       = np.asarray(data["x_edges_m"], dtype = np.float64)
        y_edges       = np.asarray(data["y_edges_m"], dtype = np.float64)
        dx            = float(data["dx"])
        dy            = float(data["dy"])

    with np.load(DEPOSITION_NPZ, allow_pickle=False) as data:
        deposition_interval = np.asarray(
            data["deposition_interval_mg_m2_day"], dtype=np.float64
        )
        deposition_cumulative = np.asarray(
            data["deposition_cumulative_mg_m2_day"], dtype=np.float64
        )
        deposition_times = np.asarray(data["times_s"], dtype=np.float64)

    if concentration.ndim != 4:
        raise ValueError(f"Expected C shape (T, Z, Y, X), got {concentration.shape}")
    if concentration.shape[0] != len(times):
        raise ValueError("C time dimension does not match times_s")
    if concentration.shape[1:] != (len(z_levels), len(y_edges) - 1, len(x_edges) - 1):
        raise ValueError("C dimensions do not match the NPZ coordinate arrays")
    expected_deposition_shape = (len(times), len(y_edges) - 1, len(x_edges) - 1)
    if deposition_interval.shape != expected_deposition_shape:
        raise ValueError("Interval deposition dimensions do not match the concentration grid")
    if deposition_cumulative.shape != expected_deposition_shape:
        raise ValueError("Deposition dimensions do not match the concentration grid")
    if not np.allclose(deposition_times, times):
        raise ValueError("Deposition timestamps do not match concentration timestamps")

    building_rows = np.loadtxt(BUILDINGS_FILE, delimiter=",")
    if building_rows.ndim == 1:
        building_rows = building_rows.reshape(1, -1)
    if building_rows.shape[1] < 4:
        raise ValueError("buildings.dat must contain at least four columns")
    maximum = float(np.max(concentration))
    if maximum <= 0:
        raise ValueError("The concentration field contains no positive plume values")

    minimum_positive = float(
        np.min(concentration, where=concentration > 0, initial=np.inf)
    )
    threshold = max(minimum_positive, maximum * 1e-4)
    active = np.max(concentration, axis=(0, 1)) >= threshold
    active_y, active_x = np.where(active)
    if not len(active_x):
        raise ValueError("No plume cells remain at the display threshold")

    x_centres = (x_edges[:-1] + x_edges[1:]) / 2
    y_centres = (y_edges[:-1] + y_edges[1:]) / 2
    # Include the complete building footprint plus the plume. Both files use
    # the same EPSG:32640 grid frame.
    building_rows = building_rows[building_rows[:, 3] > 0]
    x_min = min(float(x_edges[active_x.min()]),     float(building_rows[:, 0].min() - dx / 2))
    x_max = max(float(x_edges[active_x.max() + 1]), float(building_rows[:, 0].max() + dx / 2))
    y_min = min(float(y_edges[active_y.min()]),     float(building_rows[:, 1].min() - dy / 2))
    y_max = max(float(y_edges[active_y.max() + 1]), float(building_rows[:, 1].max() + dy / 2))
    margin_x = max(30.0, (x_max - x_min) * 0.03)
    margin_y = max(30.0, (y_max - y_min) * 0.03)
    window = (x_min - margin_x, x_max + margin_x,
              y_min - margin_y, y_max + margin_y)
    polygons = building_surfaces(building_rows, x_edges, y_edges, dx, dy, window)

    norm = LogNorm(vmin=threshold, vmax=maximum)
    cmap = plt.get_cmap("turbo")
    z_span = max(35.0, float(z_levels.max()), float(building_rows[:, 3].max()))
    x_span = window[1] - window[0]
    y_span = window[3] - window[2]
    deposition_max = float(max(deposition_interval.max(), deposition_cumulative.max()))
    deposition_cmap = plt.get_cmap("magma").copy()
    deposition_cmap.set_bad((1, 1, 1, 0))
    deposition_norms = tuple(
        PowerNorm(
            gamma=0.5,
            vmin=0,
            vmax=float(values.max()) if values.max() > 0 else 1,
        )
        for values in (deposition_interval, deposition_cumulative)
    )

    fig = plt.figure(figsize=(12, 10), constrained_layout=False)
    layout = fig.add_gridspec(
        2, 2,
        left=0.05, right=0.87, bottom=0.12, top=0.91,
        wspace=0.18, hspace=0.24,
    )
    views = (
        (0, 0, "Slanted view (X, Y, Z)", 31, -58, 0.5),
        (0, 1, "Top-down X–Y view", 90, -90, 0.5),
    )
    scatters = []

    for row, column, view_title, elevation, azimuth, building_alpha in views:
        ax = fig.add_subplot(layout[row, column], projection="3d")
        if polygons:
            buildings = Poly3DCollection(
                polygons,
                facecolor="#aeb8c2",
                edgecolor="#68727c",
                linewidth=0.12,
                alpha=building_alpha,
            )
            ax.add_collection3d(buildings)

        scatter = ax.scatter(
            [], [], [], c=[], cmap = cmap, norm = norm, marker = "s", s = 20,
            linewidths = 0, depthshade = False,
        )
        scatters.append(scatter)
        ax.set_xlim(window[0], window[1])
        ax.set_ylim(window[2], window[3])
        ax.set_zlim(0, z_span)
        if (row, column) == (0, 1):
            ax.set_box_aspect((x_span, y_span, 1))
            ax.set_zticks([])
        else:
            ax.set_box_aspect((x_span, y_span, z_span * 10))
        if (row, column) == (0, 1):
            ax.set_proj_type("ortho")
        ax.view_init(elev = elevation, azim = azimuth)
        ax.set_title(view_title, fontsize = 10)
        ax.tick_params(labelsize = 7)

        if (row, column) == (0, 1):
            ax.set_xlabel("Easting (m)", labelpad = 5)
            ax.set_ylabel("Northing (m)", labelpad = 5)
            ax.set_zlabel("")
        else:
            ax.set_xlabel("Easting (m)", labelpad = 5)
            ax.set_ylabel("Northing (m)", labelpad = 5)
            ax.set_zlabel("Height (m)", labelpad = 5)

    deposition_meshes = []
    deposition_markers = []
    deposition_empty_labels = []
    deposition_amount_labels = []
    deposition_fields = (deposition_interval, deposition_cumulative)
    deposition_titles = ("Interval deposition (X–Y)", "Cumulative deposition (X–Y)")
    for column, (field, view_title) in enumerate(zip(deposition_fields, deposition_titles)):
        ax = fig.add_subplot(layout[1, column])
        ax.set_title(view_title, fontsize=10)
        ax.set_xlim(window[0], window[1])
        ax.set_ylim(window[2], window[3])
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlabel("Easting (m)")
        ax.set_ylabel("Northing (m)")
        ax.tick_params(labelsize=7)
        ax.scatter(
            building_rows[:, 0], building_rows[:, 1],
            marker="s", s=3, color="#aeb8c2", alpha=0.65, linewidths=0,
        )
        mesh = ax.pcolormesh(
            x_edges, y_edges, np.ma.masked_less_equal(field[0], 0),
            cmap=deposition_cmap, norm=deposition_norms[column], shading="flat",
        )
        deposition_meshes.append(mesh)
        deposition_markers.append(
            ax.scatter(
                [], [], c=[], cmap=deposition_cmap, norm=deposition_norms[column],
                marker="s", s=100, edgecolors="white", linewidths=0.7, zorder=5,
            )
        )
        deposition_empty_labels.append(
            ax.text(0.5, 0.5, "", transform=ax.transAxes, ha="center", va="center")
        )
        deposition_amount_labels.append(
            ax.text(0.5, -0.22, "", transform=ax.transAxes, ha="center", va="top")
        )

    concentration_bar = fig.colorbar(
        ScalarMappable(norm = norm, cmap = cmap),
        cax=fig.add_axes((0.91, 0.56, 0.02, 0.30)),
    )
    concentration_bar.set_label("Concentration (g/m³; log scale)")
    title = fig.suptitle("GRAL plume and deposition")

    def update(frame_index):
        """Update plume and deposition colors for one output time."""
        field              = concentration[frame_index]
        iz, iy, ix         = np.where(field >= threshold)
        for scatter in scatters:
            scatter._offsets3d = (x_centres[ix], y_centres[iy], z_levels[iz])
            scatter.set_array(field[iz, iy, ix])
        for index, deposition_field in enumerate(deposition_fields):
            current = deposition_field[frame_index]
            deposition_meshes[index].set_array(np.ma.masked_less_equal(current, 0).ravel())
            deposition_y, deposition_x = np.where(current > 0)
            deposition_markers[index].set_offsets(
                np.column_stack((x_centres[deposition_x], y_centres[deposition_y]))
            )
            deposition_markers[index].set_array(current[deposition_y, deposition_x])
            deposition_empty_labels[index].set_text(
                "No deposition" if not np.any(current > 0) else ""
            )
            total_mg_day = float(np.sum(current, dtype=np.float64) * dx * dy)
            description = "Deposited this interval" if index == 0 else "Cumulative deposited"
            deposition_amount_labels[index].set_text(
                f"{description}: {total_mg_day:.5g} mg/day"
            )
        title.set_text(f"GRAL plume and deposition — {times[frame_index]:g} s")
        return (*scatters, *deposition_meshes, *deposition_markers, *deposition_empty_labels,
                *deposition_amount_labels, title)

    animation = FuncAnimation(fig, update, 
                              frames   = len(times), 
                              interval = 450, 
                              blit     = False, 
                              repeat   = True
    )
    animation.save(OUTPUT_GIF, writer=PillowWriter(fps=2), dpi=80)
    plt.close(fig)
    print(f"Saved animation: {OUTPUT_GIF}")
    print(f"Frames: {len(times)}; building cells: {len(building_rows)}; surfaces: {len(polygons)}")
    print(f"Concentration display threshold: {threshold:.3g} g/m³")
    if deposition_max > 0:
        print(f"Maximum interval/cumulative deposition: {deposition_max:.6g} mg/m²/day")
    else:
        print("No nonzero deposition values were found in the GRAL .dep output.")


if __name__ == "__main__":
    main()
