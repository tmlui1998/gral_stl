"""Create an animated plume view with GRAL buildings from buildings.dat."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LogNorm
from mpl_toolkits.mplot3d.art3d import Poly3DCollection


PROJECT = Path(__file__).resolve().parent
COMPUTATION = PROJECT / "Computation"
INPUT_NPZ = COMPUTATION / "gral_timeseries.npz"
DEPOSITION_NPZ = COMPUTATION / "gral_deposition_timeseries.npz"
BUILDINGS_FILE = COMPUTATION / "buildings.dat"
OUTPUT_GIF = COMPUTATION / "gral_plume_with_buildings.gif"


def building_surfaces(rows, x_edges, y_edges, dx, dy, window):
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
    with np.load(INPUT_NPZ, allow_pickle=False) as data:
        concentration = np.asarray(data["C"], dtype=np.float32)
        z_levels = np.asarray(data["z_levels_m"], dtype=np.float64)
        times = np.asarray(data["times_s"], dtype=np.float64)
        x_edges = np.asarray(data["x_edges_m"], dtype=np.float64)
        y_edges = np.asarray(data["y_edges_m"], dtype=np.float64)
        dx = float(data["dx"])
        dy = float(data["dy"])

    with np.load(DEPOSITION_NPZ, allow_pickle=False) as data:
        deposition = np.asarray(data["deposition_mg_m2_day"], dtype=np.float32)
        deposition_times = np.asarray(data["times_s"], dtype=np.float64)

    if concentration.ndim != 4:
        raise ValueError(f"Expected C shape (T, Z, Y, X), got {concentration.shape}")
    if concentration.shape[0] != len(times):
        raise ValueError("C time dimension does not match times_s")
    if concentration.shape[1:] != (len(z_levels), len(y_edges) - 1, len(x_edges) - 1):
        raise ValueError("C dimensions do not match the NPZ coordinate arrays")
    if deposition.shape != (len(times), len(y_edges) - 1, len(x_edges) - 1):
        raise ValueError("Deposition dimensions do not match the concentration grid")
    if not np.allclose(deposition_times, times):
        raise ValueError("Deposition timestamps do not match concentration timestamps")

    building_rows = np.loadtxt(BUILDINGS_FILE, delimiter=",")
    if building_rows.ndim == 1:
        building_rows = building_rows.reshape(1, -1)
    maximum = float(concentration.max())
    if maximum <= 0:
        raise ValueError("The concentration field contains no positive plume values")

    threshold = max(float(concentration[concentration > 0].min()), maximum * 1e-4)
    active = np.any(concentration >= threshold, axis=(0, 1))
    active_y, active_x = np.where(active)
    if not len(active_x):
        raise ValueError("No plume cells remain at the display threshold")

    x_centres = (x_edges[:-1] + x_edges[1:]) / 2
    y_centres = (y_edges[:-1] + y_edges[1:]) / 2
    plume_x = (x_edges[active_x.min()] + x_edges[active_x.max() + 1]) / 2
    plume_y = (y_edges[active_y.min()] + y_edges[active_y.max() + 1]) / 2

    # Include the complete building footprint plus the plume. Both files use
    # the same EPSG:32640 grid frame.
    building_rows = building_rows[building_rows[:, 3] > 0]
    x_min = min(float(x_edges[active_x.min()]), float(building_rows[:, 0].min() - dx / 2))
    x_max = max(float(x_edges[active_x.max() + 1]), float(building_rows[:, 0].max() + dx / 2))
    y_min = min(float(y_edges[active_y.min()]), float(building_rows[:, 1].min() - dy / 2))
    y_max = max(float(y_edges[active_y.max() + 1]), float(building_rows[:, 1].max() + dy / 2))
    margin_x = max(30.0, (x_max - x_min) * 0.03)
    margin_y = max(30.0, (y_max - y_min) * 0.03)
    window = (x_min - margin_x, x_max + margin_x,
              y_min - margin_y, y_max + margin_y)
    polygons = building_surfaces(building_rows, x_edges, y_edges, dx, dy, window)

    fig = plt.figure(figsize=(9, 8), constrained_layout=True)
    ax = fig.add_subplot(111, projection="3d")
    if polygons:
        buildings = Poly3DCollection(
            polygons,
            facecolor="#aeb8c2",
            edgecolor="#68727c",
            linewidth=0.12,
            alpha=1.0,
        )
        ax.add_collection3d(buildings)

    norm = LogNorm(vmin=threshold, vmax=maximum)
    cmap = plt.get_cmap("turbo")
    scatter = ax.scatter([], [], [], c=[], cmap=cmap, norm=norm,
                         marker="s", s=20, linewidths=0, depthshade=False)
    ax.set_xlim(window[0], window[1])
    ax.set_ylim(window[2], window[3])
    z_span = max(35.0, float(z_levels.max()), float(building_rows[:, 3].max()))
    ax.set_zlim(0, z_span)
    x_span = window[1] - window[0]
    y_span = window[3] - window[2]
    ax.set_box_aspect((x_span, y_span, z_span))
    ax.view_init(elev=31, azim=-58)
    ax.set_xlabel("Easting (m)", labelpad=8)
    ax.set_ylabel("Northing (m)", labelpad=8)
    ax.set_zlabel("Height above ground (m)", labelpad=8)
    ax.tick_params(labelsize=8)
    title = ax.set_title("GRAL transient plume with all buildings — equal axis scale")

    scalar = ScalarMappable(norm=norm, cmap=cmap)
    scalar.set_array([])
    colorbar = fig.colorbar(scalar, ax=ax, shrink=0.66, pad=0.12)
    colorbar.set_label("Concentration (g/m³; log scale)")

    deposition_max = float(deposition.max())
    deposition_positive = deposition[deposition > 0]
    deposition_artist = None
    deposition_scalar = None
    deposition_cells = None
    deposition_norm = None
    deposition_cmap = plt.get_cmap("magma")
    if len(deposition_positive):
        deposition_min = float(deposition_positive.min())
        deposition_norm = LogNorm(vmin=deposition_min, vmax=max(deposition_min * 1.01, deposition_max))
        deposition_cells = np.any(deposition > 0, axis=0)
        dep_y, dep_x = np.where(deposition_cells)
        sheet_z = 0.25
        sheet_polygons = [
            [(x_edges[ix], y_edges[iy], sheet_z),
             (x_edges[ix + 1], y_edges[iy], sheet_z),
             (x_edges[ix + 1], y_edges[iy + 1], sheet_z),
             (x_edges[ix], y_edges[iy + 1], sheet_z)]
            for iy, ix in zip(dep_y, dep_x)
        ]
        initial = deposition[0, dep_y, dep_x]
        colors = deposition_cmap(deposition_norm(np.maximum(initial, deposition_min)))
        colors[:, 3] = np.where(initial > 0, 0.68, 0.0)
        deposition_artist = Poly3DCollection(
            sheet_polygons, facecolors=colors, edgecolors="none", linewidths=0
        )
        ax.add_collection3d(deposition_artist)
        deposition_scalar = ScalarMappable(norm=deposition_norm, cmap=deposition_cmap)
        deposition_scalar.set_array([])
        deposition_bar = fig.colorbar(deposition_scalar, ax=ax, shrink=0.66, pad=0.20)
        deposition_bar.set_label("Cumulative deposition (mg/m²/day; log scale)")

    def update(frame_index):
        field = concentration[frame_index]
        iz, iy, ix = np.where(field >= threshold)
        scatter._offsets3d = (x_centres[ix], y_centres[iy], z_levels[iz])
        scatter.set_array(field[iz, iy, ix])
        if deposition_artist is not None:
            current = deposition[frame_index, dep_y, dep_x]
            colors = deposition_cmap(deposition_norm(np.maximum(current, deposition_min)))
            colors[:, 3] = np.where(current > 0, 0.68, 0.0)
            deposition_artist.set_facecolors(colors)
        title.set_text(
            f"GRAL transient plume with all buildings — {times[frame_index]:g} s"
        )
        artists = [scatter, title]
        if deposition_artist is not None:
            artists.append(deposition_artist)
        return tuple(artists)

    animation = FuncAnimation(
        fig, update, frames=len(times), interval=450, blit=False, repeat=True
    )
    animation.save(OUTPUT_GIF, writer=PillowWriter(fps=2))
    plt.close(fig)
    print(f"Saved animation: {OUTPUT_GIF}")
    print(f"Frames: {len(times)}; building cells: {len(building_rows)}; surfaces: {len(polygons)}")
    print(f"Concentration display threshold: {threshold:.3g} g/m³")
    if deposition_max > 0:
        print(f"Cumulative deposition maximum: {deposition_max:.6g} mg/m²/day")
    else:
        print("No nonzero deposition values were found in the GRAL .dep output.")


if __name__ == "__main__":
    main()
