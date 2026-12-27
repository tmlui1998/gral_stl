"""Convert transient GRAL compressed results into the NPZ input for npz_to_glb.py.

Run after GRAL has written one numbered .grz file per transient weather
situation. GRAL must be in transient mode and use compressed result output.
Only the seven load-critical NPZ keys are written.
"""

import re
import zipfile
from datetime import datetime
from pathlib import Path

import numpy as np


PROJECT = Path(__file__).resolve().parent
COMPUTATION = PROJECT / "Computation"
GRAL_GEB = COMPUTATION / "GRAL.geb"
GRAL_IN = COMPUTATION / "in.dat"
METTIMESERIES = COMPUTATION / "mettimeseries.dat"
OUTPUT_NPZ = COMPUTATION / "gral_timeseries.npz"
DEPOSITION_NPZ = COMPUTATION / "gral_deposition_timeseries.npz"

# GRAL slice heights are above local ground. Add the STL frame's ground Z
# offset to put them in the same absolute Z frame as the STL. The current
# Testing run uses flat ground at Z=0, so its correct offset is zero.
GROUND_Z_OFFSET_M = 0.0

CONCENTRATION_UG_TO_G = 1e-6


def read_values(path):
    values = []
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        value = line.split("!", 1)[0].strip()
        if value:
            values.append(value)
    return values


def read_grid():
    values = read_values(GRAL_GEB)
    if len(values) < 11:
        raise ValueError(f"Not enough grid values in {GRAL_GEB}")

    dx, dy = float(values[0]), float(values[1])
    nx, ny = int(values[3]), int(values[4])
    west, east, south, north = map(float, values[7:11])

    if dx <= 0 or dy <= 0 or nx <= 0 or ny <= 0:
        raise ValueError("GRAL grid sizes and cell counts must be positive")
    if not np.isclose(west + nx * dx, east, atol=1e-4):
        raise ValueError("GRAL.geb X bounds do not match X cell count and cell size")
    if not np.isclose(south + ny * dy, north, atol=1e-4):
        raise ValueError("GRAL.geb Y bounds do not match Y cell count and cell size")

    x_edges = west + np.arange(nx + 1, dtype=np.float64) * dx
    y_edges = south + np.arange(ny + 1, dtype=np.float64) * dy
    return dx, dy, nx, ny, west, south, x_edges, y_edges


def read_gral_output_settings():
    values = read_values(GRAL_IN)
    if len(values) < 15:
        raise ValueError(f"Unexpectedly short GRAL input file: {GRAL_IN}")
    if values[2].split()[0] != "0":
        raise ValueError("GRAL must be in transient mode (in.dat line 3 is 0)")
    if values[14].strip().lower() != "compressed":
        raise ValueError("GRAL must use compressed output (in.dat line 15 is compressed)")

    heights = []
    for item in values[9].split(","):
        item = item.strip()
        if item:
            heights.append(float(item))
    if not heights:
        raise ValueError("No horizontal concentration slices found in in.dat line 10")

    return np.asarray(heights, dtype=np.float64) + GROUND_Z_OFFSET_M


def read_times():
    times = []
    current_year = 2000
    previous_day = None
    first_time = None

    for line_number, line in enumerate(METTIMESERIES.read_text(encoding="utf-8-sig").splitlines(), 1):
        row = line.strip().split(",")
        if len(row) < 2:
            continue
        try:
            day, month = map(int, row[0].strip().split("."))
            hour, minute, second = map(int, row[1].strip().split(":"))
        except ValueError as error:
            raise ValueError(f"Bad timestamp on line {line_number} of {METTIMESERIES}") from error

        current_day = (month, day)
        if previous_day is not None and current_day < previous_day:
            current_year += 1
        previous_day = current_day

        moment = datetime(current_year, month, day, hour, minute, second)
        if first_time is None:
            first_time = moment
        times.append((moment - first_time).total_seconds())

    if not times:
        raise ValueError(f"No timestamps found in {METTIMESERIES}")
    return np.asarray(times, dtype=np.float64)


def grz_level_index(member_name, stem, level_count):
    match = re.fullmatch(rf"{re.escape(stem)}-(\d+)\.con", member_name, re.IGNORECASE)
    if not match:
        return None

    # The hundreds digit identifies the vertical slice; the last two digits
    # identify the source group (for example 101 is slice 1, group 1).
    code = int(match.group(1))
    level = code // 100 - 1
    group = code % 100
    if group < 1 or not 0 <= level < level_count:
        raise ValueError(f"Unrecognized GRAL concentration slice name: {member_name}")
    return level, group


def fill_slice(array, member_data, nx, ny, west, south, dx, dy, member_name):
    if len(member_data) < 4 or (len(member_data) - 4) % 12:
        raise ValueError(f"Unexpected binary record length in {member_name}")
    if int.from_bytes(member_data[:4], "little", signed=True) != -1:
        raise ValueError(f"Unexpected GRAL sparse-grid header in {member_name}")

    records = np.frombuffer(
        member_data,
        dtype=np.dtype([("x", "<i4"), ("y", "<i4"), ("value", "<f4")]),
        offset=4,
    )
    if not len(records):
        return

    # GRAL stores projected/local cell-centre coordinates, followed by µg/m³.
    x = records["x"].astype(np.float64)
    y = records["y"].astype(np.float64)
    ix = np.rint((x - west) / dx - 0.5).astype(np.int64)
    iy = np.rint((y - south) / dy - 0.5).astype(np.int64)

    if np.any(ix < 0) or np.any(ix >= nx) or np.any(iy < 0) or np.any(iy >= ny):
        raise ValueError(f"GRAL cell coordinate falls outside GRAL.geb bounds in {member_name}")

    array[iy, ix] += records["value"].astype(np.float32) * CONCENTRATION_UG_TO_G


def fill_deposition(array, member_data, nx, ny, west, south, dx, dy, member_name):
    """Decode a GRAL .dep stream into one Y,X grid."""
    header = int.from_bytes(member_data[:4], "little", signed=True) if len(member_data) >= 4 else None
    if header == -1:
        if (len(member_data) - 4) % 12:
            raise ValueError(f"Unexpected sparse deposition record length in {member_name}")
        if len(member_data) == 4:
            return
        records = np.frombuffer(
            member_data,
            dtype=np.dtype([("x", "<i4"), ("y", "<i4"), ("value", "<f4")]),
            offset=4,
        )
        ix = np.rint((records["x"].astype(np.float64) - west) / dx - 0.5).astype(np.int64)
        iy = np.rint((records["y"].astype(np.float64) - south) / dy - 0.5).astype(np.int64)
        if np.any(ix < 0) or np.any(ix >= nx) or np.any(iy < 0) or np.any(iy >= ny):
            raise ValueError(f"Deposition cell falls outside GRAL grid in {member_name}")
        array[iy, ix] += records["value"]
        return
    if len(member_data) < 24:
        raise ValueError(f"Unexpected deposition record length in {member_name}")

    header, origin_x, origin_y = np.frombuffer(member_data, dtype="<i4", count=3)
    dx, dy = np.frombuffer(member_data, dtype="<f4", count=2, offset=12)
    if header != -2:
        raise ValueError(f"Unsupported GRAL deposition header {header} in {member_name}")
    if not np.isfinite(dx) or not np.isfinite(dy) or dx <= 0 or dy <= 0:
        raise ValueError(f"Invalid deposition grid cell size in {member_name}")

    # GRAL writes consecutive records as (run length, 1-based X index,
    # 1-based starting Y index, then run-length float values), ending at -1.
    offset = 20
    while offset + 4 <= len(member_data):
        count = int.from_bytes(member_data[offset:offset + 4], "little", signed=True)
        offset += 4
        if count == -1:
            break
        if count <= 0 or offset + 8 + count * 4 > len(member_data):
            raise ValueError(f"Malformed deposition run in {member_name}")
        ix, iy = np.frombuffer(member_data, dtype="<i4", count=2, offset=offset)
        offset += 8
        values = np.frombuffer(member_data, dtype="<f4", count=count, offset=offset)
        offset += count * 4
        ix -= 1
        iy -= 1
        if ix < 0 or ix >= nx or iy < 0 or iy + count > ny:
            raise ValueError(f"Deposition cell falls outside GRAL grid in {member_name}")
        array[iy:iy + count, ix] += values
    else:
        raise ValueError(f"Deposition stream has no end marker in {member_name}")


def read_deposition_grz(path, deposition, west, south, dx, dy):
    stem = path.stem
    with zipfile.ZipFile(path) as archive:
        found = False
        for member in archive.namelist():
            match = re.fullmatch(rf"{re.escape(stem)}-(\d+)\.dep", member, re.IGNORECASE)
            if not match:
                continue
            found = True
            fill_deposition(deposition, archive.read(member), deposition.shape[1],
                            deposition.shape[0], west, south, dx, dy, member)
        return found


def read_grz(path, c, time_index, z_levels, nx, ny, west, south, dx, dy):
    stem = path.stem
    with zipfile.ZipFile(path) as archive:
        seen_slices = set()
        for member in archive.namelist():
            item = grz_level_index(member, stem, len(z_levels))
            if item is None:
                continue
            level, group = item
            slice_group = (level, group)
            if slice_group in seen_slices:
                raise ValueError(
                    f"Duplicate GRAL level {level + 1}, group {group} in {path.name}"
                )
            seen_slices.add(slice_group)
            fill_slice(
                c[time_index, level], archive.read(member),
                nx, ny, west, south, dx, dy, member,
            )

        if not seen_slices:
            raise ValueError(f"No concentration slice records found in {path}")


def main():
    dx, dy, nx, ny, west, south, x_edges, y_edges = read_grid()
    z_levels = read_gral_output_settings()
    met_times = read_times()

    grz_files = sorted(
        COMPUTATION.glob("*.grz"),
        key=lambda path: int(path.stem) if path.stem.isdigit() else -1,
    )
    if not grz_files:
        raise FileNotFoundError(f"No numbered GRAL .grz files found in {COMPUTATION}")
    if any(not path.stem.isdigit() for path in grz_files):
        raise ValueError("GRAL .grz filenames must be numbered, such as 00001.grz")

    matched_files = []
    weather_indices = []
    skipped_files = []
    for path in grz_files:
        weather_index = int(path.stem) - 1
        if 0 <= weather_index < len(met_times):
            matched_files.append(path)
            weather_indices.append(weather_index)
        else:
            skipped_files.append(path.name)

    if not matched_files:
        raise ValueError("No .grz file numbers match rows in mettimeseries.dat")
    if skipped_files:
        print(
            f"Skipping {len(skipped_files)} stale .grz file(s) with no "
            "matching mettimeseries.dat row: " + ", ".join(skipped_files)
        )
    grz_files = matched_files

    c = np.zeros((len(grz_files), len(z_levels), ny, nx), dtype=np.float32)
    deposition_by_time = np.zeros((len(grz_files), ny, nx), dtype=np.float32)
    times_s = np.asarray([met_times[index] for index in weather_indices], dtype=np.float64)

    for time_index, path in enumerate(grz_files):
        read_grz(path, c, time_index, z_levels, nx, ny, west, south, dx, dy)
        read_deposition_grz(path, deposition_by_time[time_index], west, south, dx, dy)

    # Each GRAL output interval contains its own deposited amount. The video
    # displays the running total on the ground.
    deposition = np.cumsum(deposition_by_time, axis=0, dtype=np.float32)

    np.savez_compressed(
        OUTPUT_NPZ,
        C=c,
        z_levels_m=z_levels,
        dx=np.asarray(dx, dtype=np.float64),
        dy=np.asarray(dy, dtype=np.float64),
        times_s=times_s,
        x_edges_m=x_edges,
        y_edges_m=y_edges,
    )
    np.savez_compressed(
        DEPOSITION_NPZ,
        deposition_mg_m2_day=deposition,
        times_s=times_s,
        dx=np.asarray(dx, dtype=np.float64),
        dy=np.asarray(dy, dtype=np.float64),
        x_edges_m=x_edges,
        y_edges_m=y_edges,
    )
    print(f"Wrote {OUTPUT_NPZ}")
    print(f"Wrote {DEPOSITION_NPZ}; deposition max: {float(deposition.max()):.6g} mg/m²/day")
    print(f"C shape: {c.shape}; timestamps: {len(times_s)}")


if __name__ == "__main__":
    main()
