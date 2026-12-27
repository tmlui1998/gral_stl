"""Convert the project's GUI Buildings.txt polygons to GRAL buildings.dat."""

from pathlib import Path

PROJECT   = Path(__file__).resolve().parent
GEB       = PROJECT / "Computation" / "GRAL.geb"
BUILDINGS = PROJECT / "Computation" / "Buildings.txt"
OUTPUT    = PROJECT / "Computation" / "buildings.dat"

def read_geb(path):
    """Read GRAL.geb's ordered grid values"""
    values = []
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        value = line.split("!", 1)[0].strip()
        if value:
            values.append(value)
    if len(values) < 11:
        raise ValueError(f"Expected at least 11 GRAL.geb values, found {len(values)}")

    dx, dy = float(values[0].split(",")[0]), float(values[1].split(",")[0])
    nx, ny = int(values[3]), int(values[4])
    west, east, south, north = map(float, values[7:11])
    if dx <= 0 or dy <= 0 or nx <= 0 or ny <= 0:
        raise ValueError("Grid spacing and dimensions must be positive")
    return west, east, south, north, dx, dy, nx, ny


def read_buildings(path):
    """Read GUI Buildings.txt values"""
    result = []
    with path.open(encoding="utf-8-sig", newline="") as stream:
        next(stream, None)  # descriptive header
        next(stream, None)  # column header
        for line_no, line in enumerate(stream, start=3):
            if not line.strip():
                continue
            fields = [part.strip() for part in line.rstrip("\r\n").split(",")]
            try:
                height, bottom, vertex_count = float(fields[1]), float(fields[2]), int(fields[4])
                if len(fields) < 5 + 2 * vertex_count:
                    raise ValueError("not enough coordinate fields")
                points = [(float(fields[5 + 2 * k]), float(fields[6 + 2 * k]))
                          for k in range(vertex_count)]
            except (ValueError, IndexError) as exc:
                raise ValueError(f"Invalid Buildings.txt record at line {line_no}: {exc}") from exc
            if len(points) >= 3:
                result.append((height, bottom, float(fields[3]), points))
    return result


def inside_polygon(x, y, points):
    """Cast point-in-polygon test, with boundary points included."""
    inside = False
    j      = len(points) - 1
    for i, (xi, yi) in enumerate(points):
        xj, yj = points[j]
        cross  = (x - xi) * (yj - yi) - (y - yi) * (xj - xi)
        if abs(cross) < 1e-9 and min(xi, xj) - 1e-9 <= x <= max(xi, xj) + 1e-9 \
                and min(yi, yj) - 1e-9 <= y <= max(yi, yj) + 1e-9:
            return True
        if (yi > y) != (yj > y) and x < (xj - xi) * (y - yi) / (yj - yi) + xi:
            inside = not inside
        j = i
    return inside


def convert():
    """Rasterize Buildings.txt polygons into GRAL buildings.dat cells."""
    west, east, south, north, dx, dy, nx, ny = read_geb(GEB)
    buildings = read_buildings(BUILDINGS)

    # Keep only polygons with at least one vertex inside the domain,
    # Index rows are y-major; output coordinates are grid-cell centers.
    heights: dict[tuple[int, int], float] = {}
    for height, bottom, _area, polygon in buildings:
        if not any(west <= x <= east and south <= y <= north for x, y in polygon):
            continue
        # Restrict work to cells touched by this polygon's bounding box.
        min_x = max(0     , int((min(x for x, _ in polygon) - west)  / dx) - 1)
        max_x = min(nx - 1, int((max(x for x, _ in polygon) - west)  / dx) + 1)
        min_y = max(0     , int((min(y for _, y in polygon) - south) / dy) - 1)
        max_y = min(ny - 1, int((max(y for _, y in polygon) - south) / dy) + 1)
        for iy in range(min_y, max_y + 1):
            cy = south + (iy + 0.5) * dy
            for ix in range(min_x, max_x + 1):
                cx = west + (ix + 0.5) * dx
                hits = sum(
                    inside_polygon(cx + sx * dx / 3, cy + sy * dy / 3, polygon)
                    for sx in (-1, 0, 1) for sy in (-1, 0, 1)
                )
                if hits >= 1:
                    # Treats a negative height as absolute elevation; write relative building height.
                    cell_height  = max(0.0, height - bottom)
                    key          = (ix, iy)
                    heights[key] = max(heights.get(key, 0.0), cell_height)

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    with OUTPUT.open("w", encoding="ascii", newline="\n") as stream:
        for (ix, iy), height in sorted(heights.items(), key=lambda item: (item[0][1], item[0][0])):
            x = west  + (ix + 0.5) * dx
            y = south + (iy + 0.5) * dy
            stream.write(f"{x:.3f},{y:.3f},0,{height:.3f}\n")
    return len(heights)


def main():
    """Run the building conversion and report its output path."""
    count = convert()
    print(f"Read {BUILDINGS} and {GEB}")
    print(f"Wrote {count} occupied grid cells to {OUTPUT}")


if __name__ == "__main__":
    main()
