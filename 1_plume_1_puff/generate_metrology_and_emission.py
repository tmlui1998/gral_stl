"""Generate matching GRAL meteorology and point inputs."""
import json
from datetime import datetime, timedelta, timezone
from pathlib import Path
from zoneinfo import ZoneInfo
from nearest_weather_station import main as find_nearest_weather

PROJECT         = Path(__file__).resolve().parent
INPUT_FILE      = PROJECT / "model_inputs.json"
COMPUTATION     = PROJECT / "Computation"
GRAL_GEB        = COMPUTATION / "GRAL.geb"
METTIMESERIES   = COMPUTATION / "mettimeseries.dat"
METEOPGT        = COMPUTATION / "meteopgt.all"
POINT_FILE      = COMPUTATION / "point.dat"
EMISSIONS_TIMESERIES = COMPUTATION / "emissions_timeseries.txt"
METEOPGT_HEADER = "10,0,10"
EMISSIONS_FILE_PATTERN = "emissions[0-9][0-9][0-9].dat"
DEFAULT_STABILITY_CLASS = 4
LOCAL_TIME_ZONE = ZoneInfo("Asia/Dubai")

def load_inputs():
    """Load and validate the model input JSON."""
    inputs = json.loads(INPUT_FILE.read_text(encoding="utf-8"))

    required = (
        "wind_speed_m_s",
        "wind_direction_deg",
        "day",
        "month",
        "year",
        "hour",
        "minute",
        "second",
        "interval_s",
        "duration_s",
        "number_of_emission_sources",
        "emission_sources",
        "particle_deposition",
    )
    missing = [key for key in required if key not in inputs]
    if missing:
        raise ValueError(f"Missing JSON inputs: {', '.join(missing)}")

    sources = inputs["emission_sources"]
    deposition = inputs["particle_deposition"]
    deposition_fields = (
        "f2_5_percent",
        "f10_percent",
        "diameter_pm30_um",
        "density_kg_m3",
        "vdep2_5_m_s",
        "vdep10_m_s",
        "vdep_max_m_s",
        "mode",
    )
    missing = [key for key in deposition_fields if key not in deposition]
    if missing:
        raise ValueError(f"Missing particle_deposition inputs: {', '.join(missing)}")
    if not 0 <= deposition["f2_5_percent"] <= deposition["f10_percent"] <= 100:
        raise ValueError("Particle fractions must satisfy 0 <= F2.5 <= F10 <= 100")
    if deposition["mode"] not in (0, 1, 2):
        raise ValueError("Particle deposition mode must be 0, 1, or 2")

    if inputs["number_of_emission_sources"] != len(sources):
        raise ValueError("number_of_emission_sources must match emission_sources length")
    if not sources:
        raise ValueError("At least one emission source is required")

    interval = int(inputs["interval_s"])
    duration = int(inputs["duration_s"])
    if interval <= 0 or duration <= 0 or duration % interval:
        raise ValueError("duration_s must be a positive multiple of interval_s")

    groups = []
    for index, source in enumerate(sources, start=1):
        for key in (
            "x_m",
            "y_m",
            "z_m",
            "emission_rate_kg_h",
            "exit_velocity_m_s",
            "diameter_m",
            "temperature_k",
            "emissions_at_time_s",
        ):
            if key not in source:
                raise ValueError(f"Source {index} is missing {key}")

        group = int(source.get("source_group", index))
        if group in groups:
            raise ValueError("Each emission source needs a unique source_group")
        groups.append(group)

        for event_time in source["emissions_at_time_s"]:
            event_time = int(event_time)
            if event_time < 0 or event_time >= duration or event_time % interval:
                raise ValueError(
                    f"Source {index} emission time {event_time}s must be within "
                    "the duration and aligned with interval_s"
                )

    inputs["source_groups"] = groups
    return inputs

def get_stability_class(inputs, start_local):
    """Get the site's stability class, falling back to neutral class 4."""
    start_utc = start_local.astimezone(timezone.utc)
    try:
        result = find_nearest_weather(
            float(inputs["wind_speed_m_s"]),
            start_utc.isoformat().replace("+00:00", "Z"),
        )
        stability = int(result.get("stability_class", DEFAULT_STABILITY_CLASS))
        if not 1 <= stability <= 6:
            raise ValueError("Stability class must be between 1 and 6")
        return stability
    except (Exception, SystemExit) as error:
        print(f"Weather lookup unavailable; using stability class 4: {error}")
        return DEFAULT_STABILITY_CLASS

def make_records(inputs):
    """Build matching meteorology and emissions time-series rows."""
    start = datetime(
        int(inputs["year"]),
        int(inputs["month"]),
        int(inputs["day"]),
        int(inputs["hour"]),
        int(inputs["minute"]),
        int(inputs["second"]),
        tzinfo=LOCAL_TIME_ZONE,
    )
    stability = get_stability_class(inputs, start)
    interval  = int(inputs["interval_s"])
    count     = int(inputs["duration_s"]) // interval

    met_rows = []
    pg_rows = []
    emission_rows = []
    groups = inputs["source_groups"]
    emission_events = [
        {int(value) for value in source["emissions_at_time_s"]}
        for source in inputs["emission_sources"]
    ]

    for step in range(count):
        offset = step * interval
        moment = start + timedelta(seconds=offset)
        met_rows.append(
            f"{moment:%d.%m},{moment:%H:%M:%S},"
            f"{float(inputs['wind_speed_m_s']):.1f},"
            f"{float(inputs['wind_direction_deg']):.1f},{stability}"
        )
        pg_rows.append(
            f"{float(inputs['wind_direction_deg']) / 10:.1f},"
            f"{float(inputs['wind_speed_m_s']):.1f},{stability},1"
        )

        factors = ["1" if offset in events else "0" for events in emission_events]
        emission_rows.append(
            f"{moment:%d.%m}\t{moment:%H:%M:%S}\t" + "\t".join(factors)
        )

    return start, stability, met_rows, pg_rows, groups, emission_rows

def make_point_rows(inputs):
    """Format the source and deposition settings for point.dat."""
    deposition = inputs["particle_deposition"]
    rows = [
        "Generated: V2019",
        "x,y,z,PM10[kg/h],--,--,--,exit vel.[m/s],diameter[m],Temp.[K],Source group,"
        "deposition parameters F2.5,F10,DiaMax,Density,VDep2.5,VDep10,VDepMax,Dep_Conc",
    ]
    for index, source in enumerate(inputs["emission_sources"], start=1):
        group = int(source.get("source_group", index))
        rows.append(
            f"{float(source['x_m']):.1f},{float(source['y_m']):.1f},"
            f"{float(source['z_m']):g},{float(source['emission_rate_kg_h']):g},"
            f"0,0,0,{float(source['exit_velocity_m_s']):g},"
            f"{float(source['diameter_m']):g},{float(source['temperature_k']):g},"
            f"{group},{deposition['f2_5_percent']:g},{deposition['f10_percent']:g},"
            f"{deposition['diameter_pm30_um']:g},{deposition['density_kg_m3']:g},"
            f"{deposition['vdep2_5_m_s']:g},{deposition['vdep10_m_s']:g},"
            f"{deposition['vdep_max_m_s']:g},{deposition['mode']}"
        )
    return rows

def write_source_groups(groups):
    """Write the source-group list into GRAL.geb."""
    lines = GRAL_GEB.read_text(encoding="utf-8-sig").splitlines()
    if len(lines) < 7 or "!" not in lines[6]:
        raise ValueError(f"Unexpected source-group line in {GRAL_GEB}")
    comment = lines[6].split("!", 1)[1].strip()
    updated = f"{','.join(map(str, groups))},               !{comment}"
    if lines[6] != updated:
        lines[6] = updated
        GRAL_GEB.write_text("\n".join(lines) + "\n", encoding="ascii")

def write_source_emission_files(source_count):
    """Create one daily emissions file per source and remove extras."""
    rows = "\n".join(f"{hour},1,1" for hour in range(24)) + "\n"
    expected_names = set()

    for source_number in range(1, source_count + 1):
        filename = f"emissions{source_number:03}.dat"
        expected_names.add(filename)
        (COMPUTATION / filename).write_text(rows, encoding="ascii")

    for path in COMPUTATION.glob(EMISSIONS_FILE_PATTERN):
        if path.name not in expected_names:
            path.unlink()

def main():
    """Generate the GRAL meteorology and emission input files."""
    inputs = load_inputs()
    start, stability, met_rows, pg_rows, groups, emission_rows = make_records(inputs)
    point_rows = make_point_rows(inputs)

    COMPUTATION.mkdir(parents=True, exist_ok=True)
    write_source_groups(groups)
    write_source_emission_files(len(inputs["emission_sources"]))
    METTIMESERIES.write_text("\n".join(met_rows) + "\n", encoding="ascii")
    METEOPGT.write_text(
        METEOPGT_HEADER
        + "\nWind direction sector,Wind speed class,stability class, frequency\n"
        + "\n".join(pg_rows)
        + "\n",
        encoding="ascii",
    )
    POINT_FILE.write_text("\n".join(point_rows) + "\n", encoding="ascii")
    EMISSIONS_TIMESERIES.write_text(
        "Day.Month\tHour\t" + "\t".join(str(group) for group in groups) + "\n"
        + "\n".join(emission_rows)
        + "\n",
        encoding="ascii",
    )

    print(f"Wrote {METTIMESERIES}")
    print(f"Wrote {METEOPGT}")
    print(f"Wrote {POINT_FILE}")
    print(f"Wrote {EMISSIONS_TIMESERIES}")

if __name__ == "__main__":
    main()
