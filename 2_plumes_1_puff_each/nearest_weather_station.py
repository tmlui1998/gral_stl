"""Look up cloud cover and solar radiation from Open-Meteo near a UTC time."""

import json
import math
import urllib.parse
import urllib.request
from datetime import datetime, timedelta, timezone
from pathlib import Path

import geopandas as gpd
from stability_class import calculate_stability_class
from solar_irradiance import estimate_ghi


TIME_TOLERANCE_MINUTES = 360  # allow a model value up to six hours from the requested time
REQUEST_TIMEOUT_SECONDS = 60

PROJECT      = Path(__file__).resolve().parent
GRAL_GEB     = PROJECT / "Computation" / "GRAL.geb"
PROJECT_CRS  = "EPSG:32640"  # GRAL.geb contains coordinates but no CRS identifier
FORECAST_URL = "https://api.open-meteo.com/v1/forecast"
ARCHIVE_URL  = "https://archive-api.open-meteo.com/v1/archive"


def download_weather(url, params):
    """Request and decode one Open-Meteo response."""
    query   = urllib.parse.urlencode(params)
    request = urllib.request.Request(f"{url}?{query}")

    with urllib.request.urlopen(request, timeout=REQUEST_TIMEOUT_SECONDS) as response:
        data = response.read()

    result = json.loads(data)
    if result.get("error"):
        raise ValueError(result.get("reason", "Open-Meteo returned an error"))
    return result

def read_domain_center():
    """Convert the GRAL domain center from EPSG:32640 to latitude/longitude."""
    values = []
    for line in GRAL_GEB.read_text(encoding="utf-8-sig").splitlines():
        value = line.split("!", 1)[0].strip()
        if value:
            values.append(value)
    if len(values) < 11:
        raise ValueError(f"Not enough grid/domain values in {GRAL_GEB}")

    west, east, south, north = map(float, values[7:11])
    center_x = (west + east) / 2
    center_y = (south + north) / 2
    point = gpd.GeoSeries(
        gpd.points_from_xy([center_x], [center_y]), crs=PROJECT_CRS
    ).to_crs("EPSG:4326").iloc[0]
    return point.y, point.x


def get_hourly_values(url, site_lat, site_lon, target):
    """Fetch hourly cloud cover and shortwave radiation around the target time."""
    params = {
        "latitude" : site_lat,
        "longitude": site_lon,
        "hourly"   : "cloud_cover,shortwave_radiation",
        "timezone" : "UTC",
    }

    if url == FORECAST_URL:
        params["past_days"]     = 4
        params["forecast_days"] = 16
    else:
        params["start_date"] = (target.date() - timedelta(days=1)).isoformat()
        params["end_date"]   = (target.date() + timedelta(days=1)).isoformat()

    return download_weather(url, params)


def find_weather_value(target, site_lat, site_lon):
    """Find the closest valid hourly cloud and radiation observation."""
    now = datetime.now(timezone.utc)
    recent_limit = now - timedelta(days=4)

    if target >= recent_limit:
        sources = [(FORECAST_URL, "Open-Meteo forecast")]
        if target <= now:
            sources.append((ARCHIVE_URL, "Open-Meteo historical archive"))
    else:
        sources = [
            (ARCHIVE_URL, "Open-Meteo historical archive"),
            (FORECAST_URL, "Open-Meteo forecast archive"),
        ]

    errors    = []
    tolerance = timedelta(minutes=TIME_TOLERANCE_MINUTES)
    for url, source in sources:
        try:
            result    = get_hourly_values(url, site_lat, site_lon, target)
            hourly    = result.get("hourly", {})
            times     = hourly.get("time", [])
            clouds    = hourly.get("cloud_cover", [])
            radiation = hourly.get("shortwave_radiation", [])

            found = []
            for index, value in enumerate(clouds):
                if value is None:
                    continue
                try:
                    cloud_cover = float(value)
                except (TypeError, ValueError):
                    continue
                if not math.isfinite(cloud_cover) or not 0 <= cloud_cover <= 100:
                    continue

                try:
                    observed = datetime.fromisoformat(times[index].replace("Z", "+00:00"))
                except (IndexError, TypeError, ValueError):
                    continue
                if observed.tzinfo is None:
                    observed = observed.replace(tzinfo=timezone.utc)
                observed = observed.astimezone(timezone.utc)
                if abs(observed - target) > tolerance:
                    continue

                raw_radiation = radiation[index] if index < len(radiation) else None
                try:
                    radiation_w_m2 = float(raw_radiation) if raw_radiation is not None else None
                    if radiation_w_m2 is not None and not math.isfinite(radiation_w_m2):
                        radiation_w_m2 = None
                except (TypeError, ValueError):
                    radiation_w_m2 = None

                found.append((abs(observed - target), observed, cloud_cover, radiation_w_m2))

            if found:
                _, observed, cloud_cover, radiation_w_m2 = min(found, key=lambda row: row[0])
                return observed, cloud_cover, radiation_w_m2, source
        
        except Exception as error:
            errors.append(f"{source}: {error}")

    reason = "; ".join(errors) if errors else "no hourly cloud-cover value within six hours"
    return None, None, None, reason

def neutral_result(reason):
    """Return the neutral stability fallback when cloud cover is unavailable."""
    print(f"Cloud cover unavailable: {reason}. Using neutral stability class 4.")
    return {"cloud_fraction": None, 
            "ssrd"          : None,
            "stability_class": 4,
            "cloud_cover_available": False,
            "reason"        : reason,
            }

def main(wind_speed, input_time):
    """Look up weather and calculate stability for a required UTC timestamp."""
    site_lat, site_lon = read_domain_center()
    target             = datetime.fromisoformat(input_time.replace("Z", "+00:00"))
    if target.tzinfo is None:
        raise ValueError("input_time must include a timezone, preferably Z for UTC")
    target = target.astimezone(timezone.utc)

    observed, cloud_cover, radiation_w_m2, source = find_weather_value(
        target, site_lat, site_lon
    )
    if cloud_cover is None:
        return neutral_result(source)

    cloud_fraction = cloud_cover / 100.0
    if radiation_w_m2 is None:
        radiation_w_m2 = estimate_ghi(site_lat, site_lon, target)
        ssrd_source    = "Haurwitz clear-sky estimate"
    else:
        ssrd_source    = f"{source} shortwave radiation"

    # The stability function accepts hourly accumulated radiation (J/m²).
    ssrd = max(0.0, radiation_w_m2) * 3600.0
    stability_class = calculate_stability_class(wind_speed, cloud_fraction, ssrd)
    
    return {
        "data_source"       : source,
        "grid_latitude"     : site_lat,
        "grid_longitude"    : site_lon,
        "requested_time_utc": target.isoformat(),
        "observed_time_utc" : observed.isoformat(),
        "cloud_cover_percent": cloud_cover,
        "cloud_fraction"    : cloud_fraction,
        "cloud_cover_available": True,
        "wind_speed_m_s"    : wind_speed,
        "ssrd"              : ssrd,
        "ssrd_source"       : ssrd_source,
        "stability_class"   : stability_class,
    }
