from datetime import datetime, timezone
import math

def estimate_ghi(latitude, longitude, time):
    """Estimate clear-sky global horizontal irradiance in W/m² with the Haurwitz model."""
    if time.tzinfo is None:
        raise ValueError("when must include a timezone")
    time = time.astimezone(timezone.utc)
    day  = time.timetuple().tm_yday
    hour = time.hour + time.minute / 60 + time.second / 3600

    # Approximate solar declination and equation of time (minutes).
    gamma = 2 * math.pi / 365 * (day - 1 + (hour - 12) / 24)
    equation_of_time = 229.18 * (0.000075 + 
                                 0.001868 * math.cos(gamma) - 
                                 0.032077 * math.sin(gamma) - 
                                 0.014615 * math.cos(2 * gamma) - 
                                 0.040849 * math.sin(2 * gamma)
                                 )
    declination = (0.006918 - 
                   0.399912 * math.cos(gamma) + 
                   0.070257 * math.sin(gamma) - 
                   0.006758 * math.cos(2 * gamma) + 
                   0.000907 * math.sin(2 * gamma) - 
                   0.002697 * math.cos(3 * gamma) + 
                   0.00148 * math.sin(3 * gamma)
                   )

    solar_minutes = hour * 60 + equation_of_time + 4 * longitude
    hour_angle    = math.radians(solar_minutes / 4 - 180)
    lat           = math.radians(latitude)
    cos_zenith = (math.sin(lat) * math.sin(declination) + 
                  math.cos(lat) * math.cos(declination) * math.cos(hour_angle)
                  )
    if cos_zenith <= 0:
        return 0.0

    return 1098.0 * cos_zenith * math.exp(-0.059 / cos_zenith)
