def calculate_stability_class(wind_speed, cloud_fraction, ssrd):
    """Return the Pasquill stability class from wind, cloud, and radiation."""
    wind      = max(0.0, float(wind_speed))
    cloud     = min(1.0, max(0.0, float(cloud_fraction)))
    radiation = max(0.0, float(ssrd))
    if radiation > 500:
        radiation /= 3600.0

    if radiation > 10:
        if radiation >= 600:
            if wind < 2:
                return 1
            if wind < 3:
                return 2
            if wind < 5:
                return 3
            return 4
        if radiation >= 300:
            if wind < 2:
                return 2
            if wind < 5:
                return 3
            return 4
        if wind < 2:
            return 3
        return 4

    if cloud < 0.4:
        if wind < 2:
            return 6
        if wind < 3:
            return 5
        return 4
    if cloud < 0.7 and wind < 2:
        return 5
    return 4
