import numpy as np
import math

def _area(area, r_mean, h, name):
    if area is not None:
        return area
    if r_mean is None or h is None:
        raise ValueError(f"Need {name} area or (r_mean and h) to compute it")
    return 2.0 * math.pi * r_mean * h