import numpy as np
import pint
from functools import lru_cache
from pathlib import Path

ureg = pint.UnitRegistry()

DATA_DIR = Path(__file__).parent / "data"

@lru_cache(maxsize=None)
def _load_contour(filename: str) -> np.ndarray:
    return np.load(DATA_DIR / filename)


def _lookup_power(filename: str, x: pint.Quantity, rpm: pint.Quantity,
                  x_unit: str) -> pint.Quantity:
    data = _load_contour(filename)

    x = x.to(x_unit).magnitude
    rpm = rpm.to("rpm").magnitude

    x_axis = data[0, 1:]
    rpm_axis = data[1:, 0]
    power = data[1:, 1:]

    ix = np.abs(x_axis - x).argmin()
    iy = np.abs(rpm_axis - rpm).argmin()

    return power[iy, ix] * ureg.kW


def get_power_hot(mdot: pint.Quantity, rpm: pint.Quantity) -> pint.Quantity:
    return _lookup_power("power_hot.npy", mdot, rpm, "kg/s")


def get_power_cold(pressure: pint.Quantity, rpm: pint.Quantity) -> pint.Quantity:
    return _lookup_power("power_cold.npy", pressure, rpm, "Pa")