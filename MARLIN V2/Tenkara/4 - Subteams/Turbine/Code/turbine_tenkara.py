
import numpy as np
from pint import Quantity
from functools import lru_cache
from pathlib import Path

DATA_DIR = Path(__file__).parents[1] / "Outputs"


@lru_cache(maxsize=None)
def _load_contour(filename: str) -> dict:
    return np.load(DATA_DIR / filename, allow_pickle=True).item()


def _lookup_map(filename: str, x: Quantity, rpm: Quantity,
                x_key: str, map_key: str, x_unit: str) -> Quantity:
    data = _load_contour(filename)

    print(data)

    x = x.to(x_unit).magnitude
    rpm = rpm.to("rpm").magnitude

    x_axis = data[x_key]
    rpm_axis = data["rpm_range"]
    power_map = data[map_key]['power_kW']

    ix = np.abs(x_axis - x).argmin()
    iy = np.abs(rpm_axis - rpm).argmin()

    return Quantity(max(power_map[iy, ix], 0), "kW")


def _lookup_power(filename: str, x: Quantity, rpm: Quantity,
                  x_key: str, map_key: str, x_unit: str) -> Quantity:
    return _lookup_map(filename, x, rpm, x_key, map_key, x_unit)


def get_power_hot(mdot: Quantity, rpm: Quantity) -> Quantity:
    return _lookup_power(
        "H_map_vals.npy", mdot, rpm,
        "m_dot_range", "mapH", "kg/s"
    )


def get_power_cold(pressure: Quantity, rpm: Quantity) -> Quantity:
    return _lookup_power(
        "C_map_vals.npy", pressure, rpm,
        "P01", "mapC", "Pa"
    )


def _lookup_torque(filename: str, x: Quantity, omega: Quantity,
                   x_key: str, map_key: str, x_unit: str) -> Quantity:
    power = _lookup_map(
        filename, x, omega.to("rpm"), x_key, map_key, x_unit
    )

    return (power / omega.to("rad/s")).to("N*m")


def torque_hot_turbine(mdot: Quantity,
                       omega: Quantity) -> Quantity:
    return _lookup_torque(
        "H_map_vals.npy", mdot, omega,
        "m_dot_range", "mapH", "kg/s"
    )


def torque_cold_turbine(pressure: Quantity,
                        omega: Quantity) -> Quantity:
    return _lookup_torque(
        "C_map_vals.npy", pressure, omega,
        "P01", "mapC", "Pa"
    )
