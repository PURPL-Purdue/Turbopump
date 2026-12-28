"""
BladeGeometry state
Author: Amanjyoti Mridha
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Literal, Optional, Tuple
from enum import Enum

import numpy as np
import json

@dataclass
class BladeGeometry:
    # 2D blade geometry
    bx: float # axial chord
    pitch: float # pitch (for blade passage)
    te_thickness: float # trailing edge thickness
    A_t: float # throat area (technically exit area)
    A_int_t: Optional[float] = None # internal throat area (if supersonic geometry)
    x_upper: list[float] = field(default_factory=list)
    x_lower: list[float] = field(default_factory=list)
    y_upper: list[float] = field(default_factory=list)
    y_lower: list[float] = field(default_factory=list)

    def __str__(self):
        val = f"BladeGeometry:\n"
        val += f"  len x_upper: {len(self.x_upper) if self.x_upper is not None else 0}\n"
        val += f"  len x_lower: {len(self.x_lower) if self.x_lower is not None else 0}\n"
        val += f"  len y_upper: {len(self.y_upper) if self.y_upper is not None else 0}\n"
        val += f"  len y_lower: {len(self.y_lower) if self.y_lower is not None else 0}\n"
        val += f"  max thickness: {self.get_max_thickness() if self.get_max_thickness() is not None else 'N/A'}\n"
        return val

    def get_thickness_distribution(self) -> Optional[np.ndarray]:
        if self.x_upper is None or self.x_lower is None or self.y_upper is None or self.y_lower is None:
            return None
        if len(self.x_upper) != len(self.x_lower) or len(self.y_upper) != len(self.y_lower):
            raise ValueError("Upper and lower surface arrays must have the same length.")
        thickness = np.abs(np.interp(self.x_upper, self.x_lower, self.y_lower) - self.y_upper)
        return thickness

    def get_max_thickness(self) -> Optional[float]:
        thickness_distribution = self.get_thickness_distribution()
        if thickness_distribution is None:
            return None
        return np.max(thickness_distribution)

    def to_json(self)->str:
        if self.x_upper is None or self.x_lower is None or self.y_upper is None or self.y_lower is None:
            raise ValueError("Blade geometry data is incomplete.")
        else:
            data = {
                "x_upper": self.x_upper,
                "x_lower": self.x_lower,
                "y_upper": self.y_upper,
                "y_lower": self.y_lower,
                "A_t": self.A_t,
                "A_int_t": self.A_int_t
            }
            return json.dumps(data, indent=4)

    def get_profile_shared_x(self, flip=False):
        xu, yu = np.asarray(self.x_upper), np.asarray(self.y_upper)
        xl, yl = np.asarray(self.x_lower), np.asarray(self.y_lower)

        # LE overhang: upper extends farther upstream
        if xu.min() < xl.min():
            min_idx = np.argmin(xu)
            mask = np.zeros_like(xu, dtype=bool)    
            mask[:min_idx] = True

            x_over, y_over = xu[mask], yu[mask]
            xl = np.concatenate((x_over, xl))
            yl = np.concatenate((y_over, yl))

            xu, yu = xu[~mask], yu[~mask]

        # TE overhang: upper extends farther downstream
        if xu.max() > xl.max():
            max_idx = np.argmax(xu)
            mask = np.zeros_like(xu, dtype=bool)
            mask[max_idx:] = True

            x_over, y_over = xu[mask], yu[mask]
            xl = np.concatenate((xl, x_over))
            yl = np.concatenate((yl, y_over))

            mask = np.zeros_like(xu, dtype=bool)
            mask[max_idx + 1:] = True
            xu, yu = xu[~mask], yu[~mask]

        def unique_surface(x, y):
            x_unique, inverse = np.unique(x, return_inverse=True)
            y_unique = np.array([
                np.mean(y[inverse == i])
                for i in range(len(x_unique))
            ])
            return x_unique, y_unique

        xu, yu = unique_surface(xu, yu)
        xl, yl = unique_surface(xl, yl)

        # Shared x coordinates
        x = np.unique(np.concatenate((xu, xl)))

        y_lower = np.interp(x, xl, yl)
        y_upper = np.interp(x, xu, yu)

        if flip:
            y_lower = -y_lower
            y_upper = -y_upper

        return x, y_lower, y_upper