from collections.abc import Sequence, Callable
from numpy.typing import NDArray
import numpy as np

_Scalar = float
_Num = float | NDArray[np.float64]
_Func = Callable[..., _Num]
_FuncAny = Callable[..., any]