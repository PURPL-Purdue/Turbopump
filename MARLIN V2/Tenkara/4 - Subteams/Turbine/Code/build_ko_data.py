import pickle
from pathlib import Path
from turbine_design.dependancy.lossinterp import LossInterp

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data" / "KackerOkapuu"
OUTPUT_FILE = DATA_DIR / "kackerokapuu.pkl"

def build_interpolators():
    return {
        "Fig01_beta0": LossInterp("Fig01_beta0.csv", xlabel="Pitch/Chord", ylabel="Yp", clabel="alpha2", path=DATA_DIR),
        "Fig02": LossInterp("Fig02_beta=alpha2.csv", xlabel="Pitch/Chord", ylabel="Yp", clabel="alpha2", path=DATA_DIR),
        "Fig04": LossInterp("Fig04_tmax_c.csv", xlabel="beta1+beta2", ylabel="tmax/c", path=DATA_DIR),
        "Fig05": LossInterp("Fig05_stagger.csv", xlabel="beta1", ylabel="stagger", clabel="beta2", path=DATA_DIR),
        "Fig08_K1": LossInterp("Fig08_K1.csv", xlabel="M2", ylabel="K1", path=DATA_DIR),
        "Fig09_K2": LossInterp("Fig09_K2.csv", xlabel="M1/M2", ylabel="K2", path=DATA_DIR),
        "Fig14_Axial_Entry": LossInterp("Fig14_axial_entry_nozzle.csv", xlabel="t/o", ylabel="delta phi tet 2", path=DATA_DIR),
        "Fig14_Impulse": LossInterp("Fig14_impulse_blading.csv", xlabel="t/o", ylabel="delta phi tet 2", path=DATA_DIR)
    }

def make_ko_pkl():
    interpolators = build_interpolators()
    
    for name, interp in interpolators.items():
        interp.plot()   

    with OUTPUT_FILE.open("wb") as f:
        pickle.dump(interpolators, f, protocol=pickle.HIGHEST_PROTOCOL)

    print(f"Saved {len(interpolators)} interpolators to {OUTPUT_FILE}") 

if __name__ == "__main__":
    make_ko_pkl()