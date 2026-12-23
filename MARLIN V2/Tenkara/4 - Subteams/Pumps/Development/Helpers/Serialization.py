import pickle
from pathlib import Path

def GetObjectPath(name: str) -> Path:
	return Path(__file__).resolve().parents[2] / 'Outputs' / f'{name}.pkl'

def SaveObject(obj, name: str):
	"""Serialize obj to Outputs/<name>.pkl. Read it back with LoadObject."""
	path = GetObjectPath(name)
	with open(path, 'wb') as f:
		pickle.dump(obj, f)
	print(f'Saved to {path}')

def LoadObject(name: str):
	"""
		Object saved by SaveObject in Outputs/<name>.pkl. Development/ must be on sys.path, for the object's classes.
		Unpickling can run code, so only load files you trust
	"""
	with open(GetObjectPath(name), 'rb') as f:
		return pickle.load(f)
