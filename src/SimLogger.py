"""Minimal logger used by objective.py; records results in pickle files.

Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
"""
import pickle
from pathlib import Path

class SimLogger:
    @staticmethod
    def logNotes(message):
        print(message)

    @staticmethod
    def saveObj(trialTag, name, obj, objFolder='./data/obj', makeNote=False):
        folder = Path(objFolder)
        folder.mkdir(parents=True, exist_ok=True)
        path = folder / f'{trialTag}_{name}.pkl'
        with open(path, 'wb') as f:
            pickle.dump(obj, f, protocol=pickle.HIGHEST_PROTOCOL)
        if makeNote:
            print(f'Saved {path}')
        return str(path)

class FigLogger:
    pass
