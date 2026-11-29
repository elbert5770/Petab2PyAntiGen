"""
Model builder. Outputs go to antimony_models/{MODEL_NAME}/ and generated/{MODEL_NAME}/.
"""
import AntiGen_paths

from pyantigen.generate.pyantigen import PyAntiGen
from antimony_modules.Oncology.oncolytic_virus_Liu_IFACPapersOnLine2025 import (
    OncolyticVirus_Liu_IFACPapersOnLine2025, Observables_Liu_IFACPapersOnLine2025)


def generate_antimony_model(Isotopes=['']):
    MODEL_NAME = AntiGen_paths.MODEL_NAME
    model = PyAntiGen(name=MODEL_NAME, isotopes=Isotopes)
    OncolyticVirus_Liu_IFACPapersOnLine2025(model)
    Observables_Liu_IFACPapersOnLine2025(model)

    print(f"Reactions generated: {model.counter}")
    print(f"Rules generated: {len(model.rules)}")

    model.generate(__file__, model_name=MODEL_NAME)


def update_antimony_model():
    generate_antimony_model([''])


if __name__ == "__main__":
    update_antimony_model()
