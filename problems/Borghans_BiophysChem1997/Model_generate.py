"""
Model builder. Outputs go to antimony_models/{MODEL_NAME}/ and generated/{MODEL_NAME}/.
"""
import AntiGen_paths

from pyantigen.generate.pyantigen import PyAntiGen
from antimony_modules.Calcium.ip3_calcium_oscillator_Borghans_BiophysChem1997 import CalciumOscillator_Borghans_BiophysChem1997, Observables_Borghans_BiophysChem1997


def generate_antimony_model(Isotopes=['']):
    MODEL_NAME = AntiGen_paths.MODEL_NAME
    model = PyAntiGen(name=MODEL_NAME, isotopes=Isotopes)
    CalciumOscillator_Borghans_BiophysChem1997(model)
    Observables_Borghans_BiophysChem1997(model)

    print(f"Reactions generated: {model.counter}")
    print(f"Rules generated: {len(model.rules)}")

    model.generate(__file__, model_name=MODEL_NAME)


def update_antimony_model():
    generate_antimony_model([''])


if __name__ == "__main__":
    update_antimony_model()
