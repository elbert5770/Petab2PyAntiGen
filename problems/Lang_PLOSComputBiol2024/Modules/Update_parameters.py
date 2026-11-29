# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# The one condition (wt) sets nothing but the initial amounts, which come from parameters (Update_opt_parameters.py).
from .Update_opt_parameters import update_opt_Lang


def update_Lang(r, replicate):
    update_opt_Lang(r, replicate, {})
