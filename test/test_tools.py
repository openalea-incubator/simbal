from pathlib import Path

import openalea.simbal.simbal_parameters as param

from openalea.mtg import MTG
from openalea.simbal.tools import (loading_parameters_from_file, leaf_insertion_angle_evolution, circle_coordinates)


def test_load_parameters_from_file():

    BASE_DIR = Path(__file__).resolve().parent
    parameters_filepath = BASE_DIR / "data" / "simbal_parameters.xlsx"
    outputs_path = BASE_DIR / "data" / "outputs"

    parameters = loading_parameters_from_file(parameters_filepath = parameters_filepath, outputs_path=outputs_path)

    assert parameters['simulation_period_in_days'] == 60

def test_leaf_insertion_angle_evolution():
    g = MTG()
    id_base = g.add_component(g.root, label='leaf', thermal_time_since_emergence = 24. * 60. * 60.)
    leaf = g.node(id_base)
    leaf.type = "leaf"
    angle = leaf_insertion_angle_evolution(leaf)
    assert angle == 6.44

def test_circle_coordinates():
    x,y,z = circle_coordinates(x_center=0.5, y_center=0.5, z_center=0.5)
    assert x[0] == 1.5
    assert x[1] == 0.5
    assert x[2] == 0.5