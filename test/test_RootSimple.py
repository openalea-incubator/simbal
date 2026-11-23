from openalea.simbal import RootSimple, simbal_shoot_model
from openalea.simbal.simbal_orchestrator import Wholeplant

def test_computing_N2_fixation_rate():
    plant = Wholeplant()
    plant.root_labile_N_pool = 1.0
    plant.root_labile_C_pool = 1.0
    g = simbal_shoot_model.create_shoot_MTG(number_of_cotyledons=2, number_of_phytomers=0)
    RootSimple.computing_N2_fixation_rate(plant, g)

    assert len(g.property('N2_fixation_rate_C_cost')) == 8
    assert len(g.property('N2_fixation_rate')) == 8
