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

def test_root_initializing():
    # Remark at this stage 24 11 26 RootSimple have fct from rhizodep.model as import
    # and in orchestrator these fct are called

    plant = Wholeplant()

    root_g = RootSimple.initiate_mtg(initial_segment_length=0.0005, initial_apex_length=0.001)
    RootSimple.update_distance_from_tip(root_g)
    # We update the surfaces and volumes of each root element:
    RootSimple.update_surfaces_and_volumes(root_g)
    # We adjust the properties of the whole root system according to whole root MTG:
    root_g_properties = RootSimple.summing_and_possibly_homogenizing(root_g)
    plant.root_struct_mass = root_g_properties["total_living_root_struct_mass"]
    # We calculate the total exchange surface of the root system:
    RootSimple.updating_exchange_surface(plant, root_g)

    assert root_g.property('exchange_surface')[1] > 0.0
