"""Test script for the Optical Model"""

import pytest
from importlib.resources import files

from roman_gdps_optical_model import RomanOpticalModel

pytest.grism_optical_model_config = str(
    files("roman_gdps_optical_model")
    / "config/Roman_grism_OpticalModel_v0.8.yaml"
)
pytest.prism_optical_model_config = str(
    files("roman_gdps_optical_model")
    / "config/Roman_prism_OpticalModel_v0.8.yaml"
)


@pytest.mark.parametrize(
    "config_file",
    [pytest.grism_optical_model_config],
)
def test_grism_optical_model(config_file, make_plots=False):

    model = RomanOpticalModel(config_file=config_file)
    assert isinstance(model, RomanOpticalModel)

    if make_plots:
        model.plot_quick_look(order="1")
        model.plot_quick_look(order="0")
        model.plot_quick_look(order="2")


@pytest.mark.parametrize(
    "config_file",
    [pytest.prism_optical_model_config],
)
def test_prism_optical_model(config_file, make_plots=False):

    model = RomanOpticalModel(config_file=config_file)
    assert isinstance(model, RomanOpticalModel)

    if make_plots:
        model.plot_quick_look(order="1")
