# GDPS Optical Model
This repository serves the WFI grism and prism optical model as it is defined for the SSC Grism/prism Data Processing System (GDPS) pipeline. This information is derived using Roman TVAC2 data (also available via [RST_WFI_optical_model](https://github.com/RomanSpaceTelescope/RST_WFI_optical_model)) but is packaged in the specific format required by the GDPS pipeline.

## Important Notes
- This is a non-public beta test which is open through access to this private git repo.
- Data and software here provide representative interfaces and performance but should not be used in publications without approval from the GDPS team at SSC (IPAC).
- This codebase will be made public in the long term after all functionality has been throughly vetted and adequately refined.

This codebase was developed as part of the Roman Science Support Center (SSC) at IPAC, Caltech.

## Installation
You can install this package with `pip` as follows:

    git clone git@github.com:RomanSpaceTelescope/GDPS_optical_model.git
    cd GDPS_optical_model/
    pip install .

## Coordinate Systems
The GDPS optical model uses three coordinate systems:
- FPA: the focal plane coordinates defined in `degrees` from the WFI_CEN position
- MPA: the detector plane coordinates defined in `mm`
- SCA: the detector chip coordinates defined in `px`

<img src="docs/roman_gdps_coord_sys.png" width="600"/>

## Utility tools

The `RomanDetectorCoordinates` class available in the utilities (and also available under the main optical model class as `RomanOpticalModel.coords`) provides several helper functions to handle the Roman detector systems. For example, it has built-in tools to handle the conversion between the various coordinate systems.
- SCA<-->FPA: `convert_fpa_to_sca`, `convert_sca_to_fpa`
- SCA<-->MPA: `convert_mpa_to_sca`, `convert_sca_to_mpa`
- MPA<-->FPA: `convert_mpa_to_fpa`, `convert_fpa_to_mpa`

## Basic Usage
A notebook showing a working demo is included under `GDPS_optical_model/notebooks` but the basic use case is outlined below.

You can load the grism and prism config files available in the `gdps_optical_model/config` directory as follows:

    from roman_gdps_optical_model import RomanOpticalModel
    model = RomanOpticalModel(config_file="Roman_grism_OpticalModel_v0.8.yaml")

For a given on-sky source position (`src_ra`,`src_dec`) and a defined target WFI_CEN pointing (`ptg_ra`, `ptg_dec`, `ptg_pa`), the corresponding spectral trace information can be calculated as follows:

    fpa_x, fpa_y = model.coords.calculate_fpa_pos(
        ra=src_ra,
        dec=src_dec,
        pointing_ra=ptg_ra,
        pointing_dec=ptg_dec,
        pointing_pa=ptg_pa,
    )
    trace_info = model.get_beam_trace(xref_fpa=fpa_x, yref_fpa=fpa_y)

<!-- ***Important note***: The `calculate_fpa_pos()` function is being improved to properly handle the calculations at high declinations and also for the large FoV of Roman. -->

Note that `PA` of 60 degrees here translates to the WFI footprint being oriented North-up (see [this RDox page](https://roman-docs.stsci.edu/data-handbook/wfi-data-levels-and-products/coordinate-systems) for more info).

Users can also define a spatial width for their sources using a `width` argument. For higher order spectral traces, use the `order` argument in `get_beam_trace()`.

### Important NOTE about wavelength grid/resolution
By default the wavelength grid (`wl_grid`) is set to use 20 grid points equally spaced spanning the full wavelength range of the corresponding optical element defined in microns [$\mu$ m]. However, a user can ***override*** this setting by defining their own grid. To do this, set the `model.wl_grid` attribute to your desired value before computing the spectral trace solution.

## Spectral trace information
The dictionary returned by `get_beam_trace()` contains the following information:
- General information:
    - `optical_element`: _user-defined_ optical element (grism/prism)
    - `order`: _user-defined_ spectral order
    - `width`: _user-defined_ width of the source
    - `sca`: detector ID containing the reference source
- Input (reference) source position defined in each coordinate system: `ref_pos_sca` [px], `ref_pos_mpa` [mm], `ref_pos_fpa` [deg]
- Spectral trace position at the _reference wavelength_ defined in each coordinate system: `ref_trace_sca` [px], `ref_trace_mpa` [mm], `ref_trace_fpa`[deg]
- **Spectral trace information** defined in each coordinate system:
    - `trace_sca_x`, `trace_sca_y` [px]
    - `trace_mpa_x`, `trace_mpa_y` [mm]
    - `trace_fpa_x`, `trace_fpa_y` [deg]
    - `trace_wvl` gives the corresponding wavelength (_user-defined_)

    Note: these are returned as $M \times N$ arrays, where $N$ is the length of the wavelength array (`model.wl_grid`) and $M$ is the _user-defined_ `width` parameter
- Spectral trace coefficients `crv` (spectral curvature) and `ids` (inverse dispersion solution) evaluated at the reference source position; used internally for GDPS

---

If you have any questions, please reach out to V. Mehta and/or G. Walth (SSC @ IPAC).
