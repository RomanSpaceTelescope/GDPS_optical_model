"""WFI_CEN pointing for a Roman WFI exposure, from its L2 pointing keywords.

Stand-alone prescription for calculating the WFI_CEN pointing from L2 pointing keywords.

What it gives
-------------
For one exposure, from (ra_v1, dec_v1, pa_v3) and the velocity-aberration scale k:

* the sky position (ra, dec) of the SIAF aperture WFI_CEN (the centre of the WFI field);
* the position angle, East of North, of WFI_CEN's +Y_idl axis on the sky there;
* the scale 1/k for focal-plane angles.

Those three define a *field frame*: a gnomonic (tangent-plane) projection centred on WFI_CEN, with
+y along +Y_idl. ``sky_to_field`` gives a star's field position (x, y) in degrees.

``v2v3_to_field`` gives the same frame from telescope angles (V2, V3), with no attitude at all. For
a star placed on the sky by this prescription the two agree to < 0.1 mas over the field (0.04 mas
measured).

-------------
File: calc_pointing.py
Author: N. Padmanabhan (GRS PIT, Yale University)
"""

import numpy as np

__all__ = [
    "wfi_cen_pointing",
    "sky_to_field",
    "v2v3_to_field",
    "WFI_CEN_INFLIGHT_20261013",
]

ARCSEC = np.pi / (180.0 * 3600.0)  # rad per arcsec

# SIAF WFI_CEN (V2Ref ["], V3Ref ["], V3IdlYAngle [deg], VIdlParity)
WFI_CEN_INFLIGHT_20261013 = {
    "v2_ref": 1686.548,
    "v3_ref": -1014.664,
    "v3_idl_y_angle": -60.14113,
    "parity": -1,
}

# --- small helpers ---------------------------------------------------------------


def _unit(lon_deg, lat_deg):
    """
    Unit vector for (lon, lat) [deg]: (ra, dec), or (V2, V3) / 3600.
    """
    lon, lat = np.deg2rad(lon_deg), np.deg2rad(lat_deg)
    return np.array(
        [np.cos(lon) * np.cos(lat), np.sin(lon) * np.cos(lat), np.sin(lat)]
    )


def _lonlat(u):
    """(
    lon, lat) [deg] of a 3-vector; lon in [0, 360).
    """
    u = np.asarray(u, dtype=float) / np.linalg.norm(u)
    return np.degrees(np.arctan2(u[1], u[0])) % 360.0, np.degrees(
        np.arcsin(u[2])
    )


def _north_east(u):
    """
    Local North and East unit vectors at sky direction u.
    """
    ra, dec = np.deg2rad(_lonlat(u))
    n = np.array(
        [-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)]
    )
    e = np.array([-np.sin(ra), np.cos(ra), 0.0])
    return n, e


def _attitude(ra_v1, dec_v1, pa_v3):
    """
    Attitude matrix M (u_sky = M @ u_body) from the boresight keywords [deg]: columns V1, V2, V3.
    """
    v1 = _unit(ra_v1, dec_v1)
    n, e = _north_east(v1)
    pa = np.deg2rad(pa_v3)
    v3 = np.cos(pa) * n + np.sin(pa) * e
    return np.column_stack([v1, np.cross(v3, v1), v3])


def _body_unit_scaled(v2_arcsec, v3_arcsec, k):
    """
    Body direction of (V2, V3) ["] with its gnomonic offset from V1 multiplied by k.
    """
    b = _unit(v2_arcsec / 3600.0, v3_arcsec / 3600.0)
    out = np.array([1.0, k * b[1] / b[0], k * b[2] / b[0]])
    return out / np.linalg.norm(out)


def _y_idl_tangent(v2_ref, v3_ref, v3_idl_y_angle):
    """
    Tangent of the +Y_idl axis at (V2Ref, V3Ref), body frame (unnormalised):
    t = sin(th) du/dV2 + cos(th) du/dV3, from the SIAF's d(V2, V3)/dy = (sin th, cos th).
    """
    a, b = v2_ref * ARCSEC, v3_ref * ARCSEC
    th = np.deg2rad(v3_idl_y_angle)
    du2 = np.array([-np.sin(a) * np.cos(b), np.cos(a) * np.cos(b), 0.0])
    du3 = np.array([-np.cos(a) * np.sin(b), -np.sin(a) * np.sin(b), np.cos(b)])
    return np.sin(th) * du2 + np.cos(th) * du3


def _gnomonic(u, p0, ty):
    """
    Gnomonic (x, y) [deg] of unit vectors u (3, N) about p0, +y along tangent ty, x = y x p0.
    """
    ty = ty - (ty @ p0) * p0
    ty = ty / np.linalg.norm(ty)
    tx = np.cross(ty, p0)
    w = p0 @ u
    return np.degrees((tx @ u) / w), np.degrees((ty @ u) / w)


# --- the prescription ----------------------------------------------------------------


def wfi_cen_pointing(
    ra_v1,
    dec_v1,
    pa_v3,
    va_scale_factor,
    *,
    v2_ref=WFI_CEN_INFLIGHT_20261013["v2_ref"],
    v3_ref=WFI_CEN_INFLIGHT_20261013["v3_ref"],
    v3_idl_y_angle=WFI_CEN_INFLIGHT_20261013["v3_idl_y_angle"],
    parity=-1,
):
    """Sky position of WFI_CEN and the PA of its +Y_idl axis, from an exposure's V1 keywords.

    Parameters
    ----------
    ra_v1, dec_v1, pa_v3 : float
        [deg] ``meta.pointing`` keywords of the exposure's SCA 2 (WFI02) file: sky position of the
        boresight V1 and the PA (East of North) of +V3 there.
    va_scale_factor : float
        Velocity-aberration scale. Cal 1.2.0: ``meta.velocity_aberration.scale_factor``.
        **Cal 1.0.x: 1.0** (their V1 keywords already carry a rigid de-aberration; see the module
        docstring). Required, so the choice is explicit.
    v2_ref, v3_ref : float
        [arcsec] SIAF WFI_CEN V2Ref, V3Ref. Default: in-flight SIAF 2026-10-13.
    v3_idl_y_angle : float
        [deg] SIAF WFI_CEN V3IdlYAngle (angle from +V3 to +Y_idl, toward +V2).
    parity : int
        SIAF WFI_CEN VIdlParity (+1 or -1). Does not change the outputs; it says that the field
        frame's x runs along parity * X_idl (x = -X_idl for Roman).

    Returns
    -------
    dict with
        ra, dec : [deg] true (catalog-frame) sky position of WFI_CEN.
        pa_idl_y : [deg, E of N, in [0, 360)] PA of WFI_CEN's +Y_idl on the sky at (ra, dec).
        pointing_pa : [deg] what to pass to V. Mehta's ``calculate_fpa_pos`` with focal_pa=0; equal
            to pa_idl_y.
        fpa_scale : 1/k. Multiply the (x, y) from ``calculate_fpa_pos`` by this to get focal-plane
            (apparent) angles.
        k, parity : echoed.

    Steps: attitude M from (ra_v1, dec_v1, pa_v3); WFI_CEN = M @ (its body direction with the offset
    from V1 times k); +Y_idl tangent = M @ (exact body tangent), projected onto the sky plane at
    WFI_CEN; PA from the local North and East.
    """
    if parity not in (1, -1):
        raise ValueError(f"parity must be +1 or -1, got {parity!r}")
    M = _attitude(ra_v1, dec_v1, pa_v3)
    p0 = M @ _body_unit_scaled(v2_ref, v3_ref, va_scale_factor)
    t = M @ _y_idl_tangent(v2_ref, v3_ref, v3_idl_y_angle)
    t = t - (t @ p0) * p0
    n, e = _north_east(p0)
    pa_y = np.degrees(np.arctan2(t @ e, t @ n)) % 360.0
    ra, dec = _lonlat(p0)
    return {
        "target_ra": float(ra),
        "target_dec": float(dec),
        "pa_aperture": float(pa_y),
        "fpa_scale": 1.0 / float(va_scale_factor),
        "va_scale_factor": float(va_scale_factor),
        "parity": int(parity),
    }


def sky_to_field(
    ra, dec, pointing_ra, pointing_dec, pointing_pa, va_scale_factor
):
    """Field-frame position (x, y) [deg] of true sky positions (ra, dec) [deg].

    Gnomonic about WFI_CEN, +y along +Y_idl, x at PA(+Y_idl) + 90 deg, times 1/k.

    NOTE: `pointing_ra`, `pointing_dec`, `pointing_pa` must match the `target_ra`,
    `target_dec`, `pa_aperture` of WFI_CEN.

    In case of a custom pointing_pa, use `wfi_cen_pointing()` to calculate the
    WFI_CEN `target_ra`, `target_dec`, and `pa_aperture` values.
    """
    u = _unit(np.asarray(ra, float), np.asarray(dec, float)).reshape(3, -1)
    p0 = _unit(pointing_ra, pointing_dec)
    n, e = _north_east(p0)
    pa = np.deg2rad(pointing_pa)
    x, y = _gnomonic(u, p0, np.cos(pa) * n + np.sin(pa) * e)
    s = 1.0 / va_scale_factor
    shape = np.shape(ra)
    return (x * s).reshape(shape), (y * s).reshape(shape)


def v2v3_to_field(
    v2,
    v3,
    *,
    v2_ref=WFI_CEN_INFLIGHT_20261013["v2_ref"],
    v3_ref=WFI_CEN_INFLIGHT_20261013["v3_ref"],
    v3_idl_y_angle=WFI_CEN_INFLIGHT_20261013["v3_idl_y_angle"],
):
    """
    Field-frame position (x, y) [deg] of telescope angles (V2, V3) [arcsec], with no attitude.

    Gnomonic about u(V2Ref, V3Ref) in the body frame, +y along the exact +Y_idl tangent, x = y x
    (centre). For a star at telescope angles (V2, V3) in an exposure with velocity aberration scale k,
    this equals ``sky_to_field`` of its true sky position to < 0.1 mas over the field (the k scale about
    V1 and the 1/k about WFI_CEN differ only at higher order in the angles). The gwcs check uses this:
    detector pixel -> (V2, V3) from the file's gwcs -> here, against pixel -> sky -> ``sky_to_field``.
    """
    u = _unit(
        np.asarray(v2, float) / 3600.0, np.asarray(v3, float) / 3600.0
    ).reshape(3, -1)
    p0 = _unit(v2_ref / 3600.0, v3_ref / 3600.0)
    x, y = _gnomonic(u, p0, _y_idl_tangent(v2_ref, v3_ref, v3_idl_y_angle))
    shape = np.shape(v2)
    return x.reshape(shape), y.reshape(shape)
