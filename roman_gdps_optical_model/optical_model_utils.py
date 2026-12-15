"""
Roman GDPS Optical Model
Utilities for the main GDPS optical model codebase

File: optical_model_utils.py
Author: Vihang Mehta (SSC @ IPAC)
"""

import warnings
import numpy as np

from numpy.polynomial.polynomial import polyval2d
from matplotlib.patches import Rectangle
from .calc_pointing import sky_to_field


class RomanDetectorCoordinates:
    """
    Helper class to handle all the coordinate transformations for WFI
    """

    def __init__(
        self,
        naxis1,
        naxis2,
        crpix1,
        crpix2,
        pos_angle_detector,
        pixel_scale,
        plate_scale,
        xy_centers,
        chip_distortion=None,
    ):  # pylint: disable=too-many-positional-arguments
        ### Basic parameters
        self.naxis1 = naxis1
        self.naxis2 = naxis2
        self.crpix1 = crpix1
        self.crpix2 = crpix2
        self.pos_angle_detector = pos_angle_detector
        self.pixel_scale = pixel_scale
        self.plate_scale = plate_scale
        self.xy_centers = xy_centers
        self.chip_distortion = chip_distortion

        if not isinstance(self.xy_centers, dict):
            raise Exception("Provide xy_centers as a dict.")
        self.sca_list = np.array(list(self.xy_centers.keys()))

        ### Define the Polygons for each SCA
        self.sca_polygons = self.define_sca_polygons()

    def get_sca_center(self, sca):
        """
        Returns the center(s) for given SCAs
        """
        if np.ndim(sca) == 0:
            return self.xy_centers[sca][0], self.xy_centers[sca][1]
        xcen = np.array([self.xy_centers[s][0] for s in sca])
        ycen = np.array([self.xy_centers[s][1] for s in sca])
        return xcen, ycen

    def define_sca_polygons(
        self, lw=2, facecolor="none", edgecolor="k", alpha=0.9, zorder=10
    ):  # pylint: disable=too-many-positional-arguments
        """
        Defines the SCA locations on the MPA (in mm) and their sizes (in pix)
        """
        sca_polygons = {}
        for sca in self.sca_list:

            xy_cen = self.get_sca_center(sca=sca)
            xy_vrt = np.array(xy_cen) - (
                self.crpix1 / self.plate_scale,
                self.crpix2 / self.plate_scale,
            )
            dx = self.naxis1 / self.plate_scale
            dy = self.naxis2 / self.plate_scale

            sca_polygons[sca] = Rectangle(
                xy_vrt,
                dx,
                dy,
                angle=self.pos_angle_detector,
                rotation_point="center",
                lw=lw,
                facecolor=facecolor,
                edgecolor=edgecolor,
                alpha=alpha,
                zorder=zorder,
            )
        return sca_polygons

    def calculate_fpa_pos(
        self, ra, dec, pointing_ra, pointing_dec, pointing_pa, va_scale_factor
    ):
        """
        Calculates the FPA (Focal Plane Array) position for a given sky coordinate (RA, Dec)
        based on the pointing information and velocity aberration scale factor.

        Parameters
        ----------
        ra : float
            Right Ascension of the target in degrees.
        dec : float
            Declination of the target in degrees.
        pointing_ra : float
            RA of the pointing in degrees.
        pointing_dec : float
            Dec of the pointing in degrees.
        pointing_pa : float
            Position angle of the pointing in degrees.
        va_scale_factor : float
            Velocity aberration scale factor from meta.velocity_aberration.scale_factor.

        Returns
        -------
        tuple
            FPA coordinates (x, y) in the detector plane.
        """

        return sky_to_field(
            ra=ra,
            dec=dec,
            pointing_ra=pointing_ra,
            pointing_dec=pointing_dec,
            pointing_pa=pointing_pa,
            va_scale_factor=va_scale_factor,
        )

    def match_pos_to_sca(self, xmpa, ympa):
        """
        Returns matching SCA in which the given point(s) lie
        Units are in 'mm'
        """
        xmpa, ympa = np.atleast_1d(xmpa), np.atleast_1d(ympa)
        pos = np.array([xmpa, ympa]).T
        cond = np.array(
            [
                self.sca_polygons[sca].contains_points(
                    self.sca_polygons[sca].get_data_transform().transform(pos)
                )
                for sca in self.sca_list
            ],
            dtype=bool,
        )
        j, i = np.where(cond)

        sca_match = np.zeros(len(xmpa), dtype=int)
        sca_match[i] = self.sca_list[j]

        xcens = np.array([self.xy_centers[sca][0] for sca in self.sca_list])
        for i in range(len(xmpa)):
            if sca_match[i] == 0:
                warnings.warn("No matching SCA; returning closest one.")
                xdist = np.abs(xmpa[i] - xcens)
                sca_column = self.sca_list[np.argsort(xdist)[:3]]
                ycens = np.array(
                    [self.xy_centers[sca][1] for sca in sca_column]
                )
                ydist = np.abs(ympa[i] - ycens)
                sca_match[i] = sca_column[np.argmin(ydist)]

        return sca_match if len(xmpa) > 1 else sca_match[0]

    def get_valid_pix_for_chip_distortions(self, xsca, ysca, margin=1000):

        return (
            (-margin < xsca)
            & (xsca < self.naxis1 + margin)
            & (-margin < ysca)
            & (ysca < self.naxis2 + margin)
        )

    def apply_chip_distortion(self, xsca, ysca, sca):
        """
        Returns the distorted SCA position [pixel] for a given reference position
        in the SCA [pixel]
        Input: xsca, ysca are pre-flight SCA position, in px, in detector plane (SCA)
        Output: xsca_dist, ysca_dist are the distorted in-flight SCA position, in px
        """
        if (
            (self.chip_distortion is not None)
            and ("xdist_ij_coeff" in self.chip_distortion[sca])
            and ("ydist_ij_coeff" in self.chip_distortion[sca])
        ):
            ### Use the 2D polynomial distortion coefficients, if available
            xsca, ysca = np.atleast_1d(xsca), np.atleast_1d(ysca)
            xsca_dist = np.zeros(xsca.shape) * np.nan
            ysca_dist = np.zeros(ysca.shape) * np.nan
            cond = self.get_valid_pix_for_chip_distortions(xsca=xsca, ysca=ysca)
            xsca_dist[cond] = (
                polyval2d(
                    (xsca[cond] - self.crpix1) / self.naxis1,
                    (ysca[cond] - self.crpix2) / self.naxis2,
                    self.chip_distortion[sca]["xdist_ij_coeff"],
                )
                * self.naxis1
                + self.crpix1
            )
            ysca_dist[cond] = (
                polyval2d(
                    (xsca[cond] - self.crpix1) / self.naxis1,
                    (ysca[cond] - self.crpix2) / self.naxis2,
                    self.chip_distortion[sca]["ydist_ij_coeff"],
                )
                * self.naxis2
                + self.crpix2
            )
        elif (
            (self.chip_distortion is not None)
            and ("Aff_coeff" in self.chip_distortion[sca])
            and ("dpx_coeff" in self.chip_distortion[sca])
        ):
            ### Use the Affine distortion coefficients, if available
            xsca_dist, ysca_dist = chip_affine(
                xsca,
                ysca,
                aff=np.array(self.chip_distortion[sca]["Aff_coeff"]),
                d_px=np.array(self.chip_distortion[sca]["dpx_coeff"]),
                crpix=self.crpix1,
            )
        else:
            warnings.warn(
                f"No distortion coefficients found for SCA {sca}. Returning input positions."
            )
            xsca_dist, ysca_dist = xsca, ysca

        return xsca_dist, ysca_dist

    def remove_chip_distortion(self, xsca, ysca, sca):
        """
        Returns the undistorted SCA position [pixel] for a given distorted position
        in the SCA [pixel]
        Input: xsca, ysca are distorted SCA position, in px, in detector plane (SCA)
        Output: xsca_undist, ysca_undist are the undistorted pre-flight SCA position, in px
        """
        if (
            (self.chip_distortion is not None)
            and ("xdist_inv_ij_coeff" in self.chip_distortion[sca])
            and ("ydist_inv_ij_coeff" in self.chip_distortion[sca])
        ):
            ### Use the 2D polynomial distortion coefficients, if available
            xsca, ysca = np.atleast_1d(xsca), np.atleast_1d(ysca)
            xsca_undist = np.zeros(xsca.shape) * np.nan
            ysca_undist = np.zeros(ysca.shape) * np.nan
            cond = self.get_valid_pix_for_chip_distortions(xsca=xsca, ysca=ysca)
            xsca_undist[cond] = (
                polyval2d(
                    (xsca[cond] - self.crpix1) / self.naxis1,
                    (ysca[cond] - self.crpix2) / self.naxis2,
                    self.chip_distortion[sca]["xdist_inv_ij_coeff"],
                )
                * self.naxis1
                + self.crpix1
            )
            ysca_undist[cond] = (
                polyval2d(
                    (xsca[cond] - self.crpix1) / self.naxis1,
                    (ysca[cond] - self.crpix2) / self.naxis2,
                    self.chip_distortion[sca]["ydist_inv_ij_coeff"],
                )
                * self.naxis2
                + self.crpix2
            )
        elif (
            (self.chip_distortion is not None)
            and ("Aff_coeff" in self.chip_distortion[sca])
            and ("dpx_coeff" in self.chip_distortion[sca])
        ):
            ### Use the Affine distortion coefficients, if available
            xsca_undist, ysca_undist = chip_affine_inverse(
                xsca,
                ysca,
                aff=np.array(self.chip_distortion[sca]["Aff_coeff"]),
                d_px=np.array(self.chip_distortion[sca]["dpx_coeff"]),
                crpix=self.crpix1,
            )
        else:
            warnings.warn(
                f"No distortion coefficients found for SCA {sca}. Returning input positions."
            )
            xsca_undist, ysca_undist = xsca, ysca

        return xsca_undist, ysca_undist

    def convert_sca_to_mpa(self, xsca, ysca, sca, distortion=True):
        """
        Returns MPA position [mm] for reference position in the SCA [pixel]
        Input: xsca, ysca are source position, in px, in detector plane (SCA)
        Output: xmpa, ympa are source position, in mm, in focal plane (MPA)
        """
        if distortion:
            xsca, ysca = self.remove_chip_distortion(
                xsca=xsca, ysca=ysca, sca=sca
            )

        dx = (xsca - self.crpix1) * -1
        dy = ysca - self.crpix2

        xoff = dx / self.plate_scale
        yoff = dy / self.plate_scale

        xcen, ycen = self.get_sca_center(sca=sca)
        xmpa = xoff + xcen
        ympa = yoff + ycen

        return xmpa, ympa

    def convert_mpa_to_sca(self, xmpa, ympa, sca, distortion=True):
        """
        Returns SCA position [pixel] for reference position in the MPA [mm]
        Input: xmpa, ympa are source position, in px, in detector plane (SCA)
        Output: xfpa, yfpa are source position, in deg, in focal plane (FPA)
        """
        xcen, ycen = self.get_sca_center(sca=sca)
        xoff = xmpa - xcen
        yoff = ympa - ycen

        xrot = xoff * self.plate_scale
        yrot = yoff * self.plate_scale

        xsca = -xrot + self.crpix1
        ysca = yrot + self.crpix2

        if distortion:
            xsca, ysca = self.apply_chip_distortion(
                xsca=xsca, ysca=ysca, sca=sca
            )

        return xsca, ysca

    def convert_sca_to_fpa(self, xsca, ysca, sca, distortion=True):
        """
        Returns FPA position [degree] for reference position in the SCA [px]
        Input: xsca, ysca are source position, in px, in detector plane (SCA)
        Output: xfpa, yfpa are source position, in deg, in focal plane (FPA)
        """
        if distortion:
            xsca, ysca = self.remove_chip_distortion(
                xsca=xsca, ysca=ysca, sca=sca
            )

        dx = (xsca - self.crpix1) * -1
        dy = ysca - self.crpix2

        xcen, ycen = self.get_sca_center(sca=sca)
        xfpa = (xcen * self.plate_scale + dx) * self.pixel_scale / 3600
        yfpa = (ycen * self.plate_scale + dy) * self.pixel_scale / 3600

        return xfpa, yfpa

    def convert_fpa_to_sca(self, xfpa, yfpa, sca, distortion=True):
        """
        Returns SCA position [pixel] for reference position in the FPA [degree]
        Input: xfpa, yfpa are source position, in deg, in focal plane (FPA)
        Output: xsca, ysca are source position, in px, in detector plane (SCA)
        """
        xcen, ycen = self.get_sca_center(sca=sca)
        dx = (xfpa * 3600 / self.pixel_scale) - (xcen * self.plate_scale)
        dy = (yfpa * 3600 / self.pixel_scale) - (ycen * self.plate_scale)

        xsca = -dx + self.crpix1
        ysca = dy + self.crpix2

        if distortion:
            xsca, ysca = self.apply_chip_distortion(
                xsca=xsca, ysca=ysca, sca=sca
            )

        return xsca, ysca

    def convert_fpa_to_mpa(self, xfpa, yfpa):

        xmpa = xfpa * 3600 / self.pixel_scale / self.plate_scale
        ympa = yfpa * 3600 / self.pixel_scale / self.plate_scale

        return xmpa, ympa

    def convert_mpa_to_fpa(self, xmpa, ympa):

        xfpa = xmpa * self.plate_scale * self.pixel_scale / 3600
        yfpa = ympa * self.plate_scale * self.pixel_scale / 3600

        return xfpa, yfpa

    def generate_xyfpa_grid(self, npts, custom_slice=None):
        """
        Utility function to generate a grid of (x,y) in FPA coords
        """
        xref_fpa, yref_fpa, ref_sca = [], [], []
        for sca in self.sca_list:

            xref, yref = np.mgrid[
                0 : self.naxis1 : npts * 1j,
                0 : self.naxis2 : npts * 1j,
            ]

            if custom_slice is not None:
                xref = xref[custom_slice, custom_slice]
                yref = yref[custom_slice, custom_slice]

            xyref_fpa = self.convert_sca_to_fpa(
                xsca=xref.ravel(),
                ysca=yref.ravel(),
                sca=sca,
            )
            xref_fpa = np.concatenate([xref_fpa, xyref_fpa[0]])
            yref_fpa = np.concatenate([yref_fpa, xyref_fpa[1]])
            ref_sca = np.concatenate([ref_sca, [sca] * len(xyref_fpa[0])])

        return xref_fpa, yref_fpa, ref_sca


def transform_wl(wl, wl_reference, kind, inverse=False):
    """
    Helper function to transform the wllengths for use in the optical model
    """
    if kind == "linear":
        if not inverse:
            return wl - wl_reference
        else:
            return wl + wl_reference
    elif kind == "log":
        if not inverse:
            return np.log10(wl / wl_reference)
        else:
            return 10**wl * wl_reference
    else:
        raise Exception("Invalid kind provided: choose from 'linear' or 'log'.")


def chip_affine(x, y, aff, d_px, crpix):
    """
    Affine transformation
    """
    u, v = x - crpix, y - crpix
    return (
        crpix + aff[0, 0] * u + aff[0, 1] * v + d_px[0],
        crpix + aff[1, 0] * u + aff[1, 1] * v + d_px[1],
    )


def chip_affine_inverse(x, y, aff, d_px, crpix):
    """
    Inverse affine transformation
    """
    u, v = x - crpix - d_px[0], y - crpix - d_px[1]
    det = aff[0, 0] * aff[1, 1] - aff[0, 1] * aff[1, 0]
    return (
        crpix + (aff[1, 1] * u - aff[0, 1] * v) / det,
        crpix + (-aff[1, 0] * u + aff[0, 0] * v) / det,
    )
