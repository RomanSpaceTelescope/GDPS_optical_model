"""
Roman GDPS Optical Model
Utilities for the main GDPS optical model codebase

File: optical_model_utils.py
Author: Vihang Mehta (SSC @ IPAC)
"""

import warnings
import numpy as np
import pandas as pd

from matplotlib.patches import Rectangle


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
        old_format=False,
    ):
        ### Basic parameters
        self.naxis1 = naxis1
        self.naxis2 = naxis2
        self.crpix1 = crpix1
        self.crpix2 = crpix2
        self.pos_angle_detector = pos_angle_detector
        self.pixel_scale = pixel_scale
        self.plate_scale = plate_scale
        self.xy_centers = xy_centers

        self.old_format = old_format

        if isinstance(self.xy_centers, dict):
            ### Convert the dictionary of (x,y) centers to a table
            self.sca_list = np.array(
                sorted(list(self.xy_centers.keys())),
                dtype=int,
            )
            self.xy_centers_tbl = pd.DataFrame(
                self.xy_centers, index=["x", "y"]
            ).T
        elif isinstance(self.xy_centers, pd.DataFrame):
            self.sca_list = self.xy_centers.index.to_numpy()
            self.xy_centers_tbl = self.xy_centers
        else:
            raise Exception("Provide xy_centers as a dict or pd.Dataframe")

        ### Define the Polygons for each SCA
        self.sca_polygons = self.define_sca_polygons()

    def get_sca_center(self, sca):
        """
        Returns the center(s) for given SCAs
        """
        xcen = self.xy_centers_tbl.loc[sca, "x"]
        ycen = self.xy_centers_tbl.loc[sca, "y"]
        if len(np.atleast_1d(sca)) > 1:
            return xcen.to_numpy(), ycen.to_numpy()
        else:
            return xcen, ycen

    def define_sca_polygons(
        self, lw=2, facecolor="none", edgecolor="k", alpha=0.9, zorder=10
    ):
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

    def get_pa_rotation(self, pa):
        """
        Returns the rotation matrix for given rotation pa
        Units are in 'deg'
        """
        # on-sky PA to focal plane coordinate system
        theta = np.deg2rad(pa - 60)
        return np.array(
            [
                [np.cos(theta), -np.sin(theta)],
                [np.sin(theta), np.cos(theta)],
            ]
        )

    def calculate_fpa_pos_old(
        self, ra, dec, pointing_ra, pointing_dec, pointing_pa
    ):
        """
        Returns the FPA (x,y) position for given ra, dec and pointing
        The pointing_pa is defined as the orientation angle of the L2 image
        relative to the on-sky north-up, east-left WCS
        Units are in 'deg'

        NOTE: This is a first implementation of this function. There are
        some improvements to be made to ensure proper functionality at
        higher declinations (particularly near the poles) and also for
        Roman's large FoV.

        Function now deprecated; see `calculate_fpa_pos` for the updated implementation.
        """
        ra, dec = np.atleast_1d(ra), np.atleast_1d(dec)

        dx = (ra - pointing_ra) * np.cos(np.deg2rad(dec))
        dy = dec - pointing_dec
        xy = np.vstack([dx, dy])

        rot_matrix = self.get_pa_rotation(pa=pointing_pa)
        xy = rot_matrix @ xy

        xfpa = xy[0, :]
        yfpa = xy[1, :]

        return xfpa, yfpa

    def calculate_fpa_pos(self, ra, dec, pointing_ra, pointing_dec, pointing_pa=0.0, focal_pa=-60.0):
        """
        Project (ra, dec) onto a tangent plane at a reference pointing.

        Uses the gnomonic (tangent-plane) projection with an optional
        position-angle rotation and focal plane rotation.

        Parameters
        ----------
        ra, dec : array_like
            Right ascension and declination of the source(s) in degrees.
        pointing_ra, pointing_dec : float
            Reference point (field center) in degrees.
        pointing_pa : float, optional
            Position angle in degrees, measured East of North (default 0).
        focal_pa : float, optional
            Physical orientation of the focal plane coordinate system in
            degrees, measured East of North relative to the telescope
            (default -60).  For example, -60 means the focal plane axes
            are rotated 60° West of the telescope's V3 axis.  The total
            sky orientation is PA + focal_pa; the code applies the inverse
            rotation -(PA + focal_pa) to transform sky coordinates into
            the focal plane frame.

        Returns
        -------
        x, y : ndarray
            Focal-plane coordinates in degrees.  With PA=0 and focal_pa=0,
            x points East and y points North.
        """
        # Convert everything to radians
        ra_rad = np.deg2rad(np.asarray(ra, dtype=float))
        dec_rad = np.deg2rad(np.asarray(dec, dtype=float))
        ra0 = np.deg2rad(pointing_ra)
        dec0 = np.deg2rad(pointing_dec)
        pa = np.deg2rad(-(pointing_pa + focal_pa))

        # ------------------------------------------------------------------
        # Step 1 + 2a: Shift RA so the reference point is at RA = 0,
        # then convert to 3D Cartesian coordinates on the unit sphere.
        # ------------------------------------------------------------------
        da = ra_rad - ra0  # relative RA
        cos_dec = np.cos(dec_rad)
        x = cos_dec * np.cos(da)
        y = cos_dec * np.sin(da)
        z = np.sin(dec_rad)

        # ------------------------------------------------------------------
        # Step 2b: Rotate about the y-axis by angle = dec0 - pi/2
        # to bring the reference point (which is now at dec=dec0, RA=0)
        # to the North Pole.
        #
        # The rotation angle is  theta_y = dec0 - pi/2, so:
        #   cos(theta_y) =  cos(dec0 - pi/2) =  sin(dec0)
        #   sin(theta_y) =  sin(dec0 - pi/2) = -cos(dec0)
        # ------------------------------------------------------------------
        sin_dec0 = np.sin(dec0)
        cos_dec0 = np.cos(dec0)

        # Apply R_y(dec0 - pi/2):
        #   x' =  cos(theta_y) * x + sin(theta_y) * z =  sin(dec0)*x - cos(dec0)*z
        #   y' =  y                                     (unchanged)
        #   z' = -sin(theta_y) * x + cos(theta_y) * z =  cos(dec0)*x + sin(dec0)*z
        xr = sin_dec0 * x - cos_dec0 * z
        yr = y
        zr = cos_dec0 * x + sin_dec0 * z

        # ------------------------------------------------------------------
        # Step 3: Gnomonic projection onto the tangent plane at the pole.
        # The y-axis rotation leaves yr pointing East, and xr points -Dec.
        # So to get xi=East, eta=North:
        #   xi  =  yr / zr   (East)
        #   eta = -xr / zr   (North)
        # ------------------------------------------------------------------
        xi = yr / zr
        eta = -xr / zr

        # ------------------------------------------------------------------
        # Step 4: Rotate by -(PA + focal_pa).
        # The FPA is oriented at (PA + focal_pa) on the sky. To transform
        # from sky to FPA, we apply the inverse: -(PA + focal_pa).
        # The matrix [cos, sin; -sin, cos] rotates N toward E for positive
        # angles.
        # ------------------------------------------------------------------
        cos_pa = np.cos(pa)
        sin_pa = np.sin(pa)
        x_out = cos_pa * xi + sin_pa * eta
        y_out = -sin_pa * xi + cos_pa * eta

        # Convert from radians to degrees
        return np.rad2deg(x_out), np.rad2deg(y_out)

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

        for i in range(len(xmpa)):
            if sca_match[i] == 0:
                warnings.warn("No matching SCA; returning closest one.")
                xdist = np.abs(xmpa[i] - self.xy_centers_tbl["x"].to_numpy())
                sca_column = self.sca_list[np.argsort(xdist)[:3]]
                ydist = np.abs(
                    ympa[i]
                    - self.xy_centers_tbl.loc[sca_column, "y"].to_numpy()
                )
                sca_match[i] = sca_column[np.argmin(ydist)]

        return sca_match if len(xmpa) > 1 else sca_match[0]

    def convert_sca_to_mpa(self, xsca, ysca, sca):
        """
        Returns MPA position [mm] for reference position in the SCA [pixel]
        Input: xsca, ysca are source position, in px, in detector plane (SCA)
        Output: xmpa, ympa are source position, in mm, in focal plane (MPA)
        """
        if self.old_format:
            dx = xsca - self.crpix1
        else:
            dx = (xsca - self.crpix1) * -1
        dy = ysca - self.crpix2

        # Rotation terms might be needed here
        xoff = dx / self.plate_scale
        yoff = dy / self.plate_scale

        xcen, ycen = self.get_sca_center(sca=sca)
        xmpa = xoff + xcen
        ympa = yoff + ycen

        return xmpa, ympa

    def convert_mpa_to_sca(self, xmpa, ympa, sca=None):
        """
        Returns SCA position [pixel] for reference position in the MPA [mm]
        Input: xmpa, ympa are source position, in px, in detector plane (SCA)
        Output: xfpa, yfpa are source position, in deg, in focal plane (FPA)
        """
        if sca is None:
            sca = self.match_pos_to_sca(xmpa=xmpa, ympa=ympa)

        xcen, ycen = self.get_sca_center(sca=sca)
        xoff = xmpa - xcen
        yoff = ympa - ycen

        # Rotation terms might be needed here
        xrot = xoff * self.plate_scale
        yrot = yoff * self.plate_scale

        if self.old_format:
            xsca = xrot + self.crpix1
        else:
            xsca = -xrot + self.crpix1
        ysca = yrot + self.crpix2

        return xsca, ysca

    def convert_sca_to_fpa(self, xsca, ysca, sca):
        """
        Returns FPA position [degree] for reference position in the SCA [px]
        Input: xsca, ysca are source position, in px, in detector plane (SCA)
        Output: xfpa, yfpa are source position, in deg, in focal plane (FPA)
        """
        if self.old_format:
            dx = xsca - self.crpix1
        else:
            dx = (xsca - self.crpix1) * -1
        dy = ysca - self.crpix2

        xcen, ycen = self.get_sca_center(sca=sca)
        xfpa = (xcen * self.plate_scale + dx) * self.pixel_scale / 3600
        yfpa = (ycen * self.plate_scale + dy) * self.pixel_scale / 3600

        return xfpa, yfpa

    def convert_fpa_to_sca(self, xfpa, yfpa, sca=None):
        """
        Returns SCA position [pixel] for reference position in the FPA [degree]
        Input: xfpa, yfpa are source position, in deg, in focal plane (FPA)
        Output: xsca, ysca are source position, in px, in detector plane (SCA)
        """
        if sca is None:
            xmpa, ympa = self.convert_fpa_to_mpa(xfpa=xfpa, yfpa=yfpa)
            sca = self.match_pos_to_sca(xmpa=xmpa, ympa=ympa)

        xcen, ycen = self.get_sca_center(sca=sca)
        dx = (xfpa * 3600 / self.pixel_scale) - (xcen * self.plate_scale)
        dy = (yfpa * 3600 / self.pixel_scale) - (ycen * self.plate_scale)

        if self.old_format:
            xsca = dx + self.crpix1
        else:
            xsca = -dx + self.crpix1
        ysca = dy + self.crpix2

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
