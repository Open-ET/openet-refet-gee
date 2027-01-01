import math
import warnings

import ee

from . import calcs


def lazy_property(fn):
    """Decorator that makes a property lazy-evaluated

    https://stevenloria.com/lazy-properties/
    """
    attr_name = '_lazy_' + fn.__name__

    @property
    def _lazy_property(self):
        if not hasattr(self, attr_name):
            setattr(self, attr_name, fn(self))
        return getattr(self, attr_name)

    return _lazy_property


class Hourly():
    def __init__(
            self,
            tmean,
            ea,
            rs,
            uz,
            zw,
            elev,
            lat,
            lon,
            doy,
            time,
            method='asce',
            time_start=None,
    ):
        """ASCE Hourly Standardized Reference Evapotranspiration (ET)

        .. warning:: Cloudiness fraction at night is not being computed per [1]_

        Arguments
        ---------
        tmean : ee.Image
            Average hourly temperature [C].
        ea : ee.Image
            Actual vapor pressure [kPa].
        rs : ee.Image
            Shortwave solar radiation [MJ m-2 h-1].
        uz : ee.Image
            Wind speed [m s-1].
        zw : ee.Number
            Wind speed measurement/estimated height [m].
        elev : ee.Image or ee.Number
            Elevation [m]
        lat : ee.Image or ee.Number
            Latitude [degrees]
        lon : ee.Image or ee.Number
            Longitude [degrees].
        doy : ee.Number
            Day of year.
        time : ee.Number
            UTC hour at start of time period.
        method : {'asce' (default), 'refet'}, optional
            Specifies which calculation method to use.
            * 'asce' -- Calculations will follow ASCE-EWRI 2005 [1].
            * 'refet' -- Calculations will follow RefET software.
        time_start : ee.Number, int, or None, optional
            Timestamp to set as the 'system:time_start' property on output
            images (the default is None).  If None, will be read from the
            'system:time_start' property of `tmean`.

        Raises
        ------
        ValueError
            If 'method' parameter is invalid.

        Notes
        -----
        Divide solar radiation values by 0.0036 to convert MJ m-2 h-1 to W m-2.
        Latitude & longitude units are degrees, not radians.

        References
        ----------
        .. [1] ASCE-EWRI (2005). The ASCE standardized reference evapotranspiration
            equation. ASCE-EWRI Standardization of Reference Evapotranspiration
            Task Committee Rep., ASCE Reston, Va.

        """

        if time_start is not None:
            self.time_start = time_start
        else:
            self.time_start = ee.Image(tmean).get('system:time_start')

        self.tmean = tmean
        self.ea = ea
        self.rs = rs
        self.uz = uz
        self.zw = zw
        self.elev = elev
        self.lat = lat
        self.lon = lon
        self.doy = doy
        self.time = time

        # Convert latitude & longitude to radians
        self.lat = self.lat.multiply(math.pi / 180)
        self.lon = self.lon.multiply(math.pi / 180)

        # To match standardized form, psy is calculated from elevation based pair
        self.pair = calcs.air_pressure(self.elev, method=method)

        # Psychrometric constant (Eq. 35)
        self.psy = self.pair.multiply(0.000665)

        self.es = calcs.sat_vapor_pressure(self.tmean)
        self.es_slope = calcs.es_slope(self.tmean, method)

        # Vapor pressure deficit
        self.vpd = calcs.vpd(es=self.es, ea=self.ea)
        # self.vpd = self.es.subtract(self.ea)

        # Extraterrestrial radiation
        time_mid = self.time.add(0.5)
        self.ra = calcs.ra_hourly(lat=self.lat, lon=self.lon, doy=self.doy, time_mid=time_mid, method=method)

        # Clear sky solar radiation
        if method.lower() == 'asce':
            self.rso = calcs.rso_simple(ra=self.ra, elev=self.elev)
        elif method.lower() == 'refet':
            self.rso = calcs.rso_hourly(
                ea=self.ea, pair=self.pair, ra=self.ra, doy=self.doy,
                time_mid=time_mid, lat=self.lat, lon=self.lon, method=method,
            )
        else:
            raise ValueError('method must be "asce" or "refet"')

        # Cloudiness fraction
        # Intentionally not using time_mid to match Beta value in IN2 file
        # In IN2, "Beta" is computed for the start of the time period,
        #   but "SinBeta" is computed for the midpoint.
        # Beta (not SinBeta) is used for clamping fcd.
        self.fcd = calcs.fcd_hourly(
            rs=self.rs, rso=self.rso, doy=self.doy, time_mid=self.time,
            lat=self.lat, lon=self.lon, method=method,
        )

        # Net long-wave radiation
        self.rnl = calcs.rnl_hourly(tmean=self.tmean, ea=self.ea, fcd=self.fcd)

        # Net radiation
        self.rn = calcs.rn(self.rs, self.rnl)

        # Wind speed
        self.u2 = calcs.wind_height_adjust(uz=self.uz, zw=self.zw)

    def etsz(self, surface):
        """Standardized reference ET

        Parameters
        ----------
        surface : {'alfalfa', 'etr', 'tall', 'grass', 'eto', 'short'}
            Reference surface type.

        Returns
        -------
        ee.Image

        """
        if surface.lower() in ['alfalfa', 'etr', 'tall']:
            return self.etr
        elif surface.lower() in ['grass', 'eto', 'short']:
            return self.eto
        else:
            raise ValueError('unsupported surface type: {}'.format(surface))

    @lazy_property
    def eto(self):
        """Short (grass) reference surface"""
        return ee.Image(
            self._etsz(cn=37.0, cd_day=0.24, cd_night=0.96, g_rn_day=0.1, g_rn_night=0.5)
            .rename(['eto']).set('system:time_start', self.time_start)
        )

    @lazy_property
    def etr(self):
        """Tall (alfalfa) reference surface"""
        return ee.Image(
            self._etsz(cn=66.0, cd_day=0.25, cd_night=1.7, g_rn_day=0.04, g_rn_night=0.2)
            .rename(['etr']).set('system:time_start', self.time_start)
        )

    def _etsz(self, cn, cd_day, cd_night, g_rn_day, g_rn_night):
        """Hourly reference ET (Eq. 1)

        Parameters
        ----------
        cn : float or ee.Number
            Numerator constant for reference surface [K mm s3 Mg-1 h-1].
        cd_day : float or ee.Number
            Daytime denominator constant for reference surface [s m-1].
        cd_night : float or ee.Number
            Nighttime denominator constant for reference surface [s m-1].
        g_rn_day : float or ee.Number
            Daytime ratio of soil heat flux to net radiation (G / Rn).
        g_rn_night : float or ee.Number
            Nighttime ratio of soil heat flux to net radiation (G / Rn).

        Returns
        -------
        etsz : ee.Image
            Standardized reference ET [mm].

        """
        # Adjust coefficients for daytime/nighttime
        # Nighttime is defined as when Rn < 0 (pg 44)
        cd = self.rn.multiply(0).add(cd_day).where(self.rn.lt(0), cd_night)
        g_rn = self.rn.multiply(0).add(g_rn_day).where(self.rn.lt(0), g_rn_night)

        # Soil heat flux (Eqs. 65 and 66)
        g = self.rn.multiply(g_rn)

        return (
            self.tmean.add(273).pow(-1)
            .multiply(self.u2).multiply(self.vpd).multiply(cn).multiply(self.psy)
            .add(self.es_slope.multiply(self.rn.subtract(g)).multiply(0.408))
            .divide(self.u2.multiply(cd).add(1).multiply(self.psy).add(self.es_slope))
        )
        # # CGM - Intentionally leaving expression form of calculation here for reference
        # return self.tmean.expression(
        #     '((0.408 * es_slope * (rn - g)) + (psy * cn * u2 * vpd / (tmean + 273))) / '
        #     '(es_slope + psy * (cd * u2 + 1))',
        #     {
        #         'cd': cd, 'cn': cn, 'es_slope': self.es_slope,
        #         'g': self.g, 'psy': self.psy, 'rn': self.rn, 'tmean': self.tmean,
        #         'u2': self.u2, 'vpd': self.vpd,
        #     }
        # )

    @classmethod
    def nldas(cls, *args, **kwargs):
        """Deprecated alias for nldas2()."""
        warnings.warn(
            'Hourly.nldas() is deprecated and will be removed in a future release; '
            'use Hourly.nldas2() instead.',
            FutureWarning,
            stacklevel=2,
        )
        return cls.nldas2(*args, **kwargs)

    @classmethod
    def nldas2(cls, input_img, zw=None, elev=None, lat=None, lon=None, method='asce'):
        """Initialize hourly RefET from an NLDAS-2 image

        Parameters
        ----------
        input_img : ee.Image
            NLDAS-2 hourly image from the collection NASA/NLDAS/FORA0125_H002.
        zw : ee.Number, optional
            Wind speed height [m] (the default is 10).
        elev : ee.Image or ee.Number, optional
            Elevation image [m].  A precomputed NLDAS-2 elevation image
            (projects/openet/assets/meteorology/nldas2/ancillary/elevation)
            will be used if not set.
        lat : ee.Image or ee.Number
            Latitude image [degrees].  A precomputed NLDAS-2 latitude image
            (projects/openet/assets/meteorology/nldas2/ancillary/latitude)
            will be used if not set.
        lon : ee.Image or ee.Number
            Longitude image [degrees].  A precomputed NLDAS-2 longitude image
            (projects/openet/assets/meteorology/nldas2/ancillary/longitude)
            will be used if not set.
        method : {'asce' (default), 'refet'}, optional
            Specifies which calculation method to use.
            * 'asce' -- Calculations will follow ASCE-EWRI 2005.
            * 'refet' -- Calculations will follow RefET software.

        Notes
        -----
        Solar radiation is converted from W m-2 to MJ m-2 h-1.
        Actual vapor pressure is computed from specific humidity and air
            pressure (from elevation).

        """
        time_start = input_img.get('system:time_start')

        if zw is None:
            zw = ee.Number(10)
        if elev is None:
            elev = ee.Image('projects/openet/assets/meteorology/nldas2/ancillary/elevation')
        if lat is None:
            lat = ee.Image('projects/openet/assets/meteorology/nldas2/ancillary/latitude')
        if lon is None:
            lon = ee.Image('projects/openet/assets/meteorology/nldas2/ancillary/longitude')

        return cls(
            tmean=input_img.select(['temperature']),
            ea=calcs.actual_vapor_pressure(
                pair=calcs.air_pressure(elev, method),
                q=input_img.select(['specific_humidity']),
            ),
            rs=input_img.select(['shortwave_radiation']).multiply(0.0036),
            uz=input_img.select(['wind_u']).pow(2).add(input_img.select(['wind_v']).pow(2)).sqrt().rename(['uz']),
            zw=zw,
            elev=elev,
            lat=lat,
            lon=lon,
            doy=ee.Number(ee.Date(time_start).getRelative('day', 'year')).add(1).double(),
            time=ee.Number(ee.Date(time_start).get('hour')),
            method=method,
            time_start=time_start,
        )

    @classmethod
    def rtma(cls, input_img, rs=None, zw=None, elev=None, lat=None, lon=None, method='asce'):
        """Initialize hourly RefET from an RTMA image

        Parameters
        ----------
        input_img : ee.Image
            RTMA hourly image from the collection NOAA/NWS/RTMA.
        rs : ee.Image, ee.Number, str, optional
            Incoming solar radiation [MJ m-2 h-1].
            The NLDAS-2 image for the concurrent hour will be used if not set.
        zw : ee.Number, optional
            Wind speed height [m] (the default is 10).
        elev : ee.Image or ee.Number, optional
            Elevation image [m].  The RTMA elevation image asset will be used if not set
            (projects/openet/assets/meteorology/rtma/ancillary/elevation).
        lat : ee.Image or ee.Number
            Latitude image [degrees].  The RTMA latitude image asset will be used if not set
            (projects/openet/assets/meteorology/rtma/ancillary/latitude).
        lon : ee.Image or ee.Number
            Longitude image [degrees].  The RTMA longitude image asset will be used if not set
            (projects/openet/assets/meteorology/rtma/ancillary/longitude).
        method : {'asce' (default), 'refet'}, optional
            Specifies which calculation method to use.
            * 'asce' -- Calculations will follow ASCE-EWRI 2005.
            * 'refet' -- Calculations will follow RefET software.

        Notes
        -----
        NLDAS2 solar radiation is converted from W m-2 to MJ m-2 h-1.
        Actual vapor pressure is computed from specific humidity and air
            pressure (from elevation).

        """
        time_start = input_img.get('system:time_start')

        # Parse the solar radiation input
        if isinstance(rs, ee.Image):
            pass
        elif isinstance(rs, ee.Number) or isinstance(rs, float) or isinstance(rs, int):
            rs = ee.Image.constant(rs)
        elif ((rs is None)
              or (isinstance(rs, str) and (rs.upper() in ['NLDAS', 'NLDAS2', 'NLDAS-2']))):
            rs = (
                ee.ImageCollection('NASA/NLDAS/FORA0125_H002')
                .filterDate(ee.Date(time_start), ee.Date(time_start).advance(30, 'minute'))
                .select(['shortwave_radiation'])
            )
            rs = ee.Image(rs.first()).multiply(0.0036)
        else:
            raise ValueError('Unsupported Rs input')

        if zw is None:
            zw = ee.Number(10)
        if elev is None:
            elev = ee.Image('projects/openet/assets/meteorology/rtma/ancillary/elevation')
        if lat is None:
            lat = ee.Image('projects/openet/assets/meteorology/rtma/ancillary/latitude')
        if lon is None:
            lon = ee.Image('projects/openet/assets/meteorology/rtma/ancillary/longitude')

        # # Not computing wind speed from the components since wind speed is available
        # def wind_magnitude(input_img):
        #     """Compute hourly wind magnitude from vectors"""
        #     return (
        #         ee.Image(input_img.select(['UGRD'])).pow(2)
        #         .add(ee.Image(input_img.select(['VGRD'])).pow(2))
        #         .sqrt().rename(['WIND'])
        #     )

        return cls(
            tmean=input_img.select(['TMP']),
            # Computing vapor pressure from specific humidity instead of dew point
            ea=calcs.actual_vapor_pressure(
                pair=calcs.air_pressure(elev, method),
                q=input_img.select(['SPFH'])),
            # ea=calcs.sat_vapor_pressure(input_img.select(['DPT'])),
            rs=rs,
            uz=input_img.select(['WIND']),
            zw=zw,
            elev=elev,
            lat=lat,
            lon=lon,
            doy=ee.Number(ee.Date(time_start).getRelative('day', 'year')).add(1).double(),
            time=ee.Number(ee.Date(time_start).get('hour')),
            method=method,
            time_start=time_start,
        )

    @classmethod
    def era5(cls, input_img, zw=None, elev=None, lat=None, lon=None, method='asce'):
        """Initialize hourly RefET from an ERA5 image

        Parameters
        ----------
        input_img : ee.Image
            ERA5 hourly image from the collection ECMWF/ERA5/HOURLY.
        zw : ee.Number, optional
            Wind speed height [m] (the default is 10).
        elev : ee.Image or ee.Number, optional
            Elevation image [m].  The OpenET ERA5-Land elevation image
            (projects/openet/assets/meteorology/era5/ancillary/elevation)
            will be used if not set.
        lat : ee.Image or ee.Number
            Latitude image [degrees].  The OpenET ERA5 latitude image
            (projects/openet/assets/meteorology/era5/ancillary/latitude)
            will be used if not set.
        lon : ee.Image or ee.Number
            Longitude image [degrees].  The OpenET ERA5 longitude image
            (projects/openet/assets/meteorology/era5/ancillary/longitude)
            will be used if not set.
        method : {'asce' (default), 'refet'}, optional
            Specifies which calculation method to use.
            * 'asce' -- Calculations will follow ASCE-EWRI 2005.
            * 'refet' -- Calculations will follow RefET software.

        Notes
        -----
        Temperatures are converted from K to C.
        Solar radiation is converted from J m-2 to MJ m-2 h-1.
        Actual vapor pressure is computed from dew point temperature.

        """
        time_start = input_img.get('system:time_start')

        if zw is None:
            zw = ee.Number(10)
        if elev is None:
            elev = ee.Image('projects/openet/assets/meteorology/era5/ancillary/elevation')
        if lat is None:
            lat = ee.Image('projects/openet/assets/meteorology/era5/ancillary/latitude')
        if lon is None:
            lon = ee.Image('projects/openet/assets/meteorology/era5/ancillary/longitude')

        return cls(
            tmean=input_img.select(['temperature_2m']).subtract(273.15),
            ea=calcs.sat_vapor_pressure(input_img.select(['dewpoint_temperature_2m']).subtract(273.15)),
            rs=input_img.select(['surface_solar_radiation_downwards']).divide(1000000),
            uz=input_img.select(['u_component_of_wind_10m']).pow(2)
                .add(input_img.select(['v_component_of_wind_10m']).pow(2))
                .sqrt().rename(['wind_10m']),
            zw=zw,
            elev=elev,
            lat=lat,
            lon=lon,
            doy=ee.Number(ee.Date(time_start).getRelative('day', 'year')).add(1).double(),
            time=ee.Number(ee.Date(time_start).get('hour')),
            method=method,
            time_start=time_start,
        )

    @classmethod
    def era5_land(
            cls,
            input_img,
            zw=None,
            elev=None,
            lat=None,
            lon=None,
            method='asce',
            fill_edge_cells=0,
    ):
        """Initialize hourly RefET from an ERA5-Land image

        Parameters
        ----------
        input_img : ee.Image
            ERA5-Land hourly image from the collection ECMWF/ERA5_LAND/HOURLY.
        zw : ee.Number, optional
            Wind speed height [m] (the default is 10).
        elev : ee.Image or ee.Number, optional
            Elevation image [m].  The OpenET ERA5-Land elevation image
            (projects/openet/assets/meteorology/era5land/ancillary/elevation)
            will be used if not set.
        lat : ee.Image or ee.Number
            Latitude image [degrees].  The OpenET ERA5-Land latitude image
            (projects/openet/assets/meteorology/era5land/ancillary/latitude)
            will be used if not set.
        lon : ee.Image or ee.Number
            Longitude image [degrees].  The OpenET ERA5-Land longitude image
            (projects/openet/assets/meteorology/era5land/ancillary/longitude)
            will be used if not set.
        method : {'asce' (default), 'refet'}, optional
            Specifies which calculation method to use.
            * 'asce' -- Calculations will follow ASCE-EWRI 2005.
            * 'refet' -- Calculations will follow RefET software.
        fill_edge_cells : int, optional
            Fill any masked pixels within a buffer of the cells count.
            This will fill in small holes and cells along the coasts.

        Notes
        -----
        Temperatures are converted from K to C.
        Solar radiation is converted from J m-2 to MJ m-2 h-1.
        Actual vapor pressure is computed from dew point temperature.

        """
        time_start = input_img.get('system:time_start')

        if zw is None:
            zw = ee.Number(10)
        if elev is None:
            elev = ee.Image('projects/openet/assets/meteorology/era5land/ancillary/elevation')
        if lat is None:
            lat = ee.Image('projects/openet/assets/meteorology/era5land/ancillary/latitude')
        if lon is None:
            lon = ee.Image('projects/openet/assets/meteorology/era5land/ancillary/longitude')

        # Compute the input variables and convert to standard units
        tmean = input_img.select(['temperature_2m']).subtract(273.15)
        ea = calcs.sat_vapor_pressure(input_img.select(['dewpoint_temperature_2m']).subtract(273.15))
        rs = input_img.select(['surface_solar_radiation_downwards_hourly']).divide(1000000)
        uz = (
            input_img.select(['u_component_of_wind_10m']).pow(2)
            .add(input_img.select(['v_component_of_wind_10m']).pow(2))
            .sqrt().rename(['wind_10m'])
        )

        # Fill any masked pixels along the edge of the land mask
        # This will fill most coastal pixels and any small holes
        if fill_edge_cells:
            def fill(image):
                img = ee.Image(image)
                return img.unmask(
                    img.reduceNeighborhood('mean', ee.Kernel.square(fill_edge_cells), 'kernel', False)
                    .reproject(img.projection())
                )
            tmean = fill(tmean)
            ea = fill(ea)
            rs = fill(rs)
            uz = fill(uz)

        return cls(
            tmean=tmean,
            ea=ea,
            rs=rs,
            uz=uz,
            zw=zw,
            elev=elev,
            lat=lat,
            lon=lon,
            doy=ee.Number(ee.Date(time_start).getRelative('day', 'year')).add(1).double(),
            time=ee.Number(ee.Date(time_start).get('hour')),
            method=method,
            time_start=time_start,
        )
