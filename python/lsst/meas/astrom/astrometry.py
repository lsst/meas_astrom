# This file is part of meas_astrom.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (https://www.lsst.org).
# See the COPYRIGHT file at the top-level directory of this distribution
# for details of code ownership.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

__all__ = ["AstrometryConfig", "AstrometryTask"]

import numpy as np
from astropy import units
import scipy.stats

import lsst.pex.config as pexConfig
import lsst.pipe.base as pipeBase
from lsst.utils.timer import timeMethod
from . import exceptions
from .ref_match import RefMatchTask, RefMatchConfig
from .fitTanSipWcs import FitTanSipWcsTask
from .display import displayAstrometry
from .fit_sip_approximation import FitSipApproximationTask


class AstrometryConfig(RefMatchConfig):
    """Config for AstrometryTask.
    """
    wcsFitter = pexConfig.ConfigurableField(
        target=FitTanSipWcsTask,
        doc="WCS fitter",
    )
    forceKnownWcs = pexConfig.Field(
        dtype=bool,
        doc="If True then load reference objects and match sources but do not fit a WCS; "
            "this simply controls whether 'run' calls 'solve' or 'loadAndMatch'",
        default=False,
    )
    maxIter = pexConfig.RangeField(
        doc="maximum number of iterations of match sources and fit WCS"
            "ignored if not fitting a WCS",
        dtype=int,
        default=3,
        min=1,
    )
    minMatchDistanceArcSec = pexConfig.RangeField(
        doc="the match distance below which further iteration is pointless (arcsec); "
            "ignored if not fitting a WCS",
        dtype=float,
        default=0.001,
        min=0,
    )
    maxMeanDistanceArcsec = pexConfig.RangeField(
        doc="Maximum mean on-sky distance (in arcsec) between matched source and reference "
            "objects post-fit. A mean distance greater than this threshold raises BadAstrometryFit "
            "and the WCS fit is considered a failure. The default is set to the maximum tolerated "
            "by the external global calibration (e.g. jointcal) step for conceivable recovery; "
            "the appropriate value will be dataset and workflow dependent.",
        dtype=float,
        default=0.5,
        min=0,
    )
    doMagnitudeOutlierRejection = pexConfig.Field(
        dtype=bool,
        doc=("If True then a rough zeropoint will be computed from matched sources "
             "and outliers will be rejected in the iterations."),
        default=True,
    )
    magnitudeOutlierRejectionNSigma = pexConfig.Field(
        dtype=float,
        doc=("Number of sigma (measured from the distribution) in magnitude "
             "for a potential reference/source match to be rejected during "
             "iteration."),
        default=3.0,
    )
    fiducialZeroPoint = pexConfig.DictField(
        keytype=str,
        itemtype=float,
        doc="Fiducial zeropoint values, keyed by band.",
        default=None,
        optional=True,
    )
    doFiducialZeroPointCull = pexConfig.Field(
        dtype=bool,
        doc="If True, use the obs_package-defined fiducial zeropoint values to compute the "
        "expected zeropoint for the current exposure.  This is for use in culling reference "
        "objects down to the approximate magnitude range of the detection source catalog "
        "used for astrometric calibration.",
        default=False,
    )
    cullMagBuffer = pexConfig.Field(
        dtype=float,
        doc="Generous buffer on the fiducial zero point culling to account for observing "
        "condition variations and uncertainty of the fiducial values.",
        default=0.3,
        optional=True,
    )
    maxRefToSourceRatio = pexConfig.Field(
        dtype=float,
        doc="Maximum ratio of loaded reference objects to detected sources in play. If exceded "
        "the source catalog will be trimmed to the minimum (i.e. brightest) mag of the "
        "reference catalog.",
        default=20.0,
    )
    filterMap = pexConfig.DictField(
        doc="Mapping from physical filter label to reference filter name.",
        keytype=str,
        itemtype=str,
        default={},
    )
    refColorDeltaDefaults = pexConfig.DictField(
        doc="Fallback values for color differences between the reference band and the "
        "physical filter of the observation (note that these values apply to LSSTCam "
        "filters and may not be appropriate for others).",
        keytype=str,
        itemtype=float,
        default={"u": -1.5, "g": -0.6, "r": 0.0, "i": 0.5, "z": 0.6, "y": 0.8},
    )
    doFitSipApproximation = pexConfig.Field(
        "Whether to fit a TAN-SIP approximation to the true WCS for use in FITS headers.",
        dtype=bool,
        default=True,
    )
    fitSipApproximation = pexConfig.ConfigurableField(
        "Configuration for fitting a TAN-SIP approximation to the true WCS for use in FITS headers.",
        target=FitSipApproximationTask,
    )

    def setDefaults(self):
        super().setDefaults()
        # Astrometry needs sources to be isolated, too.
        self.sourceSelector["science"].doRequirePrimary = True
        self.sourceSelector["science"].doIsolated = True
        self.sourceSelector["science"].doCentroidErrorLimit = True
        self.referenceSelector.doCullFromMaskedRegion = True

    def validate(self):
        super().validate()
        if self.doFiducialZeroPointCull and self.fiducialZeroPoint is None:
            msg = "doFiducialZeroPointCull=True requires `fiducialZeroPoint`, a dict of the "
            "fiducial zeropoints measured for the camera/filter, be set."
            raise pexConfig.FieldValidationError(AstrometryConfig.fiducialZeroPoint, self, msg)


class AstrometryTask(RefMatchTask):
    """Match an input source catalog with objects from a reference catalog and
    solve for the WCS.

    This task is broken into two main subasks: matching and WCS fitting which
    are very interactive. The matching here can be considered in part a first
    pass WCS fitter due to the fitter's sensitivity to outliers.

    Parameters
    ----------
    refObjLoader : `lsst.meas.algorithms.ReferenceLoader`
        A reference object loader object; gen3 pipeline tasks will pass `None`
        and call `setRefObjLoader` in `runQuantum`.
    schema : `lsst.afw.table.Schema`
        Used to set "calib_astrometry_used" flag in output source catalog.
    **kwargs
        Additional keyword arguments for pipe_base
        `lsst.pipe.base.Task.__init__`.
    """
    ConfigClass = AstrometryConfig
    _DefaultName = "astrometricSolver"

    def __init__(self, refObjLoader=None, schema=None, **kwargs):
        RefMatchTask.__init__(self, refObjLoader=refObjLoader, **kwargs)

        if schema is not None:
            self.usedKey = schema.addField("calib_astrometry_used", type="Flag",
                                           doc="set if source was used in astrometric calibration")
        else:
            self.usedKey = None

        self.makeSubtask("wcsFitter")
        if self.config.doFitSipApproximation:
            self.makeSubtask("fitSipApproximation")

    @timeMethod
    def run(self, sourceCat, exposure, exposure_region=None, load_result=None):
        """Load reference objects, match sources and optionally fit a WCS.

        This is a thin layer around solve or loadAndMatch, depending on
        config.forceKnownWcs.

        Parameters
        ----------
        exposure : `lsst.afw.image.Exposure`
            The exposure whose WCS is to be fit.
            The following are read only:
            - bbox
            - filter (may be unset)
            - detector (if wcs is pure tangent; may be absent)

            The following are updated:
            - wcs (the initial value is used as an initial guess, and is
              required)
        sourceCat : `lsst.afw.table.SourceCatalog`
            The catalog of sources detected on the exposure.
        exposure_region : `lsst.sphgeom.Region`, optional
            The exposure region to use for the for the reference catalog
            filtering. If `None`, this region will be set as a padded bbox +
            current WCS of the exposure.
        load_result : `lsst.pipe.base.Struct`, optional
           A pre-loaded reference catalog struct to use instead of loading
           one here.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
            with these fields:

            - ``refCat`` : reference object catalog of objects that overlap the
              exposure (with some margin) (`lsst.afw.table.SimpleCatalog`).
            - ``matches`` : astrometric matches
              (`list` of `lsst.afw.table.ReferenceMatch`).
            - ``scatterOnSky`` :  median on-sky separation between reference
              objects and sources in "matches"
              (`lsst.afw.geom.Angle`) or `None` if config.forceKnownWcs True
            - ``matchMeta`` :  metadata needed to unpersist matches
              (`lsst.daf.base.PropertyList`)
            - ``sip`` : a nested struct returned by
              `FitSipApproximationTask.run`.
        """
        if self.refObjLoader is None:
            raise RuntimeError("Running matcher task with no refObjLoader set in __init__ or setRefObjLoader")
        if self.config.forceKnownWcs:
            res = self.loadAndMatch(exposure=exposure, sourceCat=sourceCat)
            res.scatterOnSky = None
        else:
            res = self.solve(
                exposure=exposure,
                sourceCat=sourceCat,
                exposure_region=exposure_region,
                load_result=load_result,
            )
        if self.config.doFitSipApproximation:
            res.sip = self.fitSipApproximation.run(wcs=exposure.getWcs(), bbox=exposure.getBBox())
            exposure.setWcs(res.sip.wcs)
        return res

    @timeMethod
    def solve(self, exposure, sourceCat, exposure_region=None, load_result=None):
        """Load reference objects overlapping an exposure, match to sources and
        fit a WCS

        Parameters
        ----------
        exposure : `lsst.afw.image.Exposure`
            The exposure whose WCS is to be fit
            The following are read only:
            - bbox
            - filter (may be unset)
            - detector (if wcs is pure tangent; may be absent)

            The following are updated:
            - wcs (the initial value is used as an initial guess, and is
              required)
        sourceCat : `lsst.afw.table.SourceCatalog`
            The catalog of sources detected on the exposure.
        exposure_region : `lsst.sphgeom.Region`, optional
            The exposure region to use for the for the reference catalog
            filtering. If `None`, this region will be set as a padded bbox +
            current WCS of the exposure.
        load_result : `lsst.pipe.base.Struct`, optional
           A pre-loaded reference catalog struct to use instead of loading
           one here.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
            Result struct with components:

            - ``refCat`` : reference object catalog of objects that overlap the
              exposure (with some margin) (`lsst::afw::table::SimpleCatalog`).
            - ``matches`` :  astrometric matches
              (`list` of `lsst.afw.table.ReferenceMatch`).
            - ``scatterOnSky`` :  median on-sky separation between reference
              objects and sources in "matches" (`lsst.geom.Angle`)
            - ``matchMeta`` :  metadata needed to unpersist matches
              (`lsst.daf.base.PropertyList`)

        Raises
        ------
        BadAstrometryFit
            If the measured mean on-sky distance between the matched source and
            reference objects is greater than
            ``self.config.maxMeanDistanceArcsec``.

        Notes
        -----
        ignores config.forceKnownWcs
        """
        if self.refObjLoader is None and load_result is None:
            raise RuntimeError("Running matcher task with no refObjLoader set in __init__ or "
                               "setRefObjLoader and no pre-loaded reference catalog provided.")
        import lsstDebug
        debug = lsstDebug.Info(__name__)

        epoch = exposure.visitInfo.date.toAstropy()
        band = exposure.filter.bandLabel

        sourceSelection = self.sourceSelector.run(sourceCat)

        self.log.info("Purged %d sources, leaving %d good sources",
                      len(sourceCat) - len(sourceSelection.sourceCat),
                      len(sourceSelection.sourceCat))
        if len(sourceSelection.sourceCat) == 0:
            raise exceptions.AstrometryError(
                "No good sources selected for astrometry.",
                lenSourceSelectionCat=len(sourceSelection.sourceCat)
            )

        if load_result is None:
            load_result = self.load_reference_catalog(exposure, exposure_region=exposure_region)

        refSelection = self.referenceSelector.run(load_result.refCat, exposure=exposure)
        refCat = refSelection.sourceCat

        # Sources that are fainter than all references can make the matcher
        # fail. But their magnitudes are only right for a clear sky, so with
        # clouds a cut also removes sources that have a reference. Leave them
        # out only if the fit with all sources fails.
        goodSourceCats = [sourceSelection.sourceCat]
        if self.config.doFiducialZeroPointCull:
            refCat, culledSourceCat = self._do_fiducial_zeropoint_culling(
                band,
                load_result.fluxField,
                refCat, sourceSelection.sourceCat,
                exposure.visitInfo.getExposureTime()
            )
            if 0 < len(culledSourceCat) < len(sourceSelection.sourceCat):
                goodSourceCats.append(culledSourceCat)

        # Some operations below require catalog contiguity, which is not
        # guaranteed from the source selector.
        if not refCat.isContiguous():
            refCat = refCat.copy(deep=True)

        if debug.display:
            frame = int(debug.frame)
            displayAstrometry(
                refCat=refCat,
                sourceCat=sourceSelection.sourceCat,
                exposure=exposure,
                bbox=exposure.getBBox(),
                frame=frame,
                title="Reference catalog",
            )

        initialWcs = exposure.wcs
        for goodSourceCat in goodSourceCats:
            isLast = goodSourceCat is goodSourceCats[-1]
            try:
                result = self._iterateMatchAndFit(
                    exposure=exposure,
                    refCat=refCat,
                    sourceCat=sourceCat,
                    goodSourceCat=goodSourceCat,
                    refFluxField=load_result.fluxField,
                )
            except exceptions.AstrometryError as e:
                if isLast:
                    sourceCat["coord_ra"] = np.nan
                    sourceCat["coord_dec"] = np.nan
                    exposure.setWcs(None)
                    self.log.error("Failure fitting astrometry. %s: %s", type(e).__name__, e)
                    raise
                reason = f"{type(e).__name__}: {e}"
            else:
                # The check method refuses fits with a larger distance.
                distMean = result.stats.distMean.asArcseconds()
                if isLast or distMean <= self.config.maxMeanDistanceArcsec:
                    break
                reason = f"mean separation of the matches is {distMean:0.3f} arcsec"
            self.log.info("Failure fitting astrometry with all %d sources (%s). Trying again with the %d "
                          "sources within the magnitude limits of the reference catalog.",
                          len(goodSourceCat), reason, len(goodSourceCats[-1]))
            exposure.setWcs(initialWcs)

        # If fitter converged, record the scatter in the exposure metadata
        # even if the fit was deemed a failure according to the value of
        # the maxMeanDistanceArcsec config.
        md = exposure.getMetadata()
        md['SFM_ASTROM_OFFSET_MEAN'] = result.stats.distMean.asArcseconds()
        md['SFM_ASTROM_OFFSET_STD'] = result.stats.distStdDev.asArcseconds()
        md['SFM_ASTROM_OFFSET_MEDIAN'] = result.scatterOnSky.asArcseconds()

        if self.usedKey:
            for m in result.matches:
                m.second.set(self.usedKey, True)

        matchMeta = self.refObjLoader.getMetadataBox(
            bbox=exposure.getBBox(),
            wcs=exposure.wcs,
            filterName=band,
            epoch=epoch,
        )

        return pipeBase.Struct(
            refCat=refCat,
            matches=result.matches,
            scatterOnSky=result.scatterOnSky,
            matchMeta=matchMeta,
        )

    def _iterateMatchAndFit(self, exposure, refCat, sourceCat, goodSourceCat, refFluxField):
        """Match sources to references and fit the WCS until the matches are
        close enough or the largest number of iterations is reached.

        Parameters
        ----------
        exposure : `lsst.afw.image.Exposure`
            The exposure whose WCS is to be fit; its WCS is updated in each
            iteration.
        refCat : `lsst.afw.table.SimpleCatalog`
            Catalog of reference objects.
        sourceCat : `lsst.afw.table.SourceCatalog`
            All sources of the exposure; the fitter updates their coordinates.
        goodSourceCat : `lsst.afw.table.SourceCatalog`
            The records of ``sourceCat`` to be matched.
        refFluxField : `str`
            Name of the flux field used in the reference catalog.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
            Result of `_matchAndFitWcs` for the last iteration, and in
            ``stats`` the distances of its matches.

        Raises
        ------
        AstrometryError
            Raised if the matcher or the fitter fails.
        """
        result = pipeBase.Struct(matchTolerance=None)
        maxMatchDistance = np.inf
        i = 0
        while (maxMatchDistance > self.config.minMatchDistanceArcSec and i < self.config.maxIter):
            i += 1
            try:
                result = self._matchAndFitWcs(
                    refCat=refCat,
                    sourceCat=sourceCat,
                    goodSourceCat=goodSourceCat,
                    refFluxField=refFluxField,
                    bbox=exposure.getBBox(),
                    wcs=exposure.wcs,
                    exposure=exposure,
                    matchTolerance=result.matchTolerance,
                )
            except exceptions.AstrometryError as e:
                e._metadata['iterations'] = i
                raise
            exposure.setWcs(result.wcs)

            result.stats = self._computeMatchStatsOnSky(result.matches)
            result.matchTolerance.maxMatchDist = result.stats.maxMatchDist
            maxMatchDistance = result.stats.maxMatchDist.asArcseconds()
            self.log.info("Astrometric fit iteration %d: found %d matches with mean separation "
                          "= %0.3f +- %0.3f arcsec; max match distance = %0.3f arcsec.",
                          i, len(result.matches), result.stats.distMean.asArcseconds(),
                          result.stats.distStdDev.asArcseconds(), maxMatchDistance)
        return result

    def load_reference_catalog(self, exposure, exposure_region=None):
        """Load the reference catalog.

        Parameters
        ----------
        exposure : `lsst.afw.image.Exposure`
            The exposure whose astrometric fit is being evaluated.
        exposure_region : `lsst.sphgeom.Region`, optional
            The exposure region to use for the for the reference catalog
            filtering. If `None`, this region will be set as a padded bbox +
            current WCS of the exposure.

        Returns
        -------
        load_result : `lsst.pipe.base.Struct`
           The loaded reference catalog struct.
        """
        epoch = exposure.visitInfo.date.toAstropy()
        band = exposure.filter.bandLabel
        if exposure_region is not None:
            load_result = self.refObjLoader.loadRegion(
                region=exposure_region,
                filterName=band,
                epoch=epoch,
                wcsForCentroids=exposure.wcs,
            )
            if self.refObjLoader.config.pixelMargin > 0:
                self.log.warning("Note that the astrometry_ref_loader.pixelMargin (currently "
                                 "set to %d) is ignored when loading the reference catalog "
                                 "with an exposure_region (i.e. the region is used as is, with "
                                 "no additional padding).", self.refObjLoader.config.pixelMargin)
        else:
            load_result = self.refObjLoader.loadPixelBox(
                bbox=exposure.getBBox(),
                wcs=exposure.wcs,
                filterName=band,
                epoch=epoch,
            )
        return load_result

    def check(self, exposure, sourceCat, nMatches):
        """Validate the astrometric fit against the maxMeanDistance threshold.

        If the distMean metric does not satisfy the requirement of being less
        than the value set in config.maxMeanDistanceArcsec, the WCS on the
        exposure will be set to None and the coordinate values in the
        source catalog will be set to NaN to reflect a failed astrometric fit.

        Parameters
        ----------
        exposure : `lsst.afw.image.Exposure`
            The exposure whose astrometric fit is being evaluated.
        sourceCat : `lsst.afw.table.SourceCatalog`
            The catalog of sources associated with the exposure.
        nMatches : `int`
            The number of matches that were found and used during
            the astrometric fit (for logging purposes only).

        Raises
        ------
        BadAstrometryFit
            If the measured mean on-sky distance between the matched source and
            reference objects is greater than
            ``self.config.maxMeanDistanceArcsec``.
        """
        # Poor quality fits are a failure, and so are those without a valid
        # distance.
        md = exposure.getMetadata()
        distMean = md['SFM_ASTROM_OFFSET_MEAN']
        distMedian = md['SFM_ASTROM_OFFSET_MEDIAN']
        if not distMean <= self.config.maxMeanDistanceArcsec:
            exception = exceptions.BadAstrometryFit(nMatches=nMatches, distMean=distMean,
                                                    maxMeanDist=self.config.maxMeanDistanceArcsec,
                                                    distMedian=distMedian)
            exposure.setWcs(None)
            sourceCat["coord_ra"] = np.nan
            sourceCat["coord_dec"] = np.nan
            self.log.error(exception)
            raise exception
        return

    @timeMethod
    def _matchAndFitWcs(self, refCat, sourceCat, goodSourceCat, refFluxField, bbox, wcs, matchTolerance,
                        exposure=None):
        """Match sources to reference objects and fit a WCS.

        Parameters
        ----------
        refCat : `lsst.afw.table.SimpleCatalog`
            catalog of reference objects
        sourceCat : `lsst.afw.table.SourceCatalog`
            catalog of sources detected on the exposure
        goodSourceCat : `lsst.afw.table.SourceCatalog`
            catalog of down-selected good sources detected on the exposure
        refFluxField : 'str'
            field of refCat to use for flux
        bbox : `lsst.geom.Box2I`
            bounding box of exposure
        wcs : `lsst.afw.geom.SkyWcs`
            initial guess for WCS of exposure
        matchTolerance : `lsst.meas.astrom.MatchTolerance`
            a MatchTolerance object (or None) specifying
            internal tolerances to the matcher. See the MatchTolerance
            definition in the respective matcher for the class definition.
        exposure : `lsst.afw.image.Exposure`, optional
            exposure whose WCS is to be fit, or None; used only for the debug
            display.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
            Result struct with components:

            - ``matches``:  astrometric matches
              (`list` of `lsst.afw.table.ReferenceMatch`).
            - ``wcs``:  the fit WCS (lsst.afw.geom.SkyWcs).
            - ``scatterOnSky`` :  median on-sky separation between reference
              objects and sources in "matches" (`lsst.afw.geom.Angle`).
        """
        import lsstDebug
        debug = lsstDebug.Info(__name__)

        sourceFluxField = "slot_%sFlux_instFlux" % (self.config.sourceFluxType)

        matchRes = self.matcher.matchObjectsToSources(
            refCat=refCat,
            sourceCat=goodSourceCat,
            wcs=wcs,
            sourceFluxField=sourceFluxField,
            refFluxField=refFluxField,
            matchTolerance=matchTolerance,
            bbox=bbox,
        )
        self.log.debug("Found %s matches", len(matchRes.matches))
        if debug.display:
            frame = int(debug.frame)
            displayAstrometry(
                refCat=refCat,
                sourceCat=matchRes.usableSourceCat,
                matches=matchRes.matches,
                exposure=exposure,
                bbox=bbox,
                frame=frame + 1,
                title="Initial WCS",
            )

        if self.config.doMagnitudeOutlierRejection:
            matches = self._removeMagnitudeOutliers(sourceFluxField, refFluxField, matchRes.matches)
        else:
            matches = matchRes.matches

        self.log.debug("Fitting WCS")
        fitRes = self.wcsFitter.fitWcs(
            matches=matches,
            initWcs=wcs,
            bbox=bbox,
            refCat=refCat,
            sourceCat=sourceCat,
            exposure=exposure,
        )
        fitWcs = fitRes.wcs
        scatterOnSky = fitRes.scatterOnSky
        if debug.display:
            frame = int(debug.frame)
            displayAstrometry(
                refCat=refCat,
                sourceCat=matchRes.usableSourceCat,
                matches=matches,
                exposure=exposure,
                bbox=bbox,
                frame=frame + 2,
                title=f"Fitter: {self.wcsFitter._DefaultName}",
            )

        return pipeBase.Struct(
            matches=matches,
            wcs=fitWcs,
            scatterOnSky=scatterOnSky,
            matchTolerance=matchRes.matchTolerance,
        )

    def _removeMagnitudeOutliers(self, sourceFluxField, refFluxField, matchesIn):
        """Remove magnitude outliers, computing a simple zeropoint.

        Parameters
        ----------
        sourceFluxField : `str`
            Field in source catalog for instrumental fluxes.
        refFluxField : `str`
            Field in reference catalog for fluxes (nJy).
        matchesIn : `list` [`lsst.afw.table.ReferenceMatch`]
            List of source/reference matches input

        Returns
        -------
        matchesOut : `list` [`lsst.afw.table.ReferenceMatch`]
            List of source/reference matches with magnitude
            outliers removed.
        """
        nMatch = len(matchesIn)
        sourceMag = np.zeros(nMatch)
        refMag = np.zeros(nMatch)
        for i, match in enumerate(matchesIn):
            sourceMag[i] = -2.5*np.log10(match[1][sourceFluxField])
            refMag[i] = (match[0][refFluxField]*units.nJy).to_value(units.ABmag)

        deltaMag = refMag - sourceMag
        # Protect against negative fluxes and nans in the reference catalog.
        goodDelta, = np.where(np.isfinite(deltaMag))
        zp = np.median(deltaMag[goodDelta])
        # Use median absolute deviation (MAD) for zpSigma.
        # Also require a minimum scatter to prevent floating-point errors from
        # rejecting objects in zero-noise tests.
        zpSigma = np.clip(scipy.stats.median_abs_deviation(deltaMag[goodDelta], scale='normal'),
                          1e-3,
                          None)

        self.log.info("Rough zeropoint from astrometry matches is %.4f +/- %.4f.",
                      zp, zpSigma)

        goodStars = goodDelta[(np.abs(deltaMag[goodDelta] - zp)
                               <= self.config.magnitudeOutlierRejectionNSigma*zpSigma)]

        nOutlier = nMatch - goodStars.size
        self.log.info("Removed %d magnitude outliers out of %d total astrometry matches.",
                      nOutlier, nMatch)

        matchesOut = [matchesIn[idx] for idx in goodStars]

        return matchesOut

    def _compute_ref_src_filter_diff(self, band, refFluxField, refCat):
        """Compute the median ref flux - source filter color difference.

        The median difference in color between the flux field used for
        selection and that of the observations being calibrated is computed
        from the values for each in the reference catalog.

        Parameters
        ----------
        band : `str`
            Bandpass of observed data.
        refFluxField : `str`
            Name of the flux field used in the reference catalog.
        refCat : `lsst.afw.table.SimpleCatalog`
            Catalog of reference objects from which to compute the color
            offset.

        Returns
        -------
        refColorDelta : `float`
            The median color difference.
        """
        if band in self.config.filterMap:
            refFilterNameForBand = self.config.filterMap.get(band) + "_flux"
            refCatTemp = refCat[(np.isfinite(refCat[refFluxField])
                                 & np.isfinite(refCat[refFilterNameForBand]))].copy(deep=True)
            if len(refCatTemp) < 3:
                refColorDeltaDefaults = self.config.refColorDeltaDefaults
                if band in refColorDeltaDefaults:
                    refColorDelta = refColorDeltaDefaults[band]
                else:
                    self.log.warning("Band %s was not found in refColorDeltaDefaults dict "
                                     "(currently set as: %s.  Will use a default of 0.0 (i.e. "
                                     "no color shift).", band, self.config.refColorDeltaDefaults)
                    refColorDelta = 0.0
                self.log.warning("Not enough reference sources with finite fluxes in %s and %s, "
                                 "so can't compute color shift; a default vaulue of %.2f will "
                                 "be applied.", refFluxField, refFilterNameForBand, refColorDelta)
            else:
                refMag = (refCatTemp[refFluxField]*units.nJy).to_value(units.ABmag)
                refMagSrcBand = (refCatTemp[refFilterNameForBand]*units.nJy).to_value(units.ABmag)
                refColorDelta = np.nanmedian(refMag - refMagSrcBand)
                self.log.info("Adjusting refCat cutoffs for color shift: %s - %s = %.2f.",
                              refFluxField, refFilterNameForBand, refColorDelta)
        else:
            refColorDelta = 0.0
            self.log.warning("Band %s not found in filterMap: %s.  No adjustment for filter "
                             "differences between reference and source catalogs attempted.",
                             band, self.config.filterMap)
        return refColorDelta

    def _do_fiducial_zeropoint_culling(self, band, refFluxField, refCat, sourceCat, expTime):
        """Perform a culling of the catalogs to attempt to match their
        effective magnitude ranges.

        This uses a fiducial zeropoint along with the exposure time for
        the observations to compute our best-guess magnitudes.  Also,
        accommodation is made for the  median difference in color between
        the flux field used for selection and that of the observations being
        calibrated, which is computed from the values for each in the reference
        catalog.

        Parameters
        ----------
        band : `str`
            Bandpass of observed data.
        refFluxField : `str`
            Name of the flux field used in the reference catalog.
        refCat : `lsst.afw.table.SimpleCatalog`
            Catalog of reference objects.
        sourceCat : `lsst.afw.table.SourceCatalog`
            Catalog of observed sources.
        expTime : `float`
            Exposure time of the observation being calibrated.

        Returns
        -------
        refCat : `lsst.afw.table.SimpleCatalog`
            The reference objects within the magnitude limits of the sources.
        sourceCat : `lsst.afw.table.SourceCatalog`
            The sources within the magnitude limits of the references. These
            are the records of the input catalog and not copies.
        """
        nRefCatPreCull = len(refCat)
        nSelectedSourceCat = len(sourceCat)
        # Compute rough limiting magnitudes of selected sources
        psfFlux = sourceCat["base_PsfFlux_instFlux"]
        fiducialZeroPoint = self.config.fiducialZeroPoint[band]
        psfMag = -2.5*np.log10(psfFlux) + fiducialZeroPoint + 2.5*np.log10(expTime)
        sourceMagMin = min(psfMag) - self.config.cullMagBuffer
        sourceMagMax = max(psfMag) + self.config.cullMagBuffer

        # Try to account for median ref flux - source band color difference.
        refColorDelta = 0.0
        refColorDelta = self._compute_ref_src_filter_diff(band, refFluxField, refCat)
        if refColorDelta > self.config.cullMagBuffer:
            # Start shifting by just half of the median color difference.
            sourceMagMin += 0.5*refColorDelta
            sourceMagMax += 0.5*refColorDelta
            if refColorDelta > 3.0*self.config.cullMagBuffer:
                # Shift even further if color difference is large compared
                # with the cullMagBuffer.
                sourceMagMin = np.nanmin((refCat[refFluxField]*units.nJy).to_value(units.ABmag))
                sourceMagMax += 0.5*refColorDelta
        if refColorDelta < -1.0*self.config.cullMagBuffer:
            # If the color difference is negative (i.e. sources are fainter
            # in the observed filter), allow full bright end, and shift to
            # fainter limit.
            sourceMagMin = np.nanmin((refCat[refFluxField]*units.nJy).to_value(units.ABmag))
            sourceMagMax += refColorDelta
        self.log.debug("Number of sources = %d;  Number of refs = %d; refs/source = %.2f.",
                       nSelectedSourceCat, nRefCatPreCull, nRefCatPreCull/nSelectedSourceCat)

        # Include full bright end of reference catalog if there are very
        # few sources compared to references loaded (this often occurs when
        # there is a large amount of exctinction and/or scattering from
        # from bright stars).
        if nRefCatPreCull/nSelectedSourceCat > self.config.maxRefToSourceRatio:
            sourceMagMin = np.nanmin((refCat[refFluxField]*units.nJy).to_value(units.ABmag))

        self.log.info("Source selection: sourceMag (min, max) = (%.3f, %.3f)", sourceMagMin, sourceMagMax)
        refCat = refCat[np.isfinite(refCat[refFluxField])]
        refMag = (refCat[refFluxField]*units.nJy).to_value(units.ABmag)
        refCat = refCat[(refMag < sourceMagMax) & (refMag > sourceMagMin)]
        refMagMin = np.nanmin(refMag)
        refMagMax = np.nanmax(refMag)
        # Now make sure source cat doesn't extend beyond refCat limits.
        goodSources = ((psfMag < refMagMax - refColorDelta) & (psfMag > refMagMin - refColorDelta))
        if not np.all(goodSources):
            # The records must be those of the full catalog and not copies,
            # because the fitter updates the coordinates of the full catalog
            # and the matches refer to these records.
            sourceCat = sourceCat[goodSources]
        self.log.debug("Number of sources within the limits of the reference catalog = %d of %d.",
                       len(sourceCat), nSelectedSourceCat)

        self.log.info("Final: Selected %d/%d reference sources based on fiducial zeropoint culling. "
                      "Mag range in %s = (%.2f, %.2f)", len(refCat), nRefCatPreCull,
                      refFluxField, refMagMin, refMagMax)
        return refCat, sourceCat
