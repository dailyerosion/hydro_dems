##This program was written to help remove issues in lidar DEMs caused
##by poor performance of interpolation algorithms in specific lcocations
##It is part of a series of DEM processing algorithms designed to improve
##flow of water across an elevaiton surface.
##
##Primarily written by Brian Gelder, bkgelder@iastate.edu
##Substantial help/advice from David James
##
##Separate code section created on 2019 February 26.
##for Python 3.7 and ArcGIS 10.3.1
##
## v2 2020.05.20 - added analysis of more count and intensity files to better discern water voids
## 2021.06.28 - shrinking and expanding of nodata is now controlled by shrinkAndExpand, set to 2 from 3
## 2021.07.09 - DEM processing adapted so lakes better flow to center after flattening
## 2022.06.02 - Extended bridge fix to the fill region minimum elevation and made the fix elevation fr minimum +1
## 2022.06.06 - added more error handling where mspName is created but 
# coding: utf-8
import arcpy
from arcpy.sa import *
import os
import time
import traceback
import sys
import platform
import winsound
import math
import logging
import datetime
sys.path.append("C:\\DEP\\Scripts\\basics")

import dem_functions as df

# fix for embedded code (using 'load code' in ArcGIS Pro) fails when testing len(sys.argv)
if not hasattr(sys, 'argv'):
    sys.argv = ['']

from os.path import join as opj

class ArcpyHandler(logging.Handler):
    def emit(self, record):
        msg = self.format(record)
        if record.levelno >= logging.ERROR:
            arcpy.AddError(msg)
        elif record.levelno >= logging.WARNING:
            arcpy.AddWarning(msg)
        else:
            arcpy.AddMessage(msg)

class Toolbox(object):
    def __init__(self):
        """Define the toolbox (the name of the toolbox is the name of the
        .pyt file)."""
        self.label = "CMD_Flattener"
        self.alias = "CMD_Flattener"
        # List of tool classes associated with this toolbox
        self.tools = [Tool]


class Tool(object):
    def __init__(self):
        """Define the tool (tool name is the name of the class)."""
        self.label = "Flattener"
        self.description = "Flattens the void areas in a DEM and tries to stair step the rivers so they flow downstream"
        self.canRunInBackground = False
        self.category = "DEM Flattener"

    def getParameterInfo(self):
        """Define parameter definitions"""

        param0 = arcpy.Parameter(
            name="input_dem",
            displayName="Input Elevation Model",
            datatype="DERasterDataset",
            parameterType='Required',
            direction="Input")
        
        param1 = arcpy.Parameter(
            name="output_dem",
            displayName="Output Flattened Elevation Model",
            datatype="DERasterDataset",
            parameterType='Required',
            direction="Output")
        
        param2 = arcpy.Parameter(
            name="vlib_metadata",
            displayName="Flattened DEM metadata template",
            datatype="DEFile",
            parameterType='Optional',
            direction="Input")
        
        param3 = arcpy.Parameter(
            name="depressions_fc",
            displayName="Punched depressions feature class",
            datatype="DEFeatureClass",
            parameterType='Required',
            direction="Output")
        
        param4 = arcpy.Parameter(
            name="depth_threshold",
            displayName="Depression Punch Depth Threshold",
            datatype="GPString",
            parameterType='Required',
            direction="Input")
        
        param5 = arcpy.Parameter(
            name="area_threshold",
            displayName="Depression Punch Area Threshold",
            datatype="GPString",
            parameterType='Optional',
            direction="Input")
        
        param6 = arcpy.Parameter(
            name = "procDir",
            displayName="Local Processing Directory",
            datatype="DEFolder",
            parameterType='Optional',
            direction="Input")
        
        parameters = [param0, param1, param2, param3, param4, param5, param6]
        return parameters
        

    def isLicensed(self):
        """Set whether tool is licensed to execute."""
        return True

    def updateParameters(self, parameters):
        """Modify the values and properties of parameters before internal
        validation is performed.  This method is called whenever a parameter
        has been changed."""
        return

    def updateMessages(self, parameters):
        """Modify the messages created by internal validation for each tool
        parameter.  This method is called after internal validation."""
        return

    def execute(self, parameters, messages):
        """The source code of the tool."""
        cleanup = False
        params = parameters
        doFlattener(params[0].valueAsText, params[1].valueAsText, params[2].valueAsText, params[3].valueAsText, params[4].valueAsText, params[5].valueAsText, params[6].valueAsText, cleanup, messages)
        return

    def postExecute(self, parameters):
        """This method takes place after outputs are processed and
        added to the display."""
        return





def smoothByShrink(regions, shrinkAmount, zoneValue):
    """Shrinks then expands regions by a given amount"""
    shrunk = Shrink(regions, shrinkAmount, zoneValue)
    expanded = Expand(shrunk, shrinkAmount, zoneValue)

    return expanded

def fence_and_flow_region(region, basins, full_dem):
    """Utilizes basins to select an area that intersects a flowing feature and
    makes every basin that touches the region part of an area that will flow"""
    partial_basins = Con(region, basins)
    full_basins = df.fullZoneByZs(partial_basins, basins)
    region_dem = Con(full_basins, full_dem)
    region_dem_fs = FocalStatistics(region_dem, NbrRectangle(5,5), 'MAXIMUM')
    region_dem_fs_plus1k = region_dem_fs + 1000
    fenced_dem = Con(IsNull(region_dem), region_dem_fs_plus1k, region_dem)
##    fenced_dem = Con(IsNull(region_dem), region_dem_fs, region_dem)
    fenced_dem_with_hole = Con(fenced_dem != fenced_dem.minimum, fenced_dem)
    filled_dem_with_hole = Fill(fenced_dem_with_hole)
    filled_no_hole = Con(IsNull(filled_dem_with_hole), fenced_dem, filled_dem_with_hole)
    filled_no_fence = Con(region_dem, filled_no_hole)

    return filled_no_fence

def startingBasinsByStreamLink(start, dem_for_cp, fd_for_cp, basin, initial_dem):
    '''Determines the starting stream link for a cost path.
    This is used for ensuring the inverted DEM correction starts with the correct
    elevation instead of skipping the first local minima.
    REVISED - 2021.07.27 - bkgelder
    Filter the basin minimum to the starting point because some basins
    along the main stream channel would send minimum values up into the
    higher basins'''

    cpForDoubleFilteredStarts = CostPath(start, dem_for_cp, fd_for_cp)
    slForDoubleFilteredStarts = StreamLink(cpForDoubleFilteredStarts, fd_for_cp)

    rgSlForDoubleFilteredStarts = RegionGroup(slForDoubleFilteredStarts, 'EIGHT')
    rgSegment = Con(basin, rgSlForDoubleFilteredStarts)
    rgForDoubleFilteredStartsWhole = df.fullZoneByZs(rgSegment, rgSlForDoubleFilteredStarts)

    fsMin = FocalStatistics(initial_dem, statistics_type = 'MINIMUM')
    doubleFilteredStartsFsMin = Con(start, fsMin)
    ##startingBasinsMinSl = ZonalStatistics(slForDoubleFilteredStartsWhole, 'Value', doubleFilteredStartsFsMin, 'MINIMUM')
    startingBasinsMinRg = ZonalStatistics(rgForDoubleFilteredStartsWhole, 'Value', doubleFilteredStartsFsMin, 'MINIMUM')

    startingBasinsMinSl = ZonalStatistics(slForDoubleFilteredStarts, 'Value', doubleFilteredStartsFsMin, 'MINIMUM')

    # check to see if the StreamLink/Region has a doubledFileteredStartsFsMin, if not, create one so it gets an elevation
    
##    log.warning('now back to your regularly scheduled programming')
    # now back to your regularly scheduled programming
    refiltered_starting_basins_min = Con(startingBasinsMinSl > startingBasinsMinRg, startingBasinsMinSl, startingBasinsMinRg)
    refiltered_starting_basins_min_replace_nulls = Con(IsNull(refiltered_starting_basins_min), startingBasinsMinRg, refiltered_starting_basins_min)

    ##    startingBasinsPartial = Con(start, basin)
    ##    startingBasins = df.fullZoneByZs(startingBasinsPartial, basin)
    ##    startingBasinsMin = ZonalStatistics(startingBasins, 'VALUE', initial_dem, 'MINIMUM')
    ##    doubleFilteredStartsMin = Con(start, startingBasinsMin)
    ##    startingBasinsMinSl = ZonalStatistics(slForDoubleFilteredStarts, 'Value', startingBasinsMin, 'MINIMUM')
    ##

####    extract1582 = ExtractByAttributes(slForDoubleFilteredStarts, 'Value = 1582')
####    rtp1582 = arcpy.conversion.RasterToPolygon(extract1582, opj(sgdb, 'ext_1582'))

    ### Doesn't work because some stream links are in two disconnected areas, that shouldn't happen
    ##slSegment = Con(basin, slForDoubleFilteredStarts)
    ##slForDoubleFilteredStartsWhole = df.fullZoneByZs(slSegment, slForDoubleFilteredStarts)

    ### Doesn't work because you can't do a count selection on a Con
    ##rgSlVar = ZonalStatistics(slForDoubleFilteredStarts, 'Value', rgSlForDoubleFilteredStarts, 'VARIETY')
    ##goofedUpStreamLinks = Con(rgSlVar > 1, rgSlForDoubleFilteredStarts)
    ##count1Goofups = Con(goofedUpStreamLinks, goofedUpStreamLinks, '', 'COUNT = 1')
    ##isnl_count1_goofups = IsNull(count1Goofups)
    ##slMaj = FocalStatistics(slForDoubleFilteredStarts, statistics_type = 'MAJORITY')
    ##fixedSl = Con(isnl_count1_goofups == 1, slForDoubleFilteredStarts, slMaj)
    ##
    ### This would work because using ExtractByMask allows the count field to move over - Argh ESRI and your .afr rasters!
    ##rgSlVarGT1 = Con(rgSlVar > 1, rgSlVar)
    ##extByVarGT1 = ExtractByMask(slForDoubleFilteredStarts, rgSlVarGT1)
    ##extRgByVarGT1 = ExtractByMask(rgSlForDoubleFilteredStarts, rgSlVarGT1)
    ##count1Goofups = Con(extRgByVarGT1, extRgByVarGT1, '', 'COUNT = 1')

    doubleFilteredStartsFsMin0 = Con(IsNull(doubleFilteredStartsFsMin), 0, doubleFilteredStartsFsMin)
    # check to see if the StreamLink/Region has a doubledFileteredStartsFsMin, if not give it one
    starting_basins_range0 = ZonalStatistics(rgForDoubleFilteredStartsWhole, 'Value', doubleFilteredStartsFsMin0, 'RANGE')
    rg_eq_range0 = Con(starting_basins_range0, rgForDoubleFilteredStartsWhole, '', 'VALUE = 0')
    flow_len_up =FlowLength(fd_for_cp, 'UPSTREAM')
    missing_rg_fl_up_min = ZonalStatistics(rg_eq_range0, 'Value', flow_len_up, 'MINIMUM')
    missing_starts = missing_rg_fl_up_min == flow_len_up
    missing_starts_fs_min = Con(missing_starts, fsMin)
    missing_starts_min = ZonalStatistics(rgForDoubleFilteredStartsWhole, 'Value', missing_starts_fs_min, 'MINIMUM')
    full_refiltered_starting_basins = CellStatistics([refiltered_starting_basins_min_replace_nulls, missing_starts_min], 'MINIMUM')

    return full_refiltered_starting_basins

    # return refiltered_starting_basins_min_replace_nulls



def startByFlowLengthDown(cost_path, flow_direction, basin):#, ProcSize):
    '''Determines the initiation point of a cost path by its flow length
    in the downstream direction.'''
    fd_on_cp = Con(cost_path, flow_direction)
    flowLenAlongCp = FlowLength(fd_on_cp)
    fsMaxFlDown = FocalStatistics(flowLenAlongCp, "RECTANGLE 3 3 CELL", 'MAXIMUM')
    fsMaxTF = flowLenAlongCp == fsMaxFlDown
    flowLenDnEqMax = Con(fsMaxTF, basin, where_clause = 'VALUE = 1')

    return flowLenDnEqMax

def startByFlowLengthUp(cost_path, flow_direction, basin):#, ProcSize):
    '''Determines the initiation point of a cost path by its flow length
    in the upstream direction.'''
    fd_on_cp = Con(cost_path, flow_direction)
    flowLenUpAlongCp = FlowLength(fd_on_cp, 'UPSTREAM')
    fsMaxFlUp = FocalStatistics(flowLenUpAlongCp, "RECTANGLE 3 3 CELL", 'MAXIMUM')
    flowLenUpEq0 = Con(flowLenUpAlongCp, basin, where_clause = 'VALUE = 0')
    flowLenUpEq0AtAllStart = Con(fsMaxFlUp, flowLenUpEq0, where_clause = 'VALUE <= ' + str(1.5*flow_direction.meanCellHeight))

    return flowLenUpEq0AtAllStart


def fixByInversionByStartingPath(ndPlus, fenceEl, invertTargetDEM, spot4Hole, ndRcls, bestestDEM, starting_path_min, log):

    ## To correct an inverted DEM, remember water must flow out the upstream ends (before inversion), not downstream!
    ## ndPlus is 2 at regions2Fix, else 1 in area to process
    fencedRegion2Fix = Pick(ndPlus, [fenceEl, invertTargetDEM])
    log.info('fencedRegion2Fix')
    holeAtMin = Con(IsNull(spot4Hole) == 1, fencedRegion2Fix, '')
    
    fillNdBarrier = Fill(holeAtMin)
    log.info('fillNdBarrier')
    ## Calculate the difference between the original inverted and filled inverted DEMs
    ## This should be the change to apply to the initial DEM make things flow
    fillNdDif = fillNdBarrier - fencedRegion2Fix

    # 2021.06.10 - identified issue with above approach - if hole is at a local minimum,
    # filling process will not lower to the hole elevation
    # 2021.07.14 - new corrective action - use elevation of hole to constrain correction elevation,
    # thus no elevations greater than hole elevation will be allowed to pass
    # requires grouping of all cost paths to unique, consistent zones
    correctionToApply_unfiltered = Con(ndRcls, bestestDEM - fillNdDif)

    # the flowpaths for streamlink and costpath don't always overlap
    # streamlink needs to use flow direction from cost distance to fix this
    starting_path_min_fs = FocalStatistics(starting_path_min, statistics_type = 'MINIMUM')
    
    unfiltered_correction_needs_adjustment = starting_path_min_fs < correctionToApply_unfiltered
    # above does not allow for corrections outside of starting stream link
    pathStartingNeedsCorrectionTrue = Con(unfiltered_correction_needs_adjustment, unfiltered_correction_needs_adjustment)
    log.info('correctionToApply')
    isNullPathStartingCorrection = IsNull(pathStartingNeedsCorrectionTrue)
    filtered_corrections_everywhere = Con(isNullPathStartingCorrection == 0, starting_path_min_fs, correctionToApply_unfiltered)
    isnull_filtered_corrections = IsNull(filtered_corrections_everywhere)
    correctedDEM = Con(isnull_filtered_corrections, bestestDEM, filtered_corrections_everywhere)

    return correctedDEM

def setupLoggingNoChYmdCheck(node, scriptName, parentLogName, huc12 = '000000000000', version = ''):
    # create logger with name 'example'
    log = logging.getLogger('example')
    log.setLevel(logging.DEBUG)

    # create formatter and add it to the handlers
    formatter = logging.Formatter('%(levelname)s - %(asctime)s - %(message)s')

    # 'upgrade' to allow node to come in as a path - 2024.04.19, bkgelder
    if ':' not in node:
        logsDir = df.defineLocalProc(node)
    else:
        logsDir = node
    #use the parent log file timestamp if it is less than 60 seconds old, otherwise use the current time
    #useful for when a script is called from another script and you want to test whether logging has stopped in the parent script
    now = datetime.datetime.now()
    rightNowYmd = datetime.datetime.strftime(now, '%Y_%m_%d_%H_%M_%S')
    parentNowYmd = os.path.splitext(os.path.basename(parentLogName))[0][-19:]
    then = datetime.datetime.strptime(parentNowYmd, '%Y_%m_%d_%H_%M_%S')
    if now - then > datetime.timedelta(seconds = 60):
        nowYmd = rightNowYmd
        logName = os.path.join(logsDir, 'Logs', os.path.splitext(os.path.basename(scriptName))[0] + '_' + huc12 + '_' + nowYmd + '.txt')
        # logName = os.path.join(logsDir, 'Logs', os.path.splitext(os.path.basename(scriptName))[0][:-32] + '_' + huc12 + '_' + nowYmd + '.txt')
    else:
        nowYmd = parentNowYmd
        logName = parentLogName

    if not os.path.isdir(os.path.dirname(logName)):
        os.makedirs(os.path.dirname(logName))

    # create file handler to log debug messages, new log file each time
    fh = logging.FileHandler(logName, mode = 'w')
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(formatter)
    log.addHandler(fh)

    startTime = time.time()
    log.info("Beginning logging for script")
    log.info("Logging output to: " + logName)

    return log, nowYmd, logName, startTime


def setupLoggingNewYmdCheck(node, scriptName, parentLogName, huc12 = '000000000000', version = ''):
    # create logger with name 'example'
    log = logging.getLogger('example')
    log.setLevel(logging.DEBUG)

    # create formatter and add it to the handlers
    formatter = logging.Formatter('%(levelname)s - %(asctime)s - %(message)s')
    ##formatter = logging.Formatter('%(asctime)s - %(name)s - %(levelname)s - %(message)s')

    # 'upgrade' to allow node to come in as a path - 2024.04.19, bkgelder
    if ':' not in node:
        logsDir = df.defineLocalProc(node)
    else:
        logsDir = node
    #use the parent log file timestamp if it is less than 60 seconds old, otherwise use the current time
    #useful for when a script is called from another script and you want to test whether logging has stopped in the parent script
    now = datetime.datetime.now()
    rightNowYmd = datetime.datetime.strftime(now, '%Y_%m_%d_%H_%M_%S')
    parentNowYmd = os.path.splitext(os.path.basename(parentLogName))[0][-19:]
    then = datetime.datetime.strptime(parentNowYmd, '%Y_%m_%d_%H_%M_%S')
    if now - then > datetime.timedelta(seconds = 60):
        nowYmd = rightNowYmd
        logName = os.path.join(logsDir, 'Logs', os.path.splitext(os.path.basename(scriptName))[0] + '_' + huc12 + '_' + nowYmd + '.txt')
        # logName = os.path.join(logsDir, 'Logs', os.path.splitext(os.path.basename(scriptName))[0][:-32] + '_' + huc12 + '_' + nowYmd + '.txt')
    else:
        nowYmd = parentNowYmd
        logName = parentLogName

    if not os.path.isdir(os.path.dirname(logName)):
        os.makedirs(os.path.dirname(logName))

    # create file handler to log debug messages, new log file each time
    fh = logging.FileHandler(logName, mode = 'w')
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(formatter)
    log.addHandler(fh)

    # create console handler with a higher log level
    ch = logging.StreamHandler()
    ch.setLevel(logging.INFO)
    ch.setFormatter(formatter)
    log.addHandler(ch)

    startTime = time.time()
    log.info("Beginning logging for script")
    log.info("Logging output to: " + logName)
####    log.warn(outputString)

    return log, nowYmd, logName, startTime

def connect_regions(IN_RASTER, REGION_VALUE, CELLS, CONNECTIVITY, OUT_CONNECTED, OUT_BRIDGES):
    if arcpy.CheckExtension("Spatial") != "Available":
        raise RuntimeError("Spatial Analyst extension is not available.")
    arcpy.CheckOutExtension("Spatial")
    arcpy.env.overwriteOutput = True

    # Keep temp rasters in memory-friendly scratch workspace
    arcpy.env.workspace = arcpy.env.scratchGDB

    try:
        # 1. Binary raster of region cells (1 = region, NoData elsewhere)
        binary = Con(Raster(IN_RASTER) == REGION_VALUE, 1)

        # 2. Label each original region with a unique id
        orig_rg = RegionGroup(binary, CONNECTIVITY, "WITHIN")

        # 3. Expand all regions by N cells. Regions within 2N cells of each
        #    other will touch/merge.
        expanded = Expand(binary, CELLS, [1])

        # 4. Label the expanded blobs and count how many ORIGINAL regions each
        #    one contains. variety > 1 means regions grew together.
        exp_rg = RegionGroup(expanded, CONNECTIVITY, "WITHIN")
        exp_variety = ZonalStatistics(exp_rg, "VALUE", orig_rg, "VARIETY")
        merged_zones = Con(exp_variety > 1, 1)

        # 5. Shrink back by the same amount (completes the morphological close)
        shrunk = Shrink(expanded, CELLS, [1])

        # 6. Keep only shrunk cells that belong to a merged blob
        shrunk_merged = Con(IsNull(merged_zones) == 0, shrunk)

        # 7. Verify the connection survived the shrink: relabel and re-count
        #    original regions per shrunk region; keep only those with 2+.
        shr_rg = RegionGroup(shrunk_merged, CONNECTIVITY, "WITHIN")
        shr_variety = ZonalStatistics(shr_rg, "VALUE", orig_rg, "VARIETY")
        connected = Con(shr_variety > 1, 1)

        # Make sure original cells are never lost by the shrink step
        # (shrink can erode thin original features at the ends)
        connected_final = Con(
            (IsNull(connected) == 0) | ((IsNull(binary) == 0) &
                                        (IsNull(merged_zones) == 0) &
                                        (IsNull(connected) == 0)),
            1)
        connected_final.save(OUT_CONNECTED)
        arcpy.AddMessage(f"Saved connected regions: {OUT_CONNECTED}")

        # 8. Optional: the new bridge cells only
        if OUT_BRIDGES:
            bridges = Con((IsNull(connected_final) == 0) & IsNull(binary), 1)
            bridges.save(OUT_BRIDGES)
            arcpy.AddMessage(f"Saved bridge cells: {OUT_BRIDGES}")

        # Quick summary
        n_orig = int(arcpy.GetRasterProperties_management(
            orig_rg, "MAXIMUM").getOutput(0))
        n_conn = int(arcpy.GetRasterProperties_management(
            shr_rg, "MAXIMUM").getOutput(0))
        arcpy.AddMessage(f"Original regions: {n_orig}; "
                         f"region groups after close: {n_conn}")

    finally:
        arcpy.CheckInExtension("Spatial")



def doFlattener(fillTif, bareEarthMinFile, allReturnMinFile, firstReturnMaxFile, cntBeTif, cnt1rTif, int1rMaxFile, buf_bnd, roadsFc, input_waterway, input_water, breaks_lakes, breaks_rivers, voidProc, voidFixTif, bigNoDataAreas, mediumNoDataAreas, parentLogName, cleanup, messages):
    try:
        arguments = [fillTif, bareEarthMinFile, allReturnMinFile, firstReturnMaxFile, cntBeTif, cnt1rTif, int1rMaxFile, buf_bnd, roadsFc, input_waterway, input_water, breaks_lakes, breaks_rivers, voidProc, voidFixTif, bigNoDataAreas, mediumNoDataAreas, parentLogName, cleanup]

        for a in arguments:
            if a == arguments[0]:
                arg_str = str(a) + '\n'
            else:
                arg_str += str(a) + '\n'

        messages.addMessage("Tool: Executing with parameters:\n" + arg_str)

        arcpy.env.overwriteOutput = True

        arcpy.CheckOutExtension("Spatial")
        arcpy.CheckOutExtension("3D")

        arcpy.env.ZResolution = "0.01"

        huc12, huc8 = df.figureItOut(fillTif)
        # the DEP huc DEM naming convention
        pattern22 = '[+_][0-9]m[+_]'

        procDir = voidProc

        if procDir is not None:
            if not os.path.isdir(procDir):
                os.makedirs(procDir)

            arcpy.env.scratchWorkspace = procDir
            sfldr = arcpy.env.scratchFolder
        else:
            sfldr = arcpy.env.scratchFolder
            procDir = sfldr

        sgdb = arcpy.env.scratchGDB
        arcpy.env.scratchWorkspace = sgdb
        arcpy.env.workspace = sgdb

        if procDir is None:
            procDir = sfldr

        #figure out where to create log files
        node = platform.node()
        logProc = df.defineLocalProc(node)
        if not os.path.isdir(logProc):
            logProc = sfldr

        if cleanup:
            log, nowYmd, logName, startTime = setupLoggingNoChYmdCheck(logProc, sys.argv[0], parentLogName, huc12)
            arcpy.SetLogHistory = False
        else:
            # log to file and console
            log, nowYmd, logName, startTime = setupLoggingNewYmdCheck(logProc, sys.argv[0], parentLogName, huc12)
            arcpy.SetLogHistory = True

        # if not os.path.isfile(flib_metadata_template):
        #     log.warning('flib_metadata does not exist')
        # if not os.path.isfile(derivative_metadata):
        #     log.warning('derivative_metadata does not exist')
        log.info("Beginning execution: " + time.asctime())
        log.debug('sys.argv is: ' + str(sys.argv) + '\n')
        log.info("Processing HUC: " + huc12)
        log.info(f"procDir: {procDir}")

        fElevDesc = arcpy.da.Describe(fillTif)#dem_polygon)
        srOut = fElevDesc['spatialReference']
        srOutCode = srOut.PCSCode

        assert srOutCode < 32768, "EPSG spatial reference code too large, PDAL will not recognize"

        log.info("Output will be in EPSG Code (spatial reference): " + str(srOutCode))#sys.argv[9])
        log.info("Log file at " + logName)
        messages.addMessage("Log file at " + logName)

        output_data = arguments[-4:-1]
        for o in output_data:
            if o is not None:
                df.create_needed_dirs_and_gdbs(o, log)

        arcpy.env.snapRaster = fillTif#snapRaster

        arcpy.env.cellSize = fillTif#proc_size
        proc_size = Raster(fillTif).meanCellHeight#arcpy.env.cellSize
        log.info('proc_size is ' + str(proc_size))
        if proc_size < 1:
            log.warning('proc_size is not 1, this is unexpected')
            log.warning('proc_size of 1 is suggested to better filter small voids in returns')            

        # gdb = sgdb + "\\"
        # cp = voidProc + "\\"
        # inm = 'in_memory\\'

    ####------------------------------------------------------------------------------

        log.info('log file is ' + logName)
        log.debug('starting raster copy')
    ## Copy the Pitfilled and Punched DEMs to the workspace (not needed, just better for display than TIFFs)
        pf_sgdb_copy = arcpy.CopyRaster_management(fillTif, opj(sgdb, os.path.splitext(os.path.basename(fillTif))[0]))
        pitFilledDEM = Raster(pf_sgdb_copy)
        arcpy.env.extent = pitFilledDEM.extent

        bestestDEM = pitFilledDEM

        ar_sgdb_copy = arcpy.CopyRaster_management(allReturnMinFile, opj(sgdb, os.path.splitext(os.path.basename(allReturnMinFile))[0]))
        allReturnMinDEM = Raster(ar_sgdb_copy)

        rect3x3Nbr = NbrRectangle(3, 3, 'CELL')
        rect5x5Nbr = NbrRectangle(5, 5, 'CELL')
        rect7x7Nbr = NbrRectangle(7, 7, 'CELL')
        rect25x25Nbr = NbrRectangle(25, 25, 'CELL')
        circle3Nbr = NbrCircle(3, 'CELL')

        mspName = 'main_stem_poly'

    ####------------------------------------------------------------------------------
    ## Create a layer of WBD boundary to buffer and clip datasets with
        # huc12Lyr = arcpy.MakeFeatureLayer_management(huc12Fc, 'HUC12FCLayer', '"HUC12" = \'' + huc12 + "'")
        # bnd = arcpy.CopyFeatures_management(huc12Lyr, opj(gdb, "bnd_" + huc12))
        buf_1km = arcpy.CopyFeatures_management(buf_bnd, opj(sgdb, 'buf_' + huc12 + '_1km'))#, '1000 METER')
        # buffer buffered boundary another 4km
        buf_5km = arcpy.Buffer_analysis(buf_1km, opj(sgdb, 'buf_' + huc12 + '_5km'), '4000 METER')

        breaks_rivers_path = opj(sgdb, 'breaks_rivers')
        if breaks_rivers is not None:
            if arcpy.Exists(breaks_rivers):
                if int(arcpy.GetCount_management(breaks_rivers)[0]) > 0:
                    breaks_rivers_result = arcpy.Clip_analysis(breaks_rivers, buf_1km.getOutput(0), breaks_rivers_path)
        breaks_lakes_path = opj(sgdb, 'breaks_lakes')
        if breaks_lakes is not None:
            if arcpy.Exists(breaks_lakes):
                if int(arcpy.GetCount_management(breaks_lakes)[0]) > 0:
                    breaks_lakes_result = arcpy.Clip_analysis(breaks_lakes, buf_1km.getOutput(0), breaks_lakes_path)
        else:
            breaks = None

    ######------------------------------------------------------------------------------

        ndFixedList = []
    ## Define continuous areas where no ground returns were received
        # if breaks_rivers exist, code those to return count 9999
        # if breaks_rivers exist, code those to return count 9999
        breaks_list_fc = []
        count_field = 'COUNT_CODE'
        if arcpy.Exists(breaks_rivers_path):
            if int(arcpy.GetCount_management(breaks_rivers_path)[0]) > 0:#arcpy.Exists(breaks_rivers_path):#breaks_rivers is not None:
                df.tryAddField(breaks_rivers_result, count_field, 'LONG')
                arcpy.CalculateField_management(breaks_rivers_result, count_field, 9999, 'PYTHON3')
                breaks_rivers_raster = arcpy.PolygonToRaster_conversion(breaks_rivers_result, count_field, opj(sgdb, 'breaks_rivers2'), cellsize = proc_size)
                breaks_list_fc.append(breaks_rivers_result)
                breaks_rivers_thin = Thin(breaks_rivers_raster)
                incised_rivers = pitFilledDEM - breaks_rivers_thin
                incised_rivers.save(opj(sgdb, "incised_rivers"))
                pitFilledDEM = incised_rivers
        if arcpy.Exists(breaks_lakes_path):
            if int(arcpy.GetCount_management(breaks_lakes_path)[0]) > 0:#arcpy.Exists(breaks_lakes_path):#breaks_lakes is not None:
                df.tryAddField(breaks_lakes_result, count_field, 'LONG')
                arcpy.CalculateField_management(breaks_lakes_result, count_field, 9999, 'PYTHON3')
                breaks_lakes_raster = arcpy.PolygonToRaster_conversion(breaks_lakes_result, count_field, opj(sgdb, 'breaks_lakes2'), cellsize = proc_size)
                breaks_list_fc.append(breaks_lakes_result)
        if len(breaks_list_fc) > 1:
            breaks_merged = arcpy.Merge_management(breaks_list_fc, opj(sgdb, 'breaks_merged'))
            breaks_all_rtp = arcpy.PolygonToRaster_conversion(breaks_merged, count_field, opj(sgdb, 'breaks_merged_raster2'), cellsize = proc_size)
        elif len(breaks_list_fc) == 1:
            breaks_all_rtp = arcpy.PolygonToRaster_conversion(breaks_list_fc[0], count_field, opj(sgdb, 'breaks_merged_raster2'), cellsize = proc_size  )
        else:
            breaks_all_rtp = None
        if breaks_all_rtp is not None:
            breaks_tf = IsNull(breaks_all_rtp)
            breaks_9999 = Con(breaks_tf, 0, breaks_all_rtp)#9999)

    # optional count raster
        if arcpy.Exists(cntBeTif) == True:
            log.debug('found count raster: ' + cntBeTif)
            class2CountRaw = Raster(cntBeTif)
            class2Count0WsPreBreaks = ExtractByMask(Con(IsNull(class2CountRaw), 0, class2CountRaw), buf_1km)
            if breaks_all_rtp is not None:
                class2Count0Ws = class2Count0WsPreBreaks + breaks_9999
            else:
                class2Count0Ws = class2Count0WsPreBreaks
            class2Count0Ws.save(opj(voidProc, "cntbe" + str(int(proc_size)) + "m0"))

            firstCountRaw = Raster(cnt1rTif)
            firstCount0Ws = ExtractByMask(Con(IsNull(firstCountRaw), 0, firstCountRaw), buf_1km)
            firstCount0Ws.save(opj(voidProc, "cnt1r" + str(int(proc_size)) + "m0"))

            copyCount = arcpy.CopyRaster_management(class2Count0Ws, opj(sgdb, class2Count0Ws.name))

            arcpy.env.workspace = sgdb#voidProc

            if class2Count0Ws.minimum == 0.0:
            ## fix initial DEM in areas of No Data
                ## first fix large ND areas that touch edge
                    ## make them run off edge
                ## then small ND areas connected to the above
                    ## make them run off edge
                ## then large, round ND areas that don't touch edge (lakes, ponds, lagoons)
                    ## make them flat
                ## then small, thin ND areas
                    ## make them run to lowest point in ND

                ndTF = Con(class2Count0Ws == 0, 1, 0)
                count1or0 = Con(class2Count0Ws == 0, 0, 1)
                fstCount1Sum = FocalStatistics(count1or0, rect3x3Nbr, 'SUM')
                # remove single or double 0 count cells
                filtered_count = Con(fstCount1Sum < 7, count1or0, 1)
                # remove single or double 1 count cells
                dbl_filtered_count = Con(fstCount1Sum > 2, filtered_count, 0)

                ndAs1 = Con(dbl_filtered_count == 0, 1)
                thin_no_data = Shrink(ndAs1, 1, 1)
                # thin_expand = Expand(thin_no_data, 1, 1)
                thin_expand2 = Expand(thin_no_data, 2, 1)
                back_to_normal = Shrink(thin_expand2, 1, 1)
                # core_no_data = Shrink(thin_no_data, 2, 1)
                ndRegionsPre = RegionGroup(back_to_normal, 'EIGHT')
                ndZst = ZonalStatistics(ndRegionsPre, 'VALUE', class2Count0Ws, 'MEAN')#firstCount0Ws, 'MEAN')
                ndRegions = Con(ndZst < 0.25, ndRegionsPre)

#             ## These are the no data areas we want to work on 
#                 ndRegions = Con(nd2WorkTF > 0, RegionGroup(Con(nd2WorkTF, 1), 'EIGHT'))
                ndRegions.save(opj(voidProc, 'nd_rgns'))

                ndCleanRegions = ndRegions

                arcpy.CopyRaster_management(ndCleanRegions, bigNoDataAreas)
                
                rDepth, MaxDepth, fillPrevLvl = df.findMaxDepth(pitFilledDEM)


            ndCleanNotConnectedPre = ndCleanRegions
            flatterRiverDEM = pitFilledDEM

            ndCleanNotConnectedPre = ndCleanRegions
            flatterRiverDEM = pitFilledDEM

    #             # eliminate duplicate OSM_ids
    #             if df.testForZero(osm_water_only_polys):
    #                 water_to_flatten_list = []
                    
    #                 water_only_shrink = arcpy.analysis.Buffer(osm_water_only_polys, buffer_distance_or_field = '-200 METERS')
    #                 water_only_shrink = arcpy.analysis.Buffer(osm_water_only_polys, buffer_distance_or_field = '-200 METERS')
    #                 # test to see if there are big water areas from OSM, use these
    #                 if df.testForZero(water_only_shrink):
    #                     f = []
    #                     with arcpy.da.SearchCursor(water_only_shrink, [water_only_desc['OIDFieldName'], 'osm_id'], sql_clause = ('DISTINCT osm_id', None)) as scur:
    #                         for srow in scur:
    #                             f.append(srow[1])
    #                     # c = df.getFrsAsList(water_only_polys, 'osm_id', '')
    #                     # big_water = df.selectByList(f, water_only_desc['OIDFieldName'], water5K, 'big_water_5k', '_0', inm)
    #                     big_water = df.selectByList(f, 'osm_id', water5K, 'big_water_5k', '_0', 'in_memory\\')#inm)

    #                     # find 'large' lakes/reservoirs that we will flatten
    #                     water_only_polys5K = arcpy.analysis.Select(big_water, 'just_water5K', "fclass = 'water' OR fclass = 'reservoir'")
                        
    #                     # if df.testForZero(water_only_shrink200):
    #                         # interior_water = arcpy.conversion.PolygonToRaster(water_only_shrink200_clip, water_only_desc['OIDFieldName'])
    #                         # b = [a[0] for a in arcpy.da.SearchCursor(water_only_polys, water_only_desc['OIDFieldName'])]
    #                         # water_only_shrink200_clip = arcpy.Clip_analysis(d, buf_5km)
    #                     water_only5K_shrink200 = arcpy.analysis.Buffer(water_only_polys5K, buffer_distance_or_field = '-200 METERS')
    #                         # int_dif = Raster(int1rMaxFile) - Raster(int1rMinFile)
    #                     #     edge_water = 
    #                     # use edge detection from int1rMaxFile to find waterline break
    #                     water_only_raster = arcpy.conversion.PolygonToRaster(water_only5K_shrink200, water_only_desc['OIDFieldName'])
    #                     water_only_count = Con(water_only_raster, class2Count0Ws)
    #                     water_only_countTF = Con(water_only_count > 0, 1, 0)
    #                     try:
    #                         # water_only_int = Con(water_only_raster, int1rMaxFile)

    #                         # redo the NoData zones in the big water area, use focal stats to remove 'rogue' returns'
    #                         # count_width = 5
    #                         # fs5_cnt_sum = FocalStatistics(class2Count0Ws, NbrRectangle(count_width, count_width), 'SUM')
    #                         # fs5_cnt_voids = Con(fs5_cnt_sum < (0.2*count_width**2), 0, class2Count0Ws)
    #                         # fs5_cnt0 = Con(fs5_cnt_voids == 0, 1)

    #                         # shrinkAndExpand = 1
    #                         # shrinkBigWater = Shrink(fs5_cnt0, shrinkAndExpand, 1)
    #                         # expandBigWater = Expand(shrinkBigWater, shrinkAndExpand, 1)

    #                         # rg_fs5_cnt0 = RegionGroup(expandBigWater, 'EIGHT')
    #                         # partial_cnt0_rg = Con(water_only_raster, expandBigWater)
    #                         # full_cnt0_big_water = df.fullZoneByZs(partial_cnt0_rg, expandBigWater)#rg_fs5_cnt0)

    #                         # based on an analysis of OSM water and wetland polygons on HUC102500091002, this separates water from non-water well
    #                         water_to_flatten_osm = Con(water_only_countTF.mean > 0.4, water_only_raster)
    #                         # water_to_flatten_osm.save('flat_osm')

    #                         partial_nd_osm = Con(water_to_flatten_osm, ndCleanNotConnectedPre)
    #                         full_nd_osm = df.fullZoneByZs(partial_nd_osm, ndCleanNotConnectedPre)

    #                         water_to_flatten_max_value = int(ndCleanNotConnectedPre.maximum + 1)
    #                         cell_stat_nd = CellStatistics([full_nd_osm, water_to_flatten_osm], 'MAXIMUM')
    #                         water_to_flatten_osm_value = Con(cell_stat_nd, water_to_flatten_max_value)
    #                         water_to_flatten_osm_value.save('flat_osm')
    #                         water_to_flatten_list.append(water_to_flatten_osm_value)

    #                         intRaster = Raster(int1rMaxFile)
    #                         high_int = intRaster < 32
    #                         low_int = intRaster > 248
    #                         low_high_int = low_int | high_int

    #                         small_nd = Con(IsNull(water_to_flatten_osm_value), ndCleanNotConnectedPre)

    #                         # use these regions to aggregate the original basins. Analyze the edge elevations
    #                         # lagoons should have fairly even edge elevations all the way around, unlike other basins
    #                         # edge_shrunk = 

    #                     #     water_only_polys_not_large = df.antiSelectByList(f, water_only_desc['OIDFieldName'], water, 'little_water_5k', '_0', inm)
    #                     except:
    #                         small_nd = ndCleanNotConnectedPre

    #                 else:
    #                     small_nd = ndCleanNotConnectedPre
    #                 #     water_only_polys_not_large = arcpy.CopyFeatures_management(water_only_polys)

    #                 log.debug('analyzing for small voids/open water areas')
    #                 # maxNdTh = ZonalStatistics(small_nd, 'VALUE', ndThickness, 'MAXIMUM')
    #                 #refine ndCleanNotConnected by curvature, intensity
    #                 ## if high max thickness and mostly flooded to flow, keep
    #                 pondFillCrit = 0.8
    #                 rDepthPos = ExtractByAttributes(rDepth, 'VALUE > 0')
    #                 rDepthPosAs1 = Con(rDepthPos, 1)
    #                 # rDepthPosExpand = Expand(rDepthPos, 7, 1)
    #                 # ptlPonds = Con(maxNdTh > proc_size*2.5, Con(rDepthPosExpand, small_nd))

    #                 # if df.testForZero(ptlPonds):
    #                     # pondCountRatio = Lookup(ptlPonds, 'COUNT')*1.0/Lookup(small_nd, 'COUNT')
    #                     # ponds2Flatten = Con(pondCountRatio > pondFillCrit, small_nd)#ndCleanNotConnectedPre)
    #                     # ponds2FlattenAs1 = Con(ponds2Flatten, 1)
    #                     # pondsShrink = smoothByShrink(ponds2FlattenAs1, 2, 1)
    #                     # pondsShrinkTF = IsNull(pondsShrink)
    #                     # rgPondsShrinkTF = RegionGroup(pondsShrinkTF, 'EIGHT')
    #                     # pondsShrink_no_small_voids = Con(rgPondsShrinkTF, 1, '', 'LINK = 0 or (LINK = 1 AND Count < 100)')
    #                     # pondsShrinkRg = RegionGroup(pondsShrink_no_small_voids, 'EIGHT')
    # ####                    pondsShrinkRg = RegionGroup(pondsShrink, 'EIGHT')
    #                     # log.debug('pondsShrinkRg here! at ' + time.asctime())

    #             hag = firstReturnMaxFile - pitFilledDEM
    #             # ndCleanNotConnected = CellStatistics([ndCleanNotConnectedPre, water_to_flatten], 'MAXIMUM')
    #             if len(water_to_flatten_list) > 0:
    #                 water_to_flatten_rg = CellStatistics(water_to_flatten_list, 'MAXIMUM')

    #                 ponds2smoothRg = water_to_flatten_rg

    #                 if ponds2smoothRg is not False:
    #                     try:
    #                         # remove ponds that are actually tall buildings in a low spot
    #                         ponds_hag = ZonalStatistics(ponds2smoothRg, 'Value', hag, 'MEAN')
    #                         hag0 = Con(IsNull(hag), 0, hag)
    #                         ponds_hag0 = ZonalStatistics(ponds2smoothRg, 'Value', hag0, 'MEAN')
    #                         # threshold at 200 cm
    #                         hag0_threshold = 200
    #                         ponds2keep = Con(ponds_hag0 < hag0_threshold, ponds2smoothRg)

    #                         # int2keep = Con(hag < hag0_threshold, low_high_int)
    #                         # int1rPlus1 = intRaster + 1
    #                     except:
    #                         ponds2keep = ponds2smoothRg

    #                     if ponds2keep.maximum is not None:

    #                         ponds2FlattenPoly = arcpy.RasterToPolygon_conversion(ponds2keep, opj(sgdb, 'ponds_2_flatten'))

    #                         # get a good estimate of the actual pond elevation 
    #                         flat_fs5_range_el = FocalStatistics(flatterRiverDEM, NbrRectangle(5,5), 'RANGE')
    #                         stability_threshold = 100
    #                         stable_flatterRiver = Con(flat_fs5_range_el < stability_threshold, flatterRiverDEM)
    #                         minPondEl = ZonalStatistics(ponds2keep, 'VALUE', stable_flatterRiver, 'MINIMUM')
    #                         majPondEl = ZonalStatistics(ponds2keep, 'VALUE', stable_flatterRiver, 'MAJORITY')
    #                         # let's go with minimum plus 50% of the way to the majority
    #                         bestPondEl = Int(minPondEl + 0.5*(majPondEl-minPondEl))

    #                         # we don't want the ponds to be completely flat or Flow Direction goes nuts
    #                         fstBestPondEl = FocalStatistics(bestPondEl, circle3Nbr, 'MAXIMUM')
    #                         fstBestPondElPlus1 = fstBestPondEl + 1
    #                         flatPondDemWithPits = Con(IsNull(bestPondEl), flatterRiverDEM, bestPondEl)

    #                         pondElLE_FstBest = flatPondDemWithPits <= fstBestPondEl
    #                         pondElAndPlus1 = Con(pondElLE_FstBest == 1, fstBestPondElPlus1, flatPondDemWithPits)
    #                         flatPondDEM = Con(IsNull(pondElAndPlus1), flatterRiverDEM, pondElAndPlus1)
    #                         flatPondDemFd = FlowDirection(flatPondDEM)
    #                         flatPondDemBasins = Basin(flatPondDemFd)
    #                         fp_basins_rtp = arcpy.conversion.RasterToPolygon(flatPondDemBasins, opj(sgdb, 'flat_ponds_basins'), 'NO_SIMPLIFY')

    #                         ndFixedList.append(ponds2keep)#Flatten)
    #                         log.debug(str(ndFixedList))
    #                         log.debug('past ndFixedList')

                #         else:
                #             flatPondDEM = flatterRiverDEM
                #     else:
                #         flatPondDEM = flatterRiverDEM
                # else:
                #     flatPondDEM = flatterRiverDEM

            flatPondDEM = flatterRiverDEM


    ####----------------------------------------------------------------------------
        # define the smaller no data areas to process in next step
            if len(ndFixedList) > 0:
                log.debug('tracking the no data areas')
                cs = CellStatistics(ndFixedList, 'MAXIMUM')
                fixedNdPartial = Con(cs, ndRegions, '', 'VALUE >=1')
                fixedNdWhole = df.fullZoneByZs(fixedNdPartial, ndRegions)
                moreNdRegions2Fix = Con(IsNull(fixedNdWhole), ndRegions)
            else:
                moreNdRegions2Fix = ndRegions#goodCrvNdRegions
            df.create_needed_dirs_and_gdbs(mediumNoDataAreas, log)
            moreNdRegions2Fix.save(mediumNoDataAreas)

##    ####----------------------------------------------------------------------------
            # flatten rivers and streams above the main stem to allow flow to the main stem
            # define stream/river modification area based on OSM waterways, buffered by 25 meters?
            # waterways = arcpy.Clip_analysis(input_waterway, Clip, opj(gdb, 'waterways'))
            osm_waterways = arcpy.Clip_analysis(input_waterway, buf_1km, opj(sgdb, 'waterways'))
            df.tryAddField(osm_waterways, count_field, 'LONG')
            arcpy.CalculateField_management(osm_waterways, count_field, 99, 'PYTHON3')

            osm_waterways_buffer = arcpy.analysis.Buffer(osm_waterways, opj(sgdb, 'input_waterway_buffer'), buffer_distance_or_field = '40 METERS')#25 METERS')
            stream_modification_area = arcpy.PolygonToRaster_conversion(osm_waterways_buffer, count_field, opj(sgdb, 'stream_mod_area'), cellsize = proc_size)

            fr_voids = Con(firstCount0Ws == 0, 1, 0)

            if True:
                IN_RASTER     = fr_voids#r"C:\data\regions.tif"          # raster with region cells
                REGION_VALUE  = 1                               # cell value that marks a region
                CELLS         = 2                               # expand/shrink distance in cells
                CONNECTIVITY  = "FOUR"                         # "FOUR" or "EIGHT"
                fr_void_CONNECTED = opj(sgdb, 'fr_void_regions6')#r"C:\data\out.gdb\connected_regions"
                fr_void_BRIDGES   = opj(sgdb, 'fr_void_bridge_cells6')#r"C:\data\out.gdb\bridge_cells"  # set to None to skip
                connect_regions(IN_RASTER, REGION_VALUE, CELLS, CONNECTIVITY, fr_void_CONNECTED, fr_void_BRIDGES)

            fr_connected_voids_thin = Thin(fr_void_CONNECTED)

            if True:
                fr_void_thin_CONNECTED = opj(sgdb, 'fr_thin_regions6')#r"C:\data\out.gdb\connected_regions"
                fr_void_thin_BRIDGES   = opj(sgdb, 'fr_thin_bridge6')#r"C:\data\out.gdb\bridge_cells"  # set to None to skip
                connect_regions(fr_connected_voids_thin, REGION_VALUE, 1, CONNECTIVITY, fr_void_thin_CONNECTED, fr_void_thin_BRIDGES)

            fr_void_thin_BRIDGES_t_f = Con(IsNull(fr_void_thin_BRIDGES), 0, 1)
            fr_void_thin_CONNECTED_t_f = Con(IsNull(fr_void_thin_CONNECTED), 0, 1)
            log.info('connected voids and bridges saved')


##    ####----------------------------------------------------------------------------
            # expected void areas - easy to flatten 
            # test the OSM water polygons to see if they contained water and need to be flattened
            osm_water = arcpy.Clip_analysis(input_water, buf_1km, opj(sgdb, 'water'))
            osm_water5K = arcpy.Clip_analysis(input_water, buf_5km, opj(sgdb, 'water5K'))

            no_rivers_polys_draft = arcpy.analysis.Select(osm_water, 'just_water4', "(natural = 'water' OR natural = 'reservoir') and (other_tags NOT LIKE '%river%' OR other_tags IS NULL)")
##                water_only_polys_draft = arcpy.analysis.Select(osm_water, 'just_water', "fclass = 'water' OR fclass = 'reservoir'")
            water_only_polys_draft = arcpy.Buffer_analysis(no_rivers_polys_draft, opj(sgdb, 'water_only_polys_draft'), buffer_distance_or_field = '10 METERS')
            water_only_ptr = arcpy.PolygonToRaster_conversion(water_only_polys_draft, 'BUFF_DIST', opj(sgdb, 'water_only_raster'), cellsize = proc_size)
            water_only_is_null = IsNull(water_only_ptr)
            df.tryAddField(water_only_polys_draft, 'original_area', 'LONG')
            arcpy.CalculateField_management(water_only_polys_draft, 'original_area', '!shape.area!', 'PYTHON3')
            water_only_desc = arcpy.da.Describe(water_only_polys_draft)
            arcpy.management.DeleteIdentical(water_only_polys_draft, "Shape")
            # lakes_thin = Thin(breaks_lakes_raster)

            ## Now fix initial DEM in large No Data areas not connected to main stem (i.e. lakes, ponds, lagoons)
            only_osm_water = arcpy.Erase_analysis(water_only_polys_draft, breaks_lakes, 'water_only_no_lakes')
            osm_water_only_polys = arcpy.Select_analysis(only_osm_water, 'water_only_no_lakes_select', 'Shape_Area > 0.1*original_area')


##    ####----------------------------------------------------------------------------
            # flatten rivers and streams above the main stem to allow flow to the main stem
                # the below fixes must occur anywhere within the OSM stream buffer
            # two potential areas to fix  -
                # areas where the pitfilled DEM (from bare earth points) is higher than the all returns minimum DEM
                    # areas of poor LAS classification to fix later (recode the point clouds)
                    # see decreases_as_0_no_nulls below for the exact areas to fix
                        # this fix still leaves NoData areas near these fixes too high, need to recode the point clouds to best fix these areas
                # areas where there is no data at all (no returns at all)
                    # these fixes can only occur in voids that are real voids (not already fixed via flattening)




            # do comparison to figure out where all returns minimum is lower than the pitfilled DEM, and where the difference is significant
            tElevRaster = Raster(bestestDEM)
            arMinFileRaster = Raster(allReturnMinFile)
            minmax_ar_comparison = tElevRaster - arMinFileRaster
            # is this a 'major' area of corrections?
            isnull_comp = IsNull(minmax_ar_comparison)
            thresholded_comp = (minmax_ar_comparison < 500) & (minmax_ar_comparison > 20)
            fs_comp_sum = FocalStatistics(thresholded_comp, NbrRectangle(5,5, 'CELL'), 'SUM')
            fs_comp_sum_fixed = Con(isnull_comp, 0, fs_comp_sum)
            fs_filter_threshold = 2
            fs_comp_sum_fixed_gt_threshold = fs_comp_sum_fixed > fs_filter_threshold
            # found major corrections, now what are the exact corrections (filter to fs 'mask', get only lower)
            all_differences_in_filter = Con(fs_comp_sum_fixed_gt_threshold, minmax_ar_comparison)
            only_decreases = all_differences_in_filter > 0
            only_decreases_extract = ExtractByAttributes(all_differences_in_filter, 'VALUE > 0')
##                only_decreases_no_nulls = IsNull(only_decreases_extract)
            # decreases_as_0_no_nulls = IsNull(only_decreases_extract)
##                only_lower_spots2 = Con(only_decreases_no_nulls, tElevRaster, arMinFileRaster)
            only_lower_spots2 = Con(decreases_as_0_no_nulls, tElevRaster, arMinFileRaster)
            only_lower_spots2.save(opj(sgdb, 'alt_no_low_spots'))

            decreases_near_waterways = Con(IsNull(stream_modification_area), 1, decreases_as_0_no_nulls)

            fs_5x5_decreases_min = FocalStatistics(decreases_near_waterways, rect5x5Nbr, 'MINIMUM')
            decreases_nearby = Con(fs_5x5_decreases_min == 0, 1, 0)

            # thin_recode_area = decreases_nearby & fr_void_thin_CONNECTED
            # thin_recode_area3 = Con(decreases_nearby, fr_void_thin_CONNECTED)

            recodes = fr_void_thin_CONNECTED_t_f | fr_void_thin_BRIDGES_t_f | fr_connected_voids_thin
            log.info('recodes saved')

            fs_7x7_min_el = FocalStatistics(only_lower_spots2, rect7x7Nbr, 'MINIMUM')
            thin_min_el = Con(recodes, fs_7x7_min_el)

            thin_recoded_elevation = Con(recodes, thin_min_el, only_lower_spots2)
            only_lower_spots3 = Con(decreases_as_0_no_nulls, only_lower_spots2, thin_recoded_elevation)
            only_lower_spots3.save(opj(sgdb, 'only_lower_spots3'))
            log.info('only_lower_spots3 saved')


            # 2 meter stuff - 2 meter because that's twice the recommended resolution of USGS QL2 lidar, this helps reduce NoData holes due to flight track variations
            checkout_path = 'E:\\DEP_Checkout'
            cylo_dep_path = 'M:\\DEP'

            if os.path.isdir(cylo_dep_path):
                log.info('cylo_dep_path exists, using it')
                firstReturnMaxFile=firstReturnMaxFile.replace(checkout_path, cylo_dep_path)
                bareEarthMinFile=bareEarthMinFile.replace(checkout_path, cylo_dep_path)

            # determine where to make the above changes (or replace with focal statistics)
            if proc_size < 2:
                firstReturnMaxFile_2x = firstReturnMaxFile.replace('1m', '2m')#'M:\\DEP\\LiDAR_Current\\surf_el_Lib\\07080105\\fr_max_2m_070801050202.tif'
                if not arcpy.Exists(firstReturnMaxFile_2x):
                    firstReturnMaxFile_2x_result = arcpy.Resample_management(firstReturnMaxFile, firstReturnMaxFile_2x, '2', 'BILINEAR')
                bareEarthMinFile_2x = bareEarthMinFile.replace('1m', '2m')#'M:\\DEP\\LiDAR_Current\\surf_el_Lib\\07080105\\be_min_2m_070801050202.tif'
                if not arcpy.Exists(bareEarthMinFile_2x):
                    bareEarthMinFile_2x_result = arcpy.Resample_management(bareEarthMinFile, bareEarthMinFile_2x, '2', 'BILINEAR')
                # bareEarthMinFile = bareEarthMinFile.replace('1m', '2m')#'M:\\DEP\\LiDAR_Current\\surf_el_Lib\\07080105\\be_min_2m_070801050202.tif'
            elif proc_size >= 2:
                firstReturnMaxFile_2x = firstReturnMaxFile
                bareEarthMinFile_2x = bareEarthMinFile
            else:
                log.warning('proc_size is less than 1, this is unexpected')

            firstReturnMax2xRaster = arcpy.Raster(firstReturnMaxFile_2x)
            bareEarthReturnMin2xRaster = arcpy.Raster(bareEarthMinFile_2x)

            arcpy.env.cellSize = firstReturnMax2xRaster#firstReturnMaxFile#tElevFile#_Xm#demListVal
            log.info(f'cellSize has been set to: {arcpy.env.cellSize}')
            arcpy.env.extent = firstReturnMax2xRaster#tElevFile_Xm
            arcpy.env.mask = tElevRaster#firstReturnMax2xRaster#

            hag_2nd = firstReturnMax2xRaster - bareEarthReturnMin2xRaster
            hag_is_null = IsNull(hag_2nd)#IsNull
            hag_only_null_with_ponds = Con(hag_is_null, 1)
            hag_only_null = Con(water_only_is_null, hag_only_null_with_ponds)

            # filter data gaps for replacement only non-flat water nulls?
            # can also filter out the river flattening polygons

            hag_nbr_size = 3
            fs_3x3_hag_only_null = FocalStatistics(hag_only_null, NbrRectangle(hag_nbr_size, hag_nbr_size, 'CELL'), 'SUM')
            remove_gaps_mask = fs_3x3_hag_only_null > (hag_nbr_size * hag_nbr_size / 2)
            # throw out hag_only_shrink on from above
            either_hag_gap_mask = remove_gaps_mask | hag_is_null
            hag_null_no_little_gaps = Con(either_hag_gap_mask, 1)
            hag_only_null.save(opj(sgdb, 'hag_only_null'))
            hag_null_no_little_gaps.save(opj(sgdb, 'hag_null_no_little_gaps'))

            x_shrink_expand = 1
            hag_null_shrink = Shrink(hag_null_no_little_gaps, x_shrink_expand, 1)
            hag_null_expand = Expand(hag_null_shrink, x_shrink_expand, 1)

            # remove small no data regions, but then recover the small ones near the larger ones
            hag_null_no_little_gaps_rg = RegionGroup(hag_null_expand, 'EIGHT')
            area_threshold = str(12 / float(hag_null_no_little_gaps_rg.meanCellHeight) ** 2)
            hag_null_no_little_biggerThanAreaThresh = Con(hag_null_no_little_gaps_rg, 1, 0, '"Count" * ' + str(float(hag_null_no_little_gaps_rg.meanCellHeight) ** 2) + ' > ' + area_threshold)
            fst9_hag_rg_sum = FocalStatistics(hag_null_no_little_biggerThanAreaThresh, arcpy.sa.NbrRectangle(9, 9, "CELL"), "SUM")
            fst9_hag_rg_sum.save(opj(sgdb, 'fst9_sum'))
            little_near_big = Con(fst9_hag_rg_sum > 0, hag_null_no_little_biggerThanAreaThresh)
            little_near_big_is_null = IsNull(little_near_big)
            little_near_big_is_null.save(opj(sgdb, 'lnb'))
            little_near_big_1s = little_near_big_is_null < 1
            log.info(f'---Finished little_near_big_1s')

            if True:
                            IN_RASTER     = little_near_big_1s#r"C:\data\regions.tif"          # raster with region cells
                            REGION_VALUE  = 1                               # cell value that marks a region
                            CELLS         = 3                               # expand/shrink distance in cells
                            CONNECTIVITY  = "FOUR"                         # "FOUR" or "EIGHT"
                            OUT_CONNECTED = opj(sgdb, 'connected_regions6')#r"C:\data\out.gdb\connected_regions"
                            OUT_BRIDGES   = opj(sgdb, 'bridge_cells6')#r"C:\data\out.gdb\bridge_cells"  # set to None to skip
                            connect_regions(IN_RASTER, REGION_VALUE, CELLS, CONNECTIVITY, OUT_CONNECTED, OUT_BRIDGES)
                            
            out_connected_rg = RegionGroup(OUT_CONNECTED, 'EIGHT')

            demListVal = str(int(proc_size*2))
            low_neighbors_range_gt1pt0 = fillTif.replace(checkout_path, cylo_dep_path).replace('elev_TLib_mnmx18', 'deriv_Lib_mnmx18').replace(os.path.basename(fillTif), 'low_nbrs_' + demListVal + 'm_' + huc12 + '.tif')
            tElevFile_XmPre = fillTif.replace('1m', '2m')
            tElevFile_Xm = tElevFile_XmPre.replace(checkout_path.replace(os.sep, os.altsep),cylo_dep_path.replace(os.sep, os.altsep))

            hag_null_ditches = ExtractByMask(low_neighbors_range_gt1pt0, hag_null_no_little_gaps)
            connected_rg_sum = ZonalStatistics(out_connected_rg, 'VALUE', hag_null_ditches, 'SUM')
            # tElevFile_Xm = fillTif.replace('1m', '2m')
            tElevRaster_2m = arcpy.Raster(tElevFile_Xm)
            all_1s = tElevRaster_2m > 0
            connected_rg_total = ZonalStatistics(out_connected_rg, 'VALUE', all_1s, 'SUM')
            sum_total_ratio = connected_rg_sum/connected_rg_total
            sum_total_ratio.save(opj(sgdb, 'sum_total_ratio'))
            sum_total_thresh = 0.012
            lakes_rivers_connected_rg = Con(sum_total_ratio > sum_total_thresh, 1)#out_connected_rg)
            # now test this for big differences - that determines whether to use neighborhood or ar_min



            hag_only_shrink = Shrink(lakes_rivers_connected_rg, x_shrink_expand, 1)
##                hag_only_shrink = Shrink(hag_null_no_little_gaps, x_shrink_expand, 1)
            hag_only_expand = Expand(hag_only_shrink, x_shrink_expand, 1)
            hag_null_expand_rg = RegionGroup(hag_only_expand)
            hag_null_expand_rg.save(opj(sgdb, 'hag_null_expand_rg'))
            zs_rg_all_sum = ZonalStatistics(hag_null_expand_rg, 'Value', hag_null_no_little_gaps, 'SUM')
            zs_rg_all_sum.save(opj(sgdb, 'zs_rg_all_sum'))
            house_threshold = 120
            zs_rg_all_sum_bigger_than_house = Con(zs_rg_all_sum > house_threshold, zs_rg_all_sum)
####                zs_rg_bigdif_sum = ZonalStatistics(hag_null_expand_rg, 'Value', only_decreases_recode, 'SUM')
            decreases_as_1_else_0 = Con(decreases_as_0_no_nulls, 0, 1)
            zs_rg_bigdif_sum = ZonalStatistics(hag_null_expand_rg, 'Value', decreases_as_1_else_0, 'SUM')
            big_neg_dif_fraction = zs_rg_bigdif_sum / zs_rg_all_sum_bigger_than_house
##                ar_big_fraction_gt_02 = big_neg_dif_fraction > 0.02

            ar_fraction_values_gt_0 = Con(big_neg_dif_fraction > 0.0, big_neg_dif_fraction)
            ar_fraction_values_gt_0.save(opj(sgdb, 'ar_val_gt_0'))
            log.info(f'---Finished ar_fraction_values_gt_0')


            # expand_hag_null_no_gaps = Expand(hag_null_no_little_gaps, x_shrink_expand, 1)
            # expand_hag_null_rg = RegionGroup(expand_hag_null_no_gaps)
            # expand_hag_null_rg.save(opj(sgdb, 'expand_hag_null_rg'))

            x_fs = 25
            allReturnsMinFile2mPre = allReturnMinFile.replace('1m', '2m')
            allReturnsMinFile2m = allReturnsMinFile2mPre.replace(checkout_path.replace(os.sep, os.altsep),cylo_dep_path.replace(os.sep, os.altsep))
            fs_min_el = FocalStatistics(allReturnsMinFile2m, NbrRectangle(x_fs, x_fs, 'CELL'), 'MINIMUM')
            resampled_fs_min_el_1m = arcpy.Resample_management(fs_min_el, opj(sgdb, 'resampled_fs_min_el_1m_' + huc12), '1', 'BILINEAR')
            resampled_only_lower_spots3_1m = arcpy.Resample_management(only_lower_spots3, opj(sgdb, 'resampled_only_lower_el_1m_' + huc12), '1', 'BILINEAR')

            # now back to 1 meters
            arcpy.env.extent = pitFilledDEM#tElevFile
            arcpy.env.mask = pitFilledDEM#tElevFile
            arcpy.env.cellSize = pitFilledDEM#tElevFile
            log.info(f'cellSize has been set to: {arcpy.env.cellSize}')
            reinterp_or_armin_thresh = 0.1#0.125#0.5
            keep_armin_or_fs_min_el = ar_fraction_values_gt_0 > reinterp_or_armin_thresh
            keep_armin_or_fs_min_el.save(opj(sgdb, 'keep_armin_or_fs'))
            # filter this to just the areas in the osm waterways buffer, these are the areas we want to fix
            keep_armin_or_fs_min_el_near_waterways = Con(stream_modification_area, keep_armin_or_fs_min_el)

            new_void_els = Con(keep_armin_or_fs_min_el_near_waterways, resampled_only_lower_spots3_1m, resampled_fs_min_el_1m)
            new_void_els.save(opj(sgdb, 'new_void_els'))
            isnull_new_void_els = IsNull(new_void_els)
            better_el_in_voids = Con(isnull_new_void_els, resampled_only_lower_spots3_1m, new_void_els)
            better_el_in_voids.save(opj(sgdb, 'better_el_voids'))
            log.info(f'---Finished resample to fix BE ground misses')

            # future idea: use NdRegions to find the voids that need to be fixed, and then use the fs_min_el to fill in the voids, but only where the fs_min_el is lower than the pitfilled DEM

            # future idea: use the first return voids near the 'decreases_as_0_no_nulls' to find the voids that need to be fixed, and then use a closer fs_min_el to fill in the voids





    ##    ####----------------------------------------------------------------------------
    ##            ## Fix bridge elevations

    #             bridge_fix_list = []

    #             # Clip = opj(sgdb, 'buf_' + huc12 + '_1km')
    #             inm = 'in_memory'
    #             hucRoadsIncService = arcpy.Clip_analysis(roadsFc, Clip, opj(inm, "roads_all"))
    #             if 'fclass' in df.getfields(hucRoadsIncService):
    #                 hucRoadsWhole = arcpy.Select_analysis(hucRoadsIncService, opj(inm, 'roads'), 'fclass <> \'service\' AND fclass <> \'path\'AND fclass <> \'cycleway\'AND fclass <> \'footway\'')
    #             else:
    #                 hucRoadsWhole = arcpy.Select_analysis(hucRoadsIncService, opj(inm, 'roads'), 'type <> \'service\' AND type <> \'path\'')

    #             hucRoads = arcpy.FeatureToLine_management(hucRoadsWhole, opj(inm, 'roads_broken'))
    #             hucRoadsBuffer = arcpy.Buffer_analysis(hucRoads, opj(inm, 'roads_buffer'), str(proc_size) + ' METERS')

    #             hucRoadsRaster = arcpy.PolygonToRaster_conversion(hucRoadsBuffer, 'oneway', opj(sgdb, 'roads_rast'), cellsize = str(proc_size))

    #             partialNdRegions = Con(hucRoadsRaster, moreNdRegions2Fix)

    #             # expand rDepth by a cell to make sure it hits road
    #             rDepth_fs = FocalStatistics(rDepth)
    #             partial_nd_in_rdepth = Con(rDepth_fs, partialNdRegions)

    #             if df.testForZero(partial_nd_in_rdepth):#False

    #                 full_nd_2_test = df.fullZoneByZs(partial_nd_in_rdepth, moreNdRegions2Fix)

    #                 # make sure the fill region is deep enough to be worth correcting
    #                 rDepth_rg = RegionGroup(rDepthPosAs1, 'EIGHT')
    #                 rDepth_rg_min = ZonalStatistics(rDepth_rg, 'VALUE', pitFilledDEM, 'MINIMUM')
    #                 rDepth_rg_max = ZonalStatistics(rDepth_rg, 'VALUE', pitFilledDEM, 'MAXIMUM')
    #                 # use 1.5x IA 2010 RMSE as threshold
    #                 rDepth_test = (rDepth_rg_max - rDepth_rg_min) > 27#75
    #                 rDepth_filtered = Con(rDepth_test, rDepth_rg_min)
    #                 ####            rDepth_min_bridges = Con(bridge_voids, rDepth_rg_min)

    #                 # some no data areas on larger streams/rivers may be very big, trim to road buffer
    #                 full_nd_in_road_buffer = Con(hucRoadsRaster, full_nd_2_test)

    #                 full_regroup_all = RegionGroup(full_nd_in_road_buffer, 'EIGHT')
    #                 # remove regions with area less than 5 cells at 2m resolution?
    #                 size_threshold = 5 * pow(2,2) / pow(proc_size, 2)
    #                 full_regroup_big = Con(full_regroup_all, full_regroup_all, '', "COUNT > " + str(size_threshold))
    # ##                rtp_possible_bridges = arcpy.conversion.RasterToPolygon(full_regroup_big, opj(sgdb, 'maybe_bridges'), 'NO_SIMPLIFY')

    #                 hag_gt50 = Con(hag > 50, hag)
    #                 hag_gt50_range = FocalStatistics(hag_gt50, '', 'RANGE')
    # ##                hag_gt50_std = FocalStatistics(hag_gt50, '', 'STD')
    #                 hag0_gt50_range = Con(IsNull(hag_gt50_range), 0, hag_gt50_range)
    #                 hag_median = ZonalStatistics(full_regroup_big, 'VALUE', hag0_gt50_range, 'MEDIAN')
    #                 # if range > 150, likely vegetation due to excessive range from HUC102000010607 and 102500091002
    #                 range_threshold = 150
    #                 full_regroup = Con(hag_median < range_threshold, full_regroup_big)
                    
    #                 full_nd_table = arcpy.CopyRows_management(full_regroup, opj(sgdb, 'full_nd_tbl'))
    #                 full_nd_values = [row[0] for row in arcpy.da.SearchCursor(full_nd_table, ['VALUE'])]

    #                 for j in range(1, 3):
    #     ##            j = 1
    #                     if j == 1:
    #                         nd_2_test = full_regroup
    #                     else:
    #                         failed_first_time = Con(IsNull(bridge_test_passed), full_regroup)
    #                         nd_2_test = failed_first_time

    #                     if len(full_nd_values) > 4000:
    #                         full_nd_values1 = full_nd_values[:int(len(full_nd_values)/2)]
    #                         full_nd_values2 = full_nd_values[int(len(full_nd_values)/2):]
    #                         expand_full_nd1 = Expand(nd_2_test, j, full_nd_values1)
    #                         expand_full_nd2 = Expand(nd_2_test, j, full_nd_values2)
    #                         expand_full_nd = CellStatistics([expand_full_nd1, expand_full_nd2], 'MAXIMUM')
    #                     else:
    #                         expand_full_nd = Expand(nd_2_test, j, full_nd_values)

    #                     just_expand_nd = Con(IsNull(nd_2_test), expand_full_nd)

    #                     just_expand_min = ZonalStatistics(just_expand_nd, 'VALUE', pitFilledDEM, "MINIMUM")
    #                     just_expand_max = ZonalStatistics(just_expand_nd, 'VALUE', pitFilledDEM, "MAXIMUM")

    #                     if j == 1:
    #                         low_thresh = 0.2
    #                         high_thresh = 0.8

    #                     else:
    #                         low_thresh = 0.25
    #                         high_thresh = 0.75

    #                     min_plus_25 = just_expand_min + low_thresh * (just_expand_max - just_expand_min)
    #                     min_plus_75 = just_expand_min + high_thresh * (just_expand_max - just_expand_min)

    #                     le_twenty = Con(pitFilledDEM <= min_plus_25, 1)
    #                     ge_eighty = Con(pitFilledDEM >= min_plus_75, 1)

    #                     le_twenty_rg = RegionGroup(le_twenty, 'EIGHT')
    #                     ge_eighty_rg = RegionGroup(ge_eighty, 'EIGHT')

    #                     expand_le_rg_var = ZonalStatistics(just_expand_nd, 'VALUE', le_twenty_rg, 'VARIETY')
    #                     expand_ge_rg_var = ZonalStatistics(just_expand_nd, 'VALUE', ge_eighty_rg, 'VARIETY')

    #                     bridge_voids = (expand_le_rg_var >= 2) & (expand_ge_rg_var >= 2)

    #                     bridge_test_TF = ZonalStatistics(expand_full_nd, 'Value', bridge_voids, 'MAXIMUM')

    #                     bridge_test_passed = Con(bridge_test_TF > 0, expand_full_nd)

    #                     # make sure the elevations of the fill region and no data expansion are similar
    #                     expand_full_nd_rdepth_min = ZonalStatistics(expand_full_nd, 'Value', rDepth_filtered, 'MINIMUM')
                        
    #                     expand_full_nd_expand_min = ZonalStatistics(expand_full_nd, 'Value', just_expand_min, 'MINIMUM')
    #                     rdepth_expand_min_dif = expand_full_nd_expand_min - expand_full_nd_rdepth_min
    #     ####                # if not, filter out those with a large difference in elevation
    #     ####                rDepth_filtered2 = Con(rdepth_expand_min_dif < 50, rDepth_filtered)

    #                     bridge_voids_min_el = ZonalStatistics(expand_full_nd, 'Value', rDepth_filtered, 'MINIMUM')

    #                     if j == 1:
    #                         # recode the bridge and lowest elevations to fill region minimum
    #                         void_and_low = CellStatistics([nd_2_test, le_twenty], 'MAXIMUM')
    #                     else:
    #                         pass
    #                     # get a path between lowest elevations and highest elevations for recoding elevation to edge/outside of void
    #                     bridge_voids_le_rg = Con(bridge_test_passed, le_twenty_rg)
    #                     bridge_voids_le_rg_min = ZonalStatistics(bridge_test_passed, 'VALUE', bridge_voids_le_rg, 'MINIMUM')
    #                     bridge_voids_le_rg_max = ZonalStatistics(bridge_test_passed, 'VALUE', bridge_voids_le_rg, 'MAXIMUM')
    #                     bridge_voids_min = Con(bridge_voids_le_rg_min == bridge_voids_le_rg, bridge_voids_le_rg)
    #                     bridge_voids_max = Con(bridge_voids_le_rg_max == bridge_voids_le_rg, bridge_voids_le_rg)
    #                     rel_el = pitFilledDEM - bridge_voids_min_el
    #                     cd = CostDistance(bridge_voids_min, rel_el, out_backlink_raster = opj(sgdb, 'back_lnk_bridge'))
    #                     bridge_cp = CostPath(bridge_voids_max, cd, opj(sgdb, 'back_lnk_bridge'))

    #                     min_location_in_fr = rDepth_rg_min == pitFilledDEM
    #                     fr_min_eq_bridge_voids_min_el = rDepth_rg_min == bridge_voids_min_el
    #                     fr_min_eq_as_fr = Con(fr_min_eq_bridge_voids_min_el, rDepth_rg)
    #                     full_fr_min_eq = df.fullZoneByZs(fr_min_eq_as_fr, rDepth_rg)
    #                     fr_min_location_for_bridge = Con(full_fr_min_eq, min_location_in_fr)

    #                     rel_el2 = pitFilledDEM - rDepth_rg_min
    #                     rel_el_cs_min = CellStatistics([rel_el, rel_el2], 'MINIMUM')
    #                     # can't have 0 in cost distance in Pro
    #                     rel_el_cs_min_plus_1 = rel_el_cs_min + 1
    #                     fr_min_location_for_bridge_T = Con(fr_min_location_for_bridge, rDepth_rg)
    #                     cd_to_fr_min = CostDistance(fr_min_location_for_bridge_T, rel_el_cs_min_plus_1, out_backlink_raster = opj(sgdb, 'back_link_fr_min'))
    #                     void_and_low_pre = CellStatistics([nd_2_test, le_twenty], 'MAXIMUM')
    #                     cp_to_fr_min = CostPath(void_and_low_pre, cd_to_fr_min, opj(sgdb, 'back_link_fr_min'))
    #     ##                cp_to_fr_min = CostPath(bridge_test_passed, cd_to_fr_min, opj(sgdb, 'back_link_fr_min'))
    #     ##                cp_to_fr_min2 = CostPath(bridge_cp, cd_to_fr_min, opj(sgdb, 'back_link_fr_min'))
    #                     # we don't want to change the minimum elevation
    #                     cp_to_fr_min_shorter = Con(IsNull(fr_min_location_for_bridge_T), cp_to_fr_min)
    #                     # this is more than just the true bridges, filter to true bridges using new_bridge_el
    #     ##                void_and_low = CellStatistics([nd_2_test, le_twenty, cp], 'MAXIMUM')
    #                     void_and_low= CellStatistics([void_and_low_pre, cp_to_fr_min_shorter], 'MAXIMUM')


    #                     # increase min el by 1 so it will flow to deepest cell in fr
    #                     new_bridge_el_plus1 = Con(bridge_test_TF == 1, bridge_voids_min_el + 1)
    #                     fr_min_plus1 = rDepth_rg_min + 1
    #                     fr_bridge_el_plus1 = CellStatistics([new_bridge_el_plus1, fr_min_plus1], 'MINIMUM')

    #                     bridge_fix_el = Con(void_and_low, fr_bridge_el_plus1)
    #                     bridge_fix_el.save(opj(sgdb, 'b_fx_el' + str(j)))
    #                     bridge_fix_list.append(bridge_fix_el)

    #                 if len(bridge_fix_list) > 0:
    #                     bridge_fix_els = CellStatistics(bridge_fix_list, 'MINIMUM')

    #                     # replace bridge and nearbly low elevations in DEM
    #                     bridge_fixed_dem = Con(IsNull(bridge_fix_els), flatPondDEM, bridge_fix_els)

    #                     ndAllFixedDEM = bridge_fixed_dem
    #                 else:
    #                     ndAllFixedDEM = flatPondDEM

    #             else:
    #                 ndAllFixedDEM = flatPondDEM
            ndAllFixedDEM = better_el_in_voids#flatPondDEM
                
            ndAllFixedDEM_fd = FlowDirection(ndAllFixedDEM)
            ndAllFixedDEM_fa = FlowAccumulation(ndAllFixedDEM_fd)
            fa_gt_20ac = ExtractByAttributes(ndAllFixedDEM_fa, 'VALUE > ' + str(20*4047 / pow(proc_size, 2)))
            fa_gt_20ac_int = Int(fa_gt_20ac)
            stf = StreamToFeature(fa_gt_20ac_int, ndAllFixedDEM_fd, opj(sgdb, 'nd_streams2'))

            ## check to see if DEM is 'right' size compared to pitfill DEM area, before save
            vfArea = ZonalGeometry(Con(IsNull(flatPondDEM) == 0, 1), 'VALUE', 'AREA')
            pfArea = ZonalGeometry(Con(IsNull(fillTif) == 0, 1), 'VALUE', 'AREA')
            areaRatio = vfArea.maximum / pfArea.maximum
            try:
                assert(areaRatio >= 0.97),'VoidFixed DEM failed area data check'
                df.create_needed_dirs_and_gdbs(voidFixTif, log)
                ndAllFixedDEM.save(voidFixTif)
                gdbCopy = arcpy.CopyRaster_management(ndAllFixedDEM, opj(sgdb, os.path.splitext(ndAllFixedDEM.name)[0]))
            except AssertionError:
                log.error('VoidFixed DEM failed area data check', exc_info = True)

        else:
            log.warning('WARNING - No Return DEM')

    except arcpy.ExecuteError:
        log.error('ArcPy execution error occurred', exc_info=True)
        for i in range(arcpy.GetMessageCount()):
            if arcpy.GetSeverity(i) >= 1:
                log.error("  %s", arcpy.GetMessage(i))
 
    except:
        winsound.Beep(500, 1000)
        winsound.Beep(1000, 1000)
        # Get the traceback object
        tb = sys.exc_info()[2]
        tbinfo = traceback.format_tb(tb)[0]

        # Concatenate information together concerning the error into a message string
        pymsg = "PYTHON ERRORS:\nTraceback info:\n" + tbinfo + "\nError Info:\n" + str(sys.exc_info()[1])
        # Return python error messages for use in script tool or Python Window
        arcpy.AddError(pymsg)
        # Print Python error messages for use in Python / Python Window
        log.error(pymsg + "\n")

        if arcpy.GetMessages(2) not in pymsg:
            msgs = "ArcPy ERRORS:\n" + arcpy.GetMessages(2) + "\n"
            arcpy.AddError(msgs)
            log.error(msgs)

        sys.exit(1)

    finally:
        
        if 'logName' in locals():
            log.info("Ending script execution")
            log.info("Script execution lasted " + str(time.time()-startTime) + " seconds or " + str((time.time()-startTime)/60) + " minutes\n")




class msgStub:
    def addMessage(self,text):
        arcpy.AddMessage(text)
    def addErrorMessage(self,text):
        arcpy.AddErrorMessage(text)
    def addWarningMessage(self,text):
        arcpy.AddWarningMessage(text)


# #----------------------------------------------------------------------
# if __name__ == "__main__":
# ##if True:

#     if len(sys.argv) == 1:
#         arcpy.AddMessage("Whoo, hoo! Running from Python Window!")
#         cleanup = False

#         parameters =     ["C:/Program Files/ArcGIS/Pro/bin/Python/envs/arcgispro-py3/pythonw.exe",
#         "C:/Github/hydro_dems/cmd_flattener_DEM.pyt",
#         "E:/DEP_Checkout/LiDAR_Current/elev_TLib_mnmx18/07080105/et_1m_070801050202.tif",
#         "E:/DEP_Checkout/LiDAR_Current/surf_el_Lib/07080105/be_min_1m_070801050202.tif",
#         "E:/DEP_Checkout/LiDAR_Current/surf_el_Lib/07080105/ar_min_1m_070801050202.tif",
#         "E:/DEP_Checkout/LiDAR_Current/surf_el_Lib/07080105/fr_max_1m_070801050202.tif",
#         "E:/DEP_Checkout/LiDAR_Current/count_Lib/07080105/cnt_be_1m_070801050202.tif",
#         "E:/DEP_Checkout/LiDAR_Current/count_Lib/07080105/cnt_fr_1m_070801050202.tif",
#         "E:/DEP_Checkout/LiDAR_Current/int_Lib/07080105/fr_int_min_1m_070801050202.tif",
#         "M:/DEP/Man_Data_ACPF/dep_ACPF2024/07080105/idepACPF070801050202.gdb/buf070801050202",
#         "M:/DEP/Basedata_Summaries/Basedata_26915.gdb/roads_merge",
#         "M:/DEP/Basedata_Summaries/Basedata_26915.gdb/waterways",
#         "M:/DEP/Basedata_Summaries/Basedata_26915.gdb/water",
#         "E:/DEP_Proc/DEMProc/LAS_dem2013_2m_070801050202/scratch.gdb/Inland_Ponds_Lakes",
#         "E:/DEP_Proc/DEMProc/LAS_dem2013_2m_070801050202/scratch.gdb/Inland_Streams_Rivers",
#         "E:/DEP_Proc/DEMProc/Void_dem2013_1m_070801050202",
#         "E:/DEP_Checkout/LiDAR_Current/elev_VLib_mnmx18/07080105/ev_1m_070801050202.tif",
#         "E:/DEP_Checkout/LiDAR_Current/voids_Lib_mnmx18/07080105/bigvds_1m_070801050202.tif",
#         "E:/DEP_Checkout/LiDAR_Current/voids_Lib_mnmx18/07080105/medvds_1m_070801050202.tif",
#         "E:/DEP_Proc/Logs/cmd_flattener_DEM_main_070801050202_2026_12_07_12_09_01.txt"]
#         for i in parameters[2:]:
#             sys.argv.append(i)
#     else:
#         arcpy.AddMessage("Whoo, hoo! Command-line enabled!")
#         # DO NOT clean up the folder after done processing - matcher needs this data
#         cleanup = False

#     messages = msgStub()

#     # input_dem, output_dem, plib_metadata, depressions_fc, depth_threshold, area_threshold, procDir = [i for i in sys.argv[1:]]
#     fillTif, bareEarthMinFile, allReturnMinFile, firstReturnMaxFile, cntBeTif, cnt1rTif, int1rMaxFile, buf_bnd, roadsFc, input_waterway, input_water, breaks_lakes, breaks_rivers, voidProc, voidFixTif, bigNoDataAreas, mediumNoDataAreas, parentLogName = [i for i in sys.argv[1:]]

#     doFlattener(fillTif, bareEarthMinFile, allReturnMinFile, firstReturnMaxFile, cntBeTif, cnt1rTif, int1rMaxFile, buf_bnd, roadsFc, input_waterway, input_water, breaks_lakes, breaks_rivers, voidProc, voidFixTif, bigNoDataAreas, mediumNoDataAreas, parentLogName, cleanup, messages)
#     arcpy.AddMessage("Back from doing!")
