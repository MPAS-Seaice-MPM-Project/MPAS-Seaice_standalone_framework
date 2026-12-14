import glob
import os
import re
import shutil
from netCDF4 import Dataset
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import numpy as np
from colorama import Fore, Style

# Idealized tests of iceberg coastal movement
# (config_iceberg_coastal_movement_type = "fixed" or "slip"). A coastline is
# made by culling land cells from the 10242 cell global sphere mesh. The land is
# an east block and a north block meeting at an inside corner, giving a
# north-south coast, an east-west coast and a bay corner. Namelist and streams
# files are generated from namelist.seaice.ocean_drag and
# streams.seaice.ocean_drag.

#-------------------------------------------------------------------------------

# mesh the coastal grid is culled from
gridFilenameIn = "grid.10242.nc"
gridFilenameCoast = "grid_coast.nc"

# land: east block (lon > lonCoast) and north block (lat > latCoast) meeting
# at an inside corner at (latCoast, lonCoast)
lonCoast = 0.1 # rad
latCoast = 0.9 # rad

def is_land(lat, lon):

    eastBlock = (lon > lonCoast) & (lon < 1.0) & (lat > 0.2) & (lat < 1.2)
    northBlock = (lat > latCoast) & (lat < 1.2) & (lon > -0.5) & (lon < 1.0)
    return eastBlock | northBlock

# iceberg size
icebergHeight = 1000.0 # m
icebergLength = 1000.0 # m

# distance a coastal iceberg is placed inside the coast (icebergCoastalOffset)
coastalOffset = 1.0e-3 # m

# iceberg is in contact with the coast if closer than this
contactDistance = 1.0e-2 # m

# Test definitions
#   coastalType: config_iceberg_coastal_movement_type
#   velocityType: config_iceberg_velocity_update_type ("none" keeps the initial
#                 iceberg velocity fixed apart from coastal corrections)
#   start: (lat, lon) iceberg start position (rad)
#   icebergVelocity: (u, v) initial iceberg velocity (m/s)
#   oceanVelocity: (u, v) uniform ocean velocity (m/s), momentum tests only
#   duration: run duration
#   expectAbort: the model is expected to stop with this log message
coastalTests = {
    # straight into the north-south coast, stops at the coast
    "coast_fixed":       {"coastalType": "fixed", "velocityType": "none",
                          "start": (0.6, 0.0), "icebergVelocity": (5.0, 0.0),
                          "duration": "00-00-02_00:00:00"},
    # obliquely into the north-south coast, slides north along it
    "coast_slip":        {"coastalType": "slip",  "velocityType": "none",
                          "start": (0.45, 0.0), "icebergVelocity": (5.0, 2.0),
                          "duration": "00-00-04_00:00:00"},
    # diagonally into the bay corner where the two coasts meet
    "coast_slip_corner": {"coastalType": "slip",  "velocityType": "none",
                          "start": (0.8, 0.0), "icebergVelocity": (2.0, 3.0),
                          "duration": "00-00-04_00:00:00"},
    # ocean drag pushing the iceberg obliquely into the coast every time step
    "coast_slip_drag":   {"coastalType": "slip",  "velocityType": "momentum",
                          "start": (0.5, 0.07), "icebergVelocity": (0.0, 0.0),
                          "oceanVelocity": (0.5, 0.5), "duration": "00-00-10_00:00:00"},
    # ocean drag pushing the iceberg into the coast every time step
    "coast_fixed_drag":  {"coastalType": "fixed", "velocityType": "momentum",
                          "start": (0.6, 0.07), "icebergVelocity": (0.0, 0.0),
                          "oceanVelocity": (0.5, 0.0), "duration": "00-00-10_00:00:00"},
    # prescribed velocity above the motion limit must stop the model
    "motion_limit_none": {"coastalType": "slip",  "velocityType": "none",
                          "start": (0.6, -0.5), "icebergVelocity": (50.0, 0.0),
                          "duration": "00-00-01_00:00:00",
                          "expectAbort": "Iceberg motion exceeded limit"},
}

coastalTestcases = list(coastalTests.keys())

#-------------------------------------------------------------------------------

def replace_once(text, old, new):

    if (text.count(old) != 1):
        raise Exception("Expected one occurrence of: %s" %(old))
    return text.replace(old, new)

#-------------------------------------------------------------------------------

def create_coastal_grid():

    if (os.path.isfile(gridFilenameCoast)):
        return

    mpasToolsDir = os.environ.get("MPAS_TOOLS_DIR")
    if (mpasToolsDir is None):
        raise Exception("MPAS_TOOLS_DIR must be set to create the coastal grid")

    shutil.copyfile(gridFilenameIn, "grid_coast_in.nc")

    fileGrid = Dataset("grid_coast_in.nc","a")
    latCell = fileGrid.variables["latCell"][:]
    lonCell = fileGrid.variables["lonCell"][:]
    lonCell = np.where(lonCell > np.pi, lonCell - 2.0*np.pi, lonCell)
    var = fileGrid.createVariable("cullCell","i",dimensions=["nCells"])
    var[:] = np.where(is_land(latCell, lonCell), 1, 0)
    fileGrid.close()

    os.system("%s/mesh_tools/mesh_conversion_tools/MpasCellCuller.x grid_coast_in.nc %s" %(mpasToolsDir, gridFilenameCoast))
    os.remove("grid_coast_in.nc")

    if (not os.path.isfile(gridFilenameCoast)):
        raise Exception("Failed to create %s" %(gridFilenameCoast))

#-------------------------------------------------------------------------------

def write_namelist(testcase, test):

    settings = {
        "config_run_duration": "'%s'" %(test["duration"]),
        "config_write_output_on_startup": "true",
        "config_iceberg_coastal_movement_type": "\"%s\"" %(test["coastalType"]),
        "config_iceberg_velocity_update_type": "\"%s\"" %(test["velocityType"])}

    lines = open("namelist.seaice.ocean_drag","r").read().split("\n")

    for key in settings:
        iLines = [iLine for iLine, line in enumerate(lines) if re.match(r"^\s*%s\s*=" %(key), line)]
        if (len(iLines) != 1):
            raise Exception("Expected one occurrence of %s in namelist.seaice.ocean_drag" %(key))
        lines[iLines[0]] = "    %s = %s" %(key, settings[key])

    fileout = open("namelist.seaice.%s" %(testcase),"w")
    fileout.write("\n".join(lines))
    fileout.close()

#-------------------------------------------------------------------------------

def write_streams(testcase):

    streams = open("streams.seaice.ocean_drag","r").read()

    streams = replace_once(streams,
                           'filename_template="grid.nc"',
                           'filename_template="%s"' %(gridFilenameCoast))
    streams = replace_once(streams,
                           'filename_template="icebergs_midlatitude.nc"',
                           'filename_template="icebergs_%s.nc"' %(testcase))
    streams = replace_once(streams,
                           'filename_template="ic_ocean_drag.nc"',
                           'filename_template="ic_%s.nc"' %(testcase))
    streams = replace_once(streams,
                           '        <var name="vOceanVelocityIcebergCell"/>\n</stream>',
                           '        <var name="vOceanVelocityIcebergCell"/>\n'
                           '        <var name="uVelocityIceberg"/>\n'
                           '        <var name="vVelocityIceberg"/>\n'
                           '</stream>')

    # hourly iceberg output so each time step is output
    iStart = streams.index('<stream name="icebergsOut"')
    iEnd = streams.index('</stream>', iStart)
    block = replace_once(streams[iStart:iEnd],
                         'output_interval="00-00-00_00:20:00"',
                         'output_interval="00-00-00_01:00:00"')
    streams = streams[:iStart] + block + streams[iEnd:]

    fileout = open("streams.seaice.%s" %(testcase),"w")
    fileout.write(streams)
    fileout.close()

#-------------------------------------------------------------------------------

def write_iceberg_file(testcase, test):

    fileout = Dataset("icebergs_%s.nc" %(testcase),"w",format="NETCDF3_CLASSIC")

    fileout.createDimension("nIcebergs",1)

    var = fileout.createVariable("cellIDCreationIB", "i", dimensions=["nIcebergs"])
    var[:] = 1

    var = fileout.createVariable("latIceberg", "d", dimensions=["nIcebergs"])
    var[:] = test["start"][0]

    var = fileout.createVariable("lonIceberg", "d", dimensions=["nIcebergs"])
    var[:] = test["start"][1]

    var = fileout.createVariable("icebergLength", "d", dimensions=["nIcebergs"])
    var[:] = icebergLength

    var = fileout.createVariable("icebergHeight", "d", dimensions=["nIcebergs"])
    var[:] = icebergHeight

    fileout.close()

#-------------------------------------------------------------------------------

def write_ic_file(testcase, test, nCells):

    oceanVelocity = test.get("oceanVelocity", (0.0, 0.0))

    fileout = Dataset("ic_%s.nc" %(testcase),"w",format="NETCDF3_CLASSIC")

    fileout.createDimension("nCells",nCells)
    fileout.createDimension("nIcebergs",1)

    var = fileout.createVariable("uOceanVelocityIcebergCell","d",dimensions=["nCells"])
    var[:] = oceanVelocity[0]

    var = fileout.createVariable("vOceanVelocityIcebergCell","d",dimensions=["nCells"])
    var[:] = oceanVelocity[1]

    var = fileout.createVariable("uVelocityIceberg","d",dimensions=["nIcebergs"])
    var[:] = test["icebergVelocity"][0]

    var = fileout.createVariable("vVelocityIceberg","d",dimensions=["nIcebergs"])
    var[:] = test["icebergVelocity"][1]

    fileout.close()

#-------------------------------------------------------------------------------

def write_coastal_test_files():

    create_coastal_grid()

    fileGrid = Dataset(gridFilenameCoast,"r")
    nCells = len(fileGrid.dimensions["nCells"])
    fileGrid.close()

    for testcase in coastalTestcases:

        test = coastalTests[testcase]

        write_namelist(testcase, test)
        write_streams(testcase)
        write_iceberg_file(testcase, test)
        write_ic_file(testcase, test, nCells)

#-------------------------------------------------------------------------------

def unit(vectors):

    return vectors / np.linalg.norm(vectors, axis=-1, keepdims=True)

#-------------------------------------------------------------------------------

class CoastalGeometry:

    # Coastline of the culled grid and the land mask of the original grid

    def __init__(self):

        fileGrid = Dataset(gridFilenameCoast,"r")
        cellsOnEdge = fileGrid.variables["cellsOnEdge"][:]
        verticesOnEdge = fileGrid.variables["verticesOnEdge"][:]
        vertices = np.stack([fileGrid.variables["xVertex"][:],
                             fileGrid.variables["yVertex"][:],
                             fileGrid.variables["zVertex"][:]], axis=1)
        cells = np.stack([fileGrid.variables["xCell"][:],
                          fileGrid.variables["yCell"][:],
                          fileGrid.variables["zCell"][:]], axis=1)
        self.latVertex = fileGrid.variables["latVertex"][:]
        self.lonVertex = fileGrid.variables["lonVertex"][:]
        fileGrid.close()

        # boundary edges have one missing cell (index 0 in the file)
        boundary = (cellsOnEdge[:,0] == 0) | (cellsOnEdge[:,1] == 0)
        waterCell = np.max(cellsOnEdge[boundary], axis=1) - 1

        self.edgeVertices = verticesOnEdge - 1
        self.coastVertices = verticesOnEdge[boundary] - 1
        self.coastStart = unit(vertices[self.coastVertices[:,0]])
        self.coastEnd = unit(vertices[self.coastVertices[:,1]])

        # great circle normals oriented from the start to the end vertex, for
        # testing if a point lies on the arc
        self.arcNormal = unit(np.cross(self.coastStart, self.coastEnd))

        # great circle normals pointing out of the water
        outwards = np.sum(self.arcNormal * unit(cells[waterCell]), axis=1) < 0.0
        self.coastNormal = np.where(outwards[:,None], self.arcNormal, -self.arcNormal)

        # cell centres and land mask of the unculled grid: a point is in the
        # Voronoi cell with the nearest centre
        fileGrid = Dataset(gridFilenameIn,"r")
        self.allCells = unit(np.stack([fileGrid.variables["xCell"][:],
                                       fileGrid.variables["yCell"][:],
                                       fileGrid.variables["zCell"][:]], axis=1))
        latCell = fileGrid.variables["latCell"][:]
        lonCell = fileGrid.variables["lonCell"][:]
        lonCell = np.where(lonCell > np.pi, lonCell - 2.0*np.pi, lonCell)
        self.allCellsLand = is_land(latCell, lonCell)
        fileGrid.close()

    def on_land(self, posn):

        return self.allCellsLand[np.argmax(self.allCells @ unit(posn))]

    def distance_to_coast(self, posn, earthRadius):

        # distance to the nearest coastal edge arc, and that edge
        point = unit(posn)

        normalDistance = np.arcsin(np.clip(np.abs(self.coastNormal @ point), 0.0, 1.0))

        # closest point on each great circle and whether it lies on the arc
        closest = unit(point - np.outer(self.coastNormal @ point, np.ones(3)) * self.coastNormal)
        onArc = (np.sum(np.cross(self.coastStart, closest) * self.arcNormal, axis=1) >= 0.0) & \
                (np.sum(np.cross(closest, self.coastEnd) * self.arcNormal, axis=1) >= 0.0)

        endDistance = np.minimum(np.arccos(np.clip(self.coastStart @ point, -1.0, 1.0)),
                                 np.arccos(np.clip(self.coastEnd @ point, -1.0, 1.0)))

        distance = np.where(onArc, normalDistance, endDistance)
        iEdge = np.argmin(distance)

        return distance[iEdge] * earthRadius, iEdge

    def normal_velocity(self, posn, u, v, iEdge):

        # velocity component along the coastal edge normal in the tangent plane
        point = unit(posn)
        lat = np.arcsin(point[2])
        lon = np.arctan2(point[1], point[0])
        east = np.array([-np.sin(lon), np.cos(lon), 0.0])
        north = np.array([-np.sin(lat)*np.cos(lon), -np.sin(lat)*np.sin(lon), np.cos(lat)])
        velocity = u * east + v * north

        tangentNormal = unit(self.coastNormal[iEdge] - np.dot(self.coastNormal[iEdge], point) * point)

        return np.dot(velocity, tangentNormal)

#-------------------------------------------------------------------------------

def read_namelist(filename):

    values = {}
    for line in open(filename,"r"):
        match = re.match(r"^\s*(config_\w+)\s*=\s*(.+?)\s*$", line)
        if (match is not None):
            values[match.group(1)] = match.group(2).strip("'\"")

    return values

#-------------------------------------------------------------------------------

def read_iceberg_output(testcase, geometry, earthRadius):

    filenames = sorted(glob.glob("./output_%s/icebergs_output.*" %(testcase)))
    if (len(filenames) == 0):
        return None

    output = {"times": [], "posn": [], "latIceberg": [], "lonIceberg": [],
              "uVelocityIceberg": [], "vVelocityIceberg": [], "statusIB": []}

    for filename in filenames:
        filein = Dataset(filename,"r")
        output["times"].append(filein.variables["daysSinceStartOfSim"][0])
        output["posn"].append(filein.variables["posnIBGeo"][0,0,:])
        for varname in ["latIceberg", "lonIceberg", "uVelocityIceberg", "vVelocityIceberg", "statusIB"]:
            output[varname].append(filein.variables[varname][0,0])
        filein.close()

    for varname in output:
        output[varname] = np.array(output[varname], dtype=float)

    output["speed"] = np.sqrt(output["uVelocityIceberg"]**2 + output["vVelocityIceberg"]**2)

    distances = [geometry.distance_to_coast(posn, earthRadius) for posn in output["posn"]]
    output["distance"] = np.array([distance for distance, iEdge in distances])
    output["iCoastEdge"] = np.array([iEdge for distance, iEdge in distances])
    output["normalVelocity"] = np.array([geometry.normal_velocity(posn, u, v, iEdge) for posn, u, v, iEdge in
                                         zip(output["posn"], output["uVelocityIceberg"],
                                             output["vVelocityIceberg"], output["iCoastEdge"])])
    output["onLand"] = np.array([geometry.on_land(posn) for posn in output["posn"]])

    return output

#-------------------------------------------------------------------------------

def read_log(testcase, suffix):

    text = ""
    for filename in sorted(glob.glob("./output_%s/log.seaice.*.%s" %(testcase, suffix))):
        text += open(filename,"r").read()

    return text

#-------------------------------------------------------------------------------

def check_coastal_test(testcase, test, output, earthRadius):

    checks = []

    def check(name, passed, detail):
        checks.append((name, bool(passed), detail))

    # expected abort
    if ("expectAbort" in test):

        logErr = read_log(testcase, "err")
        check("model stopped", test["expectAbort"] in logErr,
              "'%s' %s in error log" %(test["expectAbort"], "found" if test["expectAbort"] in logErr else "not found"))
        nOutput = 0 if output is None else len(output["times"])
        check("no motion after start", nOutput <= 1,
              "%i iceberg output files" %(nOutput))
        return checks

    if (output is None):
        check("output", False, "no iceberg output")
        return checks

    # tests common to all
    finite = all(np.all(np.isfinite(output[varname])) for varname in output)
    check("finite", finite, "no NaN or Inf in output")

    durationDays = float(test["duration"].split("_")[0].split("-")[2])
    check("run completed", abs(output["times"][-1] - durationDays) < 1.0e-6,
          "final time %.4f days" %(output["times"][-1]))

    check("iceberg active", np.all(output["statusIB"] == output["statusIB"][0]),
          "status unchanged")

    radiusError = np.max(np.abs(np.linalg.norm(output["posn"], axis=1) - earthRadius)) / earthRadius
    check("on earth radius", radiusError < 1.0e-12,
          "max | |posn| - R | / R = %.2e" %(radiusError))

    check("never on land", not np.any(output["onLand"]),
          "%i of %i outputs on land" %(np.sum(output["onLand"]), len(output["onLand"])))

    contact = output["distance"] < contactDistance
    check("reaches coast", np.any(contact),
          "min distance to coast = %.3e m" %(np.min(output["distance"])))
    if (not np.any(contact)):
        return checks
    iContact = np.argmax(contact)

    # no gap: an iceberg in contact is the coastal offset from the coast
    error = np.max(np.abs(output["distance"][contact] - coastalOffset))
    check("no gap at coast", error < 1.0e-4,
          "max |distance - %.0e m| in contact = %.2e m" %(coastalOffset, error))

    if (test["coastalType"] == "fixed"):

        speedContact = np.max(output["speed"][contact])
        check("stopped at coast", speedContact == 0.0,
              "max speed in contact = %g m/s" %(speedContact))

        if (test["velocityType"] == "none"):
            movement = np.max(np.linalg.norm(output["posn"][iContact:] - output["posn"][iContact], axis=1))
            check("stays at coast", movement == 0.0 and np.all(contact[iContact:]),
                  "max movement after contact = %g m" %(movement))
        else:
            fraction = np.mean(contact[iContact:])
            check("stays at coast", fraction == 1.0,
                  "in contact for %.1f%% of outputs after first contact" %(100.0*fraction))

    elif (test["coastalType"] == "slip"):

        if (test["velocityType"] == "none"):
            # stored velocity is along the coast. It is exactly along the coast
            # after a slip correction, but a fixed u, v in the local east/north
            # frame turns relative to the coast by about dlon sin(lat) (~2e-4)
            # each step, so the steps between slips have a small normal component
            moving = contact & (output["speed"] > 0.0)
            normalVelocity = np.max(np.abs(output["normalVelocity"][moving]) / output["speed"][moving])
            check("velocity along coast", normalVelocity < 1.0e-3,
                  "max |normal velocity| / speed in contact = %.2e" %(normalVelocity))

        if (testcase == "coast_slip_corner"):
            corner = np.array([np.cos(latCoast)*np.cos(lonCoast),
                               np.cos(latCoast)*np.sin(lonCoast),
                               np.sin(latCoast)])
            distanceCorner = np.arccos(np.clip(np.dot(unit(output["posn"][-1]), corner), -1.0, 1.0)) * earthRadius
            check("ends in corner", distanceCorner < 300.0e3,
                  "final distance to corner = %.1f km" %(distanceCorner/1000.0))
            check("slows in corner", output["speed"][-1] < output["speed"][0],
                  "speed %.3f m/s -> %.3f m/s" %(output["speed"][0], output["speed"][-1]))
        else:
            dLat = output["latIceberg"][-1] - output["latIceberg"][iContact]
            check("slides along coast", dLat > 0.0,
                  "latitude change after contact = %.4f rad" %(dLat))
            check("keeps moving", output["speed"][-1] > 0.0,
                  "final speed = %.3f m/s" %(output["speed"][-1]))

        if (test["velocityType"] == "momentum"):
            fraction = np.mean(contact[iContact:])
            check("stays at coast", fraction > 0.5,
                  "in contact for %.1f%% of outputs after first contact" %(100.0*fraction))

        nFallback = read_log(testcase, "out").count("Could not solve iceberg coastal slip")
        check("slip fallbacks", True, "%i fallbacks to fixed coastal movement" %(nFallback))

    return checks

#-------------------------------------------------------------------------------

def plot_coastal_test(testcase):

    test = coastalTests[testcase]
    earthRadius = float(read_namelist("namelist.seaice.%s" %(testcase))["config_earth_radius"])

    geometry = CoastalGeometry()
    output = read_iceberg_output(testcase, geometry, earthRadius)

    checks = check_coastal_test(testcase, test, output, earthRadius)

    allPassed = all(passed for name, passed, detail in checks)
    for name, passed, detail in checks:
        print("        %s: %s: %s (%s)" %(testcase, Fore.GREEN+"PASS"+Style.RESET_ALL if passed else Fore.RED+"FAIL"+Style.RESET_ALL, name, detail))

    if (output is None):
        return allPassed

    fig, axes = plt.subplots(1, 2, figsize=(12,5))

    # trajectory, ocean cell outlines and coastline
    lonVertex = np.where(geometry.lonVertex > np.pi, geometry.lonVertex - 2.0*np.pi, geometry.lonVertex)
    lonEdge = np.degrees(lonVertex[geometry.edgeVertices])
    latEdge = np.degrees(geometry.latVertex[geometry.edgeVertices])
    noWrap = np.abs(lonEdge[:,0] - lonEdge[:,1]) < 180.0
    cellOutlines = np.stack([np.stack([lonEdge[noWrap,0], latEdge[noWrap,0]], axis=1),
                             np.stack([lonEdge[noWrap,1], latEdge[noWrap,1]], axis=1)], axis=1)
    axes[0].add_collection(LineCollection(cellOutlines, colors="lightgrey", linewidths=0.5, zorder=0))
    for iEdge in range(0, len(geometry.coastVertices)):
        iVertex1, iVertex2 = geometry.coastVertices[iEdge]
        axes[0].plot(np.degrees([lonVertex[iVertex1], lonVertex[iVertex2]]),
                     np.degrees([geometry.latVertex[iVertex1], geometry.latVertex[iVertex2]]),
                     color="black", linewidth=1)
    lonIceberg = np.arctan2(output["posn"][:,1], output["posn"][:,0])
    latIceberg = np.arcsin(output["posn"][:,2] / np.linalg.norm(output["posn"], axis=1))
    axes[0].plot(np.degrees(lonIceberg), np.degrees(latIceberg), color="red", marker=".", markersize=3)
    axes[0].plot(np.degrees(lonIceberg[0]), np.degrees(latIceberg[0]), color="red", marker="o")
    margin = 5.0
    axes[0].set_xlim(np.degrees(np.min(lonIceberg)) - margin, np.degrees(np.max(lonIceberg)) + margin)
    axes[0].set_ylim(np.degrees(np.min(latIceberg)) - margin, np.degrees(np.max(latIceberg)) + margin)
    axes[0].set_aspect(1.0 / np.cos(np.mean(latIceberg)))
    axes[0].set_xlabel("Longitude (degrees)")
    axes[0].set_ylabel("Latitude (degrees)")
    axes[0].set_title("%s: %s" %(testcase, "PASS" if allPassed else "FAIL"))

    # distance to coast and speed
    axes[1].semilogy(output["times"], np.maximum(output["distance"], 1.0e-6), color="blue", label="distance to coast")
    axes[1].axhline(coastalOffset, color="blue", linestyle="dotted", label="coastal offset")
    axes[1].set_xlabel("Time (days)")
    axes[1].set_ylabel("Distance to coast (m)")
    axes[1].legend(loc="upper left")
    ax2 = axes[1].twinx()
    ax2.plot(output["times"], output["speed"], color="red", label="speed")
    ax2.plot(output["times"], output["normalVelocity"], color="green", label="normal velocity")
    ax2.set_ylabel("Velocity (m/s)")
    ax2.legend(loc="upper right")

    plt.tight_layout()
    plt.savefig("results_%s.png" %(testcase),dpi=300)
    plt.close(fig)

    return allPassed
