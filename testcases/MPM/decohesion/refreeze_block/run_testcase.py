from create_forcing import create_forcing
from add_initial_area_volume_categories import add_initial_area_volume_categories

import sys, os

sys.path.append("../refreeze")
from run_model import run_model
from plot_decohesion import plot_decohesion

sys.path.append("../../../../utils/MPM/particle_initialization/")
from initial_particle_positions import initial_particle_positions

sys.path.append("../../../../utils/testcases")
from create_square_hex_mesh import create_square_hex_mesh
from create_square_quad_mesh import create_square_quad_mesh
from plot_mesh import plot_mesh

import argparse

#-------------------------------------------------------------------------------

def run_testcase(meshtype, logFilename=None):

    if (logFilename is not None):
        logFile = open(logFilename,"a")
        logFile.write("\nDecohesion test case\n")
        logFile.write(  "===================\n")
        logFile.flush()
    else:
        logFile = None

    print("Create grid")
    print("=================")
    if (meshtype == 'hex'):
        lx = 1150000.0
        ly = 800000.0
        x0 = 0.0
        y0 = 0.0
        dc = 50000.0
        gridFilename = create_square_hex_mesh(dc,
                                          lx, ly,
                                          x0, y0)
    elif (meshtype == 'quad'):
        lx = 1150000.0
        ly = 800000.0
        x0 = 0.0
        y0 = 0.0
        nx = 21
        ny = 16
        gridFilename = create_square_quad_mesh(nx, ny,
                                           lx, ly,
                                           x0, y0)

    plot_mesh(gridFilename)

    print("Sym link grid...")
    if (os.path.isfile("grid.nc")):
        os.system("rm grid.nc")
    os.symlink(gridFilename,"grid.nc")

    print("Create forcing...")
    print("=================")
    create_forcing(gridFilename)

    print("Create particles...")
    print("=================")
    if (meshtype == 'hex'):
       particleInitType = "number"
       particleInitNumber = "9"
       particlePositionInitType = "onePerEdge"
       particleGeometry = "block"
       sphereRadius = 1.0
       initial_particle_positions(gridFilename,
                                "particles.nc",
                                particleInitType,
                                particleInitNumber,
                                particlePositionInitType,
                                particleGeometry,
                                sphereRadius)
    elif (meshtype == 'quad'):
       particleInitType = "number"
       particleInitNumber = "4"
       particlePositionInitType = "even"
       particleGeometry = "block"
       sphereRadius = 1.0
       initial_particle_positions(gridFilename,
                                "particles.nc",
                                particleInitType,
                                particleInitNumber,
                                particlePositionInitType,
                                particleGeometry,
                                sphereRadius)

    print("Initialize particles...")
    print("=================")
    add_initial_area_volume_categories()

    print("Run model...")
    print("=================")
    run_model()

    print("Plot decohesion...")
    print("=================")
    plot_decohesion(gridFilename)

    if (logFile is not None):
        logFile.close()

#-------------------------------------------------------------------------------

if __name__ == "__main__":

    parser = argparse.ArgumentParser()

    parser.add_argument('-m', dest="meshtype", choices=["quad","hex"], default="quad")
    parser.add_argument('-l', dest='logFilename')

    args = parser.parse_args()

    run_testcase(args.meshtype, args.logFilename)
