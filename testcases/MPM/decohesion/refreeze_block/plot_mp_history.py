from netCDF4 import Dataset, chartostring
import matplotlib.pyplot as plt
import glob
import sys
import argparse
from tqdm import tqdm

sys.path.append("../../velocity_advection_test")
from parse_time_string import parse_time_string

secsToDays = 1.0 / 86400.0

#-------------------------------------------------------------------------------

def plot_mp_history(pointID, fieldname, nskip):

    plt.rcParams.update({
        "text.usetex": True,
        "font.family": "Times New Roman",
    })

    filenameTemplate = './output/particle*'
    filenames = sorted(glob.glob(filenameTemplate))

    t = []
    field = []

    #for filename in tqdm(filenames):
    for filename in filenames:

        filein = Dataset(filename,"r")

        xtime = filein.variables["xtime"][0,:]
        # convert xtime
        time = parse_time_string(xtime)
        time = time * secsToDays

        nParticles = len(filein.dimensions["nParticles"])
        if (pointID > nParticles):
           print('requested point id is greater than nParticles')
           exit()

        statusMP = filein.variables["statusMP"][0,:]
        if (statusMP[pointID-1] == 0):
           print('warning: status of mp %i is zero' %(pointID))

        fieldMP = filein.variables[fieldname][0,:]
        filein.close()

        t.append(time)
        field.append(fieldMP[pointID-1])

    fig, axis = plt.subplots()
    axis.plot(t, field, color='blue', linestyle="solid", label="mp="+str(pointID))
    axis.set_xlabel("Time (days)")
    axis.set_ylabel(fieldname)
    axis.legend()
    plt.tight_layout()
    plt.savefig("results_%s.png" %(fieldname),dpi=300)

#-------------------------------------------------------------------------------

if __name__ == "__main__":

    parser = argparse.ArgumentParser(description='')

    parser.add_argument('-np', dest='pointID', type=int, required=True, help='Input particle id for mp history plot')
    parser.add_argument('-fn', dest='fieldname', required=True, help='Input particle field for mp history plot')
    parser.add_argument('-n',  dest='nskip', type=int, default=1, help='Stride for plotting mp history')

    args = parser.parse_args()

    plot_mp_history(args.pointID,
                    args.fieldname,
                    args.nskip)
