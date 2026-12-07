import os.path
import json

## \class Settings
# this class gives an efficient way to build and write a json file from a dictionary to be able to
# script easily feellgood executable

class Settings(object):

    ## \brief creator
    # this is creator to build a nested dictionary to mimmic json settings
    def __init__(self,mshFileName):
        ## \brief dictionary
        # mySets is the strict equivalent to the json file needed by executable feellgood to run a
        # simulation, any (key,value) not corresponding to what is expected by feellgood is just
        # ignored.
        self.mySets = {
            "outputs": {},
            "mesh": {
                "filename": mshFileName,
                "volume_regions": {},
                "surface_regions": {}
            },
            "finite_element_solver": {},
            "demagnetizing_field_solver": {},
            "time_integration": {}
        }

    ## \brief getter
    # standard getter
    #
    def __getitem__(self,key):
        return self.mySets[key]

    ## \brief setter
    # (key,value) setter
    def __setitem__(self,key,value):
        self.mySets[key] = value

    ## \brief define recentering
    # direction and threshold input parameters defining recentering
    def recentering(self,direction,threshold):
        self.mySets["recentering"] = {
            "enable": True,
            "direction": direction,
            "threshold": threshold
        }

    ## \brief define absorbing ends
    # along axis ("X", "Y" or "Z"), over length (in meters) at each end of the union of the
    # selected volume regions (default: all of them), the damping increases up to alpha_max
    def absorbingEnds(self,axis,length,alpha_max=1.0,regions=None):
        self.mySets["absorbing_ends"] = {
            "enable": True,
            "axis": axis,
            "length": length,
            "alpha_max": alpha_max,
            "regions": regions if regions else []  # a region name or a list of region names
        }

    ## \brief create a new volume region
    # (key) , initialized with def values
    def createVolRegion(self,key):
        regions = self.mySets["mesh"]["volume_regions"]
        if key not in regions:
            regions[key] = {}
        return regions[key]

    ## \brief create a new surface region
    # (key) , initialized with def values
    def createSurfRegion(self,key):
        regions = self.mySets["mesh"]["surface_regions"]
        if key not in regions:
            regions[key] = {}
        return regions[key]

    ## \brief write json file
    # this method write a json file from the dictionary built by the creator
    def write(self,fileName):
        with open(fileName,'w') as outfile:
            json.dump(self.mySets,outfile,indent = 4)
        print("json file " + fileName + " generated.")
