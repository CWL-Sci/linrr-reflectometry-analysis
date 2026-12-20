import numpy as np
import xlwings as xw
import openpyxl
import pandas as pd
import pickle
import dynesty
from dynesty import DynamicNestedSampler, plotting, utils
import os
from os import listdir, makedirs
from os.path import isfile, join
from refnx.analysis import Transform, CurveFitter, Objective, Model, Parameter, GlobalObjective,Parameters,possibly_create_parameter
from refnx.dataset import ReflectDataset, Data1D
from refnx.reflect import SLD, Slab, ReflectModel, Structure
import copy
import time
import multiprocessing as mp
from tqdm import tqdm
from pathlib import Path
import sys
import re
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
# mtransforms need correcting to transforms
import matplotlib.transforms as transforms
# import matplotlib.transforms as mtransforms
from matplotlib.patches import Patch
from mpl_toolkits.axes_grid1 import make_axes_locatable
import matplotlib.colors as mcolors
from uncertainties import ufloat
import math
from scipy.stats import pearsonr
from refnx._lib import flatten

from TheMultiModule import *

from multiprocessing import Pool

def runFitter_Mutithread(x, num_cores=None):
    '''
    Defines sampling method for analysis
    '''
    if num_cores is None:
        num_cores = cpu_count()  # Get the total number of cores
        
    with Pool(processes=num_cores) as pool:
        # Pass the queue_size explicitly
        dsampler = dynesty.DynamicNestedSampler(
            x.logl,
            x.prior_transform,
            ndim=len(x.varying_parameters()),
            bound='multi',
            sample='rslice',
            pool=pool,
            queue_size=num_cores
        )
        dsampler.run_nested(wt_kwargs={'pfrac': 1.0}, print_progress=False)
        Res = dsampler.results
    return (x, Res)
    
if __name__ == "__main__":
    Path=sys.argv[1]
    # Runing
    print(Path)
    Model_object=pickle.load(open(Path,"rb")) 
    GlobObj, Result = runFitter_Mutithread(Model_object.G_Objective, num_cores=24)
    Model_object.G_Objective=GlobObj
    Model_object.Clean_Res=Result 
    pickle.dump(Model_object,open(Path, 'wb'))
    print('Modeling fin')
    CleanObj=Make_Clean_Output_Without_Clustering(Model_object, 'Suppress')
    pickle.dump(CleanObj,open(Path, 'wb'))
    print('fin')
