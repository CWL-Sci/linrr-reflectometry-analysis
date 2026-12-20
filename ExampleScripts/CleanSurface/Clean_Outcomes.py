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
import matplotlib.ticker as ticker

from TheMultiModule import *

ROOT_DIR= r'/home/cwei0031/ny25/Callum/'
RunCode ='Test_CleanClustering10'
OutDirName = ROOT_DIR+'Output_Pickles/Experiments/'+RunCode+'/Clean/'
PickleFiles=[]
for i in os.listdir(OutDirName):
    full_path = os.path.join(OutDirName, i)
    if os.path.isfile(full_path) and i.endswith('.p'):
        PickleFiles.append(full_path)
PickleFiles_Sort = sorted(PickleFiles, key=get_sort_key)
print(PickleFiles_Sort)

PickleOBJs=[]
for path in PickleFiles_Sort:
    with open(path,'rb') as file:
        OBJ=pickle.load(file)
        PickleOBJs.append(OBJ)


dpi=200
Return_Graphs='Save'
for Model_Obj in PickleOBJs:
    Clean_Overall_Corner_Plot_PNG(Model_Obj, dpi, Return_Graphs, OutDirName)

make_Par_Excel_Tables(PickleOBJs,OutDirName)

Clean_Ref_Plts_Overall(PickleOBJs, dpi, Return_Graphs,  OutDirName)

Clean_SLD_Plts_Overall(PickleOBJs, dpi, Return_Graphs, OutDirName)

Plot_LogBF_Chi_Clean(PickleOBJs, dpi, Return_Graphs, OutDirName)

best_idx=csv_export_BFs(PickleOBJs, OutDirName)

Clean_SLD_Plts_Best(PickleOBJs, dpi, Return_Graphs, OutDirName, best_idx)

Get_Selected_SLDpickel(PickleOBJs[best_idx], ROOT_DIR)

print('Graphing Done')