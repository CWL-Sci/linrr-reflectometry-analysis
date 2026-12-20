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

# prep WorK
RunCode = 'Test_CleanClustering10'
ROOT_DIR = r'/home/cwei0031/ny25/Callum/'
Data_Dir = ROOT_DIR+r'Reduced_Data/CleanContrasts/F_Reduced/R_2Angle/'
xlsE = ROOT_DIR+r'/Excel_Sheets/expDictALLrunsBetter_V7.xlsx'
xElec='F'
OutDir =ROOT_DIR+'Output_Pickles/Experiments/'+RunCode+'/Clean/'
Zed=np.arange(-50,1000)
QUANTILES=[0.159, 0.5, 0.841]
STATS='Median'

dfExp = pd.read_excel(xlsE, sheet_name='Exp')
dicExp = dfExp.to_dict('records')
dfMods = pd.read_excel(xlsE, sheet_name='Models')
dicMods = dfMods.to_dict('records')
dfModP = pd.read_excel(xlsE, sheet_name='Chem')
dicModP = dfModP.to_dict('records')
CleanPicklePaths=MK_Clean_Object(
    dicModP, dfMods, dicExp, ROOT_DIR, xElec, 
    RunCode, Data_Dir, OutDir, Zed, QUANTILES, 
    STATS, RunCode)
print(CleanPicklePaths)