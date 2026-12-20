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
from matplotlib.gridspec import GridSpec as gridspec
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
from dynesty import plotting as dyplot
import cv2
import umap
import hdbscan
from sklearn.preprocessing import StandardScaler
import itertools
import statistics
import matplotlib.font_manager as fm
from matplotlib.ticker import ScalarFormatter, MaxNLocator, NullLocator
from scipy.ndimage import gaussian_filter as norm_kde

from TheMultiModule import *

RunNum=0

RunCode = 'N2Purge_A1'

STATS='Median'
QUANTILES=[0.159, 0.5, 0.841]
ROOT_DIR = r'/home/cwei0031/ny25/Callum/'
OUT_DIR_ROOT = r'/home/cwei0031/ny25_scratch2/callum/'

xlsE = r'/home/cwei0031/ny25/Callum/Excel_Sheets/expDictN2Purge_A1_Kin.xlsx'

TdataFolB = ROOT_DIR +r'Reduced_Data/64300_A_IL_Ar_15mA_Kin/'
TdataFileTupSortedB = RtnSortedTup(TdataFolB)
KinNum = 64300
dfExp = pd.read_excel(xlsE, sheet_name='Exp')
dicExp = dfExp.to_dict('records')
dfMods = pd.read_excel(xlsE, sheet_name='Models')
dicMods = dfMods.to_dict('records')
dfModP = pd.read_excel(xlsE, sheet_name='Chem')
dicModP = dfModP.to_dict('records')

Prime_SLD_fit=pickle.load(open(ROOT_DIR +r'Initial_SLDs/N2Purge_A_Clean_15_initSLD.p',"rb"))
zed=np.arange(300,1000)

# set up time slices for next run
TrunLS = InitiateTslice(TdataFileTupSortedB, KinNum, dfMods, dicModP, dicExp, TdataFolB, zed, STATS, QUANTILES)
scale = Parameter(0, vary=False, bounds=(0, 1e6))

Initiate_Tsilces_NoSLDresidual(TrunLS, zed, scale, OUT_DIR_ROOT, dicExp, KinNum, RunNum)
print('Init Fin')