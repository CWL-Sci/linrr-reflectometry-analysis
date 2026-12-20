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


def runFitterOne_Parallel_pool(Tslice):
    if __name__ == '__main__':
        pool = mp.Pool()
        resultsLS = list(pool.map(fitMulti_pool, [obj for obj in Tslice.ObjectiveT]))
        pool.close()
        pool.join()      
        Tslice.ObjectiveT= [item[0] for item in resultsLS]
        Tslice.Res= [item[1] for item in resultsLS]
        Tslice = Update_Tslice(Tslice, 'Suppress')
        return(Tslice)

Tslice_Pickle=sys.argv[1]
print(Tslice_Pickle)
seg=str(re.findall(r"SegNum(\d+)", str(sys.argv[1]))[0])
Tslice=pickle.load(open(Tslice_Pickle,"rb")) 
RunNum=1
RunCode = 'N2Purge_A1'
ROOT_DIR = r'/home/cwei0031/ny25/Callum/'
OUT_DIR_ROOT = r'/home/cwei0031/ny25_scratch2/callum/'
xlsE = r'/home/cwei0031/ny25/Callum/Excel_Sheets/expDictN2Purge_A1_Kin.xlsx'

KinNum = 64300
dfExp = pd.read_excel(xlsE, sheet_name='Exp')
dicExp = dfExp.to_dict('records')
dfMods = pd.read_excel(xlsE, sheet_name='Models')
dicMods = dfMods.to_dict('records')
dfModP = pd.read_excel(xlsE, sheet_name='Chem')
dicModP = dfModP.to_dict('records')


Output = runFitterOne_Parallel_pool(Tslice)
Outfile=MK_Dir_Pickle_FILE(RunCode, OUT_DIR_ROOT, seg, dicExp, KinNum, RunNum)
pickle.dump(Output,Outfile) 
print('Fin')

