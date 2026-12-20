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
from pathlib import Path
import sys
import re
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.ticker import ScalarFormatter, MaxNLocator, NullLocator


import matplotlib.transforms as transforms
from matplotlib.patches import Patch
from mpl_toolkits.axes_grid1 import make_axes_locatable
import matplotlib.colors as mcolors
from uncertainties import ufloat
import math
from scipy.stats import pearsonr
from scipy.ndimage import gaussian_filter as norm_kde
from refnx._lib import flatten
from dynesty import plotting as dyplot
import cv2
import statistics

from TheMultiModule import *

ROOT_DIR = r'/home/cwei0031/ny25/Callum/'
xlsE = r'/home/cwei0031/ny25/Callum/Excel_Sheets/expDictN2Purge_A1_Kin.xlsx'
OutDirName =r'/home/cwei0031/ny25_scratch2/callum/Output_Pickles/Experiments/N2Purge_A1/RunNum4/'

Echem_Path = r'/home/cwei0031/ny25/Callum/Echem/N2Purge_A_Echem1'
EchemStart=4841
ChargeStart=5484
ChargeStop=9223
zed=np.arange(300,1000)
RunNum=4
RunCode='N2Purge_A1'
UnderTitle=r'\n Electrode: b, GEIS: -15 mA, (2 M LiNTf$_2$, 0.65 M [P$_{6,6,6,14}$][NTf$_2$], 0.1 M C$_2$H$_5$OH, d8-THF, Ar$_{2 (sat)}$)'
Echem_Exp_Name=r'N$_2$ saturated system with -15 mA applied for $\it{ca.}$ 1 h:'
Prime_SLD_fit= r'N2Purge_A_Clean_15_initSLD.p'

RunObject= Make_Run_Object(OutDirName, RunCode, RunNum, zed, Dummy=False, EchemStart=EchemStart, ChargeStart=ChargeStart, ChargeStop=ChargeStop,  Echem_Path = Echem_Path)
# RunObject= pickle.load(open("pickle path",'rb'))
# RUN THE GRAPHING SCRIPTS 
Detail_Level = "Full Details" # options:Overview, Full Details
dpi=200
SubSample=15
Prime_SLD_fit= pickle.load(open(ROOT_DIR+r'Initial_SLDs/'+Prime_SLD_fit,"rb"))
Generate_Graphs_Experiment(RunObject, Detail_Level, Echem_Exp_Name, Prime_SLD_fit, OutDirName, dpi, SubSample, RunCode, RunNum)
# or use Generate_Graphs_Dummy
