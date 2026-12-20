# nessisary Imports:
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
import matplotlib.gridspec as gridspec
import matplotlib.transforms as transforms
from matplotlib.patches import Patch
from mpl_toolkits.axes_grid1 import make_axes_locatable
import matplotlib.colors as mcolors
from uncertainties import ufloat
import math
from scipy.stats import pearsonr
from refnx._lib import flatten
from dynesty import plotting as dyplot
import umap
import hdbscan
from sklearn.preprocessing import StandardScaler
import itertools
import statistics
import matplotlib.font_manager as fm
from matplotlib.ticker import ScalarFormatter, MaxNLocator, NullLocator
from scipy.ndimage import gaussian_filter as norm_kde
import matplotlib.ticker as ticker
'''

Clean  Surface Code

'''
class Clean_Model_Object_():
    """
    Container for clean surface reflectometry analysis results.
    
    Stores all data, models, and analysis outputs for a single structural
    model analyzed across multiple contrasts (e.g., different solvents).
    Includes clustering results for multimodal posteriors.
    
    Attributes
    ----------
    Contrast_Names : list of str
        Names of experimental contrasts (e.g., ['D2O', 'H2O', 'SMW'])
    FilePaths : list of str
        Paths to .dat files containing reflectivity data
    R_Dats : list of ndarray
        Reflectivity datasets [Q, R, dR] for each contrast
    G_Objective : refnx.analysis.GlobalObjective
        Combined objective function for all contrasts
    Clean_Res : dynesty.results.Results
        Dynamic nested sampling results (samples, logz, etc.)
    Logz : list of [float, float]
        [log evidence, log evidence error] from nested sampling
    BestSLDs : list of ndarray
        Selected SLD profiles for each contrast
    Quantiles : list of float
        Quantile levels for confidence intervals (e.g., [0.159, 0.5, 0.841])
    Stats : str
        Statistical estimator to use ('Best', 'Mean', or 'Median')
    Parameters_In : list of dict
        Parameter specifications with names, values, bounds, vary flags
    ModalityLabel : str
        Classification of posterior: 'Monomodal', 'Bimodal', 'Trimodal', 'Multimodal', or 'Noise'
    NumberOfModes : int
        Number of distinct modes identified by clustering
    OverallAnalysis : Clean_Mode object
        Analysis using all samples (including noise if present)
    ModeList : list of Clean_Mode objects
        Individual mode analyses, ordered by size (largest first)
    Noise : Noise object
        Information about noise detection and handling
    WeigthedSampleArray : ndarray
        Equally-weighted posterior samples (N_samples × N_params)
    ClusterLabelsList : list of str
        Cluster assignment for each sample ('Mode 1', 'Mode 2', ..., 'Noise')
    ReducedDimensionData : ndarray
        UMAP-reduced samples used for clustering
    Model_idx : int
        Index number of this model in comparison set
    Model_name : str
        Descriptive name of the structural model
    Zed : ndarray
        Distance array for SLD profile plotting (typically 0-1000 Å)
    OutDir : str
        Output directory path for saving results
    RunCode : str
        Unique identifier for this analysis run
    
    Notes
    -----
    This class is typically created by MK_Clean_Object() and populated
    during analysis. It serves as the main data structure for clean
    surface analysis, containing everything needed for model comparison
    and visualization.
    """
    def __init__(self, Contrast_Names=None, R_Dats=None, G_Objective=None, FilePaths=None, Clean_Res=None, Logz=None, 
                 BestSLDs=None, Quantiles=None, Stats=None, Parameters_In=None, ModalityLabel=None, NumberOfModes=None, 
                 OverallAnalysis=None, ModeList=None, Noise=None, WeigthedSampleArray=None,  ClusterLabelsList=None, 
                 ReducedDimensionData= None, Model_idx= None, Model_name= None, Zed= None, OutDir=None, RunCode=None):
        self.Contrast_Names = Contrast_Names
        self.FilePaths = FilePaths
        self.R_Dats = R_Dats
        self.G_Objective = G_Objective
        self.Clean_Res=Clean_Res
        self.Logz=Logz
        self.BestSLDs=BestSLDs
        self.Quantiles=Quantiles
        self.Stats=Stats
        self.Parameters_In=Parameters_In
        self.ModalityLabel=ModalityLabel
        self.NumberOfModes=NumberOfModes
        self.OverallAnalysis=OverallAnalysis
        self.ModeList=ModeList
        self.Noise=Noise
        self.WeigthedSampleArray=WeigthedSampleArray
        self.ClusterLabelsList=ClusterLabelsList
        self.ReducedDimensionData=ReducedDimensionData
        self.Model_idx=Model_idx
        self.Model_name=Model_name
        self.Zed=Zed
        self.OutDir=OutDir
        self.RunCode=RunCode
        """
        Contrast_Names - List; List of strings of contrast Names  
        FilePaths - List; Fliepaths string for the datasets .dat files
        R_Dats - list of NpArrays; Containing x and y values and errors for the reflection profiles of the data being analysed 
        G_Objective - Object; refnx global objective object for the analysis 
        Clean_Res - Object; Dynesty results object from the output of dynamic nested analysis
        Logz - List; [logz, logzerr] values for the dynamic nested sampling analysis
        BestSLD - List; List of SLD y-values chosen as the best profile for the modeling of the specific datasets [low error SLD, SLD plot, upper error SLD]
        Clean_zed - NpArray; x-values for the SLD profile production
        Quantiles - List; List of qunatiles to define the confidence intervals to the analysis
        Stats - String; a string used to use differnt stats in the processing of the analysis (options: 'Best', 'Mean', 'Median')
        ModalityLabel - String; A lable used to define to result of the clustering analysis (options: noise, monomodal, bimodal, trimodal, multimodal)
        NumberOfModes - integer; Values defining the number of modes determined by the clustering analysis 
        OverallAnalysis - Object; A mode object with the entire weighted (effective) samples used for the analysis. 
                        Used when monomodal hence also includes any noise present.
        ModeList - List; List of mode objects containing an ordered list of modes by number of samples contained in each mode with noise (if present) included at the end.        
        Noise - Object; Noise object containing bools of if noise is present in the clusting andlysi and if it is included in the analysis. 
        WeigthedSampleArray - NpArray; Array of entire weighted (effective) samples
        ClusterLabelsList - ClusterLabelsList; List of cluster labels coresponding to samples contained in WeigthedSampleArray with identifiers of the clusters they are included in. (options: Mode 1, Mode 2, Mode ... , Noise) 
        ReducedDimensionData - NpArray; Normalised reduced dimensional samples array used in the clustering analysis 
        Model_idx - int; index number of model
        Model_name - str; model name
        Zed - nparray; for x range of sld profiles
        OutDir - str; Output directory file path
        RunCode - str; analysis identifier
        """



# new
def runFitter(x):
    """
    Execute dynamic nested sampling for Bayesian parameter estimation.
    
    Uses the dynesty package to perform dynamic nested sampling with
    multi-ellipsoidal bounds and reflective slice sampling. This is the
    main fitting engine for all reflectometry analysis.
    
    Parameters
    ----------
    x : refnx.analysis.Objective
        Objective function containing the model, data, and likelihood.
        Must have logl, prior_transform, and varying_parameters methods.
    
    Returns
    -------
    tuple of (Objective, dict)
        x : The input objective (unchanged)
        Res : dynesty.results.Results object containing:
            - samples : posterior samples
            - logz : log evidence values
            - logzerr : log evidence errors
            - logwt : log weights
    
    Notes
    -----
    Sampling configuration:
    - Bounding: 'multi' (multi-ellipsoidal decomposition)
    - Sampling: 'rslice' (reflective slice sampling)
    - Weight kwargs: pfrac=1.0 (use all posterior mass)
    
    The dynamic nested sampler adaptively allocates samples to maximize
    information gain, making it efficient for complex posteriors.
    """
    dsampler = DynamicNestedSampler(
        x.logl,
        x.prior_transform,
        ndim=len(x.varying_parameters()),
        bound='multi',
        sample='rslice'
    )
    dsampler.run_nested(wt_kwargs={'pfrac': 1.0}, print_progress=True)
    Res = dsampler.results
    return (x, Res)
        
def estBck(data):
    """
    Estimate background reflectivity from high-Q tail of dataset.
    
    Analyzes the derivative of log(R) vs Q to identify the flat background
    region at high Q. Iterates backward from high Q until a significant
    change in slope is detected, indicating the transition from background
    to signal.
    
    Parameters
    ----------
    data : refnx.dataset.ReflectDataset
        Reflectivity dataset with attributes:
        - x : Q values (momentum transfer)
        - y : Reflectivity values
    
    Returns
    -------
    tuple of (float, int)
        bckEST : Estimated background level (average of tail region)
        len(DerivLS) : Number of points used in background estimation
    
    Notes
    -----
    Algorithm:
    1. Calculate d(log R)/dQ for the dataset
    2. Iterate backward, accumulating derivatives
    3. Stop when |mean(derivatives)| > 5 (threshold for slope change)
    4. Average the y-values in the identified background region
    
    The threshold of 5 is empirically determined for reflectivity data.
    Assumes background is at high Q where reflectivity is flat.
    """
    der = np.diff(np.log(data.y)) / np.diff(data.x)
    DerivLS = []
    for i, e in reversed(list(enumerate(der))):
        DerivLS.append(e)
        if i<len(data.x)-10:
            if abs(sum(DerivLS) / len(DerivLS))>5:
                break
    yLSbck = data.y[-len(DerivLS):]
    bckEST = sum(yLSbck) / len(yLSbck)
    return(bckEST, len(DerivLS))
    
def modOut(TmodD):
    '''
    Creates refnx models of up to 13 slabs for refnx objective creation 
    '''
    x=1
    for key, value in TmodD.items():
        globals()['slab%s' % x] = value
        x += 1
    if len(TmodD) == 1:
        structure = slab1
    elif len(TmodD) == 2:
        structure = slab1 | slab2
    elif len(TmodD) == 3:
        structure = slab1 | slab2 | slab3       
    elif len(TmodD) == 4:
        structure = slab1 | slab2 | slab3 | slab4
    elif len(TmodD) == 5:
        structure = slab1 | slab2 | slab3 | slab4 | slab5
    elif len(TmodD) == 6:
        structure = slab1 | slab2 | slab3 | slab4 | slab5 | slab6
    elif len(TmodD) == 7:
        structure = slab1 | slab2 | slab3 | slab4 | slab5 | slab6 | slab7
    elif len(TmodD) == 8:
        structure = slab1 | slab2 | slab3 | slab4 | slab5 | slab6 | slab7 | slab8
    elif len(TmodD) == 9:
        structure = slab1 | slab2 | slab3 | slab4 | slab5 | slab6 | slab7 | slab8 | slab9
    elif len(TmodD) == 10:
        structure = slab1 | slab2 | slab3 | slab4 | slab5 | slab6 | slab7 | slab8 | slab9 | slab10
    elif len(TmodD) == 11:
        structure = slab1 | slab2 | slab3 | slab4 | slab5 | slab6 | slab7 | slab8 | slab9 | slab10 | slab11
    elif len(TmodD) == 12:
        structure = slab1 | slab2 | slab3 | slab4 | slab5 | slab6 | slab7 | slab8 | slab9 | slab10 | slab11 | slab12
    elif len(TmodD) == 13:
        structure = slab1 | slab2 | slab3 | slab4 | slab5 | slab6 | slab7 | slab8 | slab9 | slab10 | slab11 | slab12 | slab13 
    return structure
    
def INIcompDict_Clean(dicModP, dfMods, ModelNum):
    """
    Initialize component dictionary for clean surface model construction.
    
    Creates refnx Slab objects with appropriate parameter sharing across
    contrasts. Handles shared roughness, contrast-specific SLDs, and
    parameter constraints.
    
    Parameters
    ----------
    dicModP : list of dict
        Parameter specifications with 'Param', 'val', 'min', 'max', 'Type'
        Organized as triplets: [thickness, SLD, roughness] for each component
    dfMods : pandas.DataFrame
        Model definitions with columns:
        - 'Contrast' : Contrast names and numbers
        - 'Structure' : Layer names
        - 'FreeVarPars' : Parameters to vary across contrasts
        - 'FixedPars' : Parameters to fix
    ModelNum : int
        Index of model to initialize
    
    Returns
    -------
    dict of {str: refnx.reflect.Slab}
        Keys: Component names (e.g., 'SiO2', 'Protein_D2O')
        Values: Slab objects with configured parameters
    
    Notes
    -----
    Parameter sharing logic:
    - Shared roughness: All interfaces share one roughness parameter
    - Free parameters: Create separate parameters for each contrast
      (e.g., 'h-THF', 'd-THF' for varying SLD)
    - Fixed parameters: Use same value across all contrasts
    
    Type codes in dicModP:
    - 'C' : Contrast (fronting/backing medium)
    - 'F' : Fixed (all parameters non-varying)
    - Other : Normal varying parameters
    """
    ConLSNum = dfMods["Contrast"][ModelNum].split('|')[1].split('_')
    ConLSNum = [int(x) for x in ConLSNum]
    ConLSName = dfMods["Contrast"][ModelNum].split('|')[0].split(',')
    ModSlabLS = dfMods["Structure"][ModelNum].split(',')
    FreeParsLS = dfMods["FreeVarPars"][ModelNum].split(',')
    FreeParsLSName = [x.split(' ')[0] for x in FreeParsLS]    
    FixedParsLS = dfMods["FixedPars"][ModelNum].split(',')


    compDict = {}
    sharedR_val = next((m for m in dicModP if m.get('Param') == 'shared_rough'), None).get('val')
    sharedR_min = next((m for m in dicModP if m.get('Param') == 'shared_rough'), None).get('min')
    sharedR_max = next((m for m in dicModP if m.get('Param') == 'shared_rough'), None).get('max')
    shared_rough = Parameter(sharedR_val, 'shared_rough', bounds=(sharedR_min,sharedR_max), vary=True)
    # Return Pars to share
    LStoSHARE = []
    xParsLS = ['scale', 'bkg']
    for i, param in enumerate(FreeParsLS):
        propertiesLS = ["thick", "sld", "rough"]
        if param not in xParsLS:
            for P in FreeParsLS:
                if P.split(" ")[0] == param.split(" ")[0]:
                    propertiesLS.remove(P.split(" ")[2])
            for z in propertiesLS:
                LStoSHARE.append(P.split(" ")[0]+" - "+z)
            xParsLS.append([x.split(" ")[0] for x in LStoSHARE][0])

    # create shared pars for slabs with free pars
    SharedParLS = [shared_rough]
    for a in LStoSHARE:
        shared_val = next((m for m in dicModP if m.get('Param') == a), None).get('val')
        shared_min = next((m for m in dicModP if m.get('Param') == a), None).get('min')
        shared_max = next((m for m in dicModP if m.get('Param') == a), None).get('max')
        TempSharedPar = Parameter(shared_val, a, bounds=(shared_min,shared_max), vary=True)
        SharedParLS.append(TempSharedPar)
    compDict = {}    
    for a, Param in enumerate(dicModP):
        if a % 3 == 0:
            a_chemName = Param.get('Param').split(' ')[0]
            a_Tini = Param.get('val')
            a_Tmin = Param.get('min')
            a_Tmax = Param.get('max')
            a_Sini = dicModP[a+1].get('val')
            a_Smin = dicModP[a+1].get('min')
            a_Smax = dicModP[a+1].get('max')
            a_Rini = dicModP[a+2].get('val')
            a_Rmin = dicModP[a+2].get('min')
            a_Rmax = dicModP[a+2].get('max')
            if a_chemName in ConLSName + ModSlabLS:
                if a_chemName not in FreeParsLSName:
                    temp = SLD(a_Sini,name=a_chemName)
                    temp_L = temp(a_Tini, a_Rini)
                    temp_L.thick.setp(bounds=(a_Tmin,a_Tmax), vary=True)
                    temp_L.rough.setp(bounds=(a_Rmin,a_Rmax), vary=True)
                    temp_L.sld.real.setp(bounds=(a_Smin,a_Smax), vary=True)
                    if Param.get('Type') == "C":
                        temp_L = temp(0, shared_rough)
                        temp_L.rough.setp(bounds=(sharedR_min,sharedR_max), vary=True)
                        if a_chemName == 'Air':
                            temp_L.sld.real.setp(vary=False)
                    if Param.get('Type') == "F":
                        temp_L.sld.real.setp(vary=False)
                        temp_L.thick.setp(vary=False)
                        temp_L.rough.setp(vary=False)
                    if Param.get('Param') in FixedParsLS:
                        temp_L.thick.setp(vary=False)
                    if dicModP[a+1].get('Param') in FixedParsLS:
                        temp_L.sld.real.setp(vary=False)
                    if dicModP[a+2].get('Param') in FixedParsLS:
                        temp_L.rough.setp(vary=False)
                    compDict["{0}".format(a_chemName)] = temp_L   

                if a_chemName in FreeParsLSName:
                    propLS = []
                    for m, n in enumerate(LStoSHARE):
                        if n.split(' ')[0] == a_chemName:
                            propLS.append(n.split(' ')[2])
                    if propLS == ['thick', 'rough']:
                        TparShare = SharedParLS[1+LStoSHARE.index(a_chemName+ " - thick")]
                        RparShare = SharedParLS[1+LStoSHARE.index(a_chemName+ " - rough")]
                        for Contrast in ConLSName:
                            temp = SLD(a_Sini,name=a_chemName+"_"+Contrast)
                            temp_L = temp(TparShare, RparShare)
                            temp_L.thick.setp(TparShare)
                            temp_L.rough.setp(RparShare)
                            temp_L.sld.real.setp(bounds=(a_Smin,a_Smax), vary=True)
                            if a_chemName+" - sld" in FixedParsLS:
                                temp_L.real.sld.setp(vary=False)
                            compDict["{0}".format(a_chemName+"_"+Contrast)] = temp_L  
                    if propLS == ['thick']:
                        TparShare = SharedParLS[1+LStoSHARE.index(a_chemName+ " - thick")]
                        for Contrast in ConLSName:
                            temp = SLD(a_Sini,name=a_chemName+"_"+Contrast)
                            temp_L = temp(TparShare, a_Rini)
                            temp_L.thick.setp(TparShare)
                            temp_L.rough.setp(bounds=(a_Rmin,a_Rmax), vary=True)
                            temp_L.sld.real.setp(bounds=(a_Smin,a_Smax), vary=True)
                            if a_chemName+" - sld" in FixedParsLS:
                                temp_L.real.sld.setp(vary=False)
                            if a_chemName+" - rough" in FixedParsLS:
                                temp_L.rough.setp(vary=False)
                            compDict["{0}".format(a_chemName+"_"+Contrast)] = temp_L  
                    if propLS == ['rough']:
                        RparShare = SharedParLS[1+LStoSHARE.index(a_chemName+ " - rough")]
                        for Contrast in ConLSName:
                            temp = SLD(a_Sini,name=a_chemName+"_"+Contrast)
                            temp_L = temp(a_Tini, RparShare)
                            temp_L.thick.setp(bounds=(a_Tmin,a_Tmax), vary=True)
                            temp_L.rough.setp(RparShare)
                            temp_L.sld.real.setp(bounds=(a_Smin,a_Smax), vary=True)
                            if a_chemName+" - sld" in FixedParsLS:
                                temp_L.real.sld.setp(vary=False)
                            if a_chemName+" - thick" in FixedParsLS:
                                temp_L.thick.setp(vary=False)
                            compDict["{0}".format(a_chemName+"_"+Contrast)] = temp_L  
                    if propLS == ['sld']:
                        SparShare = SharedParLS[1+LStoSHARE.index(a_chemName+ " - sld")]
                        for Contrast in ConLSName:
                            temp = SLD(SparShare,name=a_chemName+"_"+Contrast)
                            temp_L = temp(a_Tini, a_Rini)
                            temp_L.thick.setp(bounds=(a_Tmin,a_Tmax), vary=True)
                            temp_L.rough.setp(bounds=(a_Rmin,a_Rmax), vary=True)
                            temp_L.sld.real.setp(SparShare)
                            if a_chemName+" - rough" in FixedParsLS:
                                temp_L.rough.setp(vary=False)
                            if a_chemName+" - thick" in FixedParsLS:
                                temp_L.thick.setp(vary=False)
                            compDict["{0}".format(a_chemName+"_"+Contrast)] = temp_L  
                    if propLS == ['thick', 'sld']:
                        TparShare = SharedParLS[1+LStoSHARE.index(a_chemName+ " - thick")]
                        SparShare = SharedParLS[1+LStoSHARE.index(a_chemName+ " - sld")]
                        for Contrast in ConLSName:
                            temp = SLD(SparShare,name=a_chemName+"_"+Contrast)
                            temp_L = temp(TparShare, a_Rini)
                            temp_L.thick.setp(TparShare)
                            temp_L.rough.setp(bounds=(a_Rmin,a_Rmax), vary=True)
                            temp_L.sld.real.setp(SparShare)
                            if a_chemName+" - rough" in FixedParsLS:
                                temp_L.rough.setp(vary=False)
                            compDict["{0}".format(a_chemName+"_"+Contrast)] = temp_L  
                    if propLS == ['sld', 'rough']:
                        SparShare = SharedParLS[1+LStoSHARE.index(a_chemName+ " - sld")]
                        RparShare = SharedParLS[1+LStoSHARE.index(a_chemName+ " - rough")]
                        for Contrast in ConLSName:
                            temp = SLD(SparShare,name=a_chemName+"_"+Contrast)
                            temp_L = temp(a_Tini, RparShare)
                            temp_L.thick.setp(bounds=(a_Tmin,a_Tmax), vary=True)
                            temp_L.rough.setp(RparShare)
                            temp_L.sld.real.setp(SparShare)
                            if a_chemName+" - thick" in FixedParsLS:
                                temp_L.thick.setp(vary=False)
                            compDict["{0}".format(a_chemName+"_"+Contrast)] = temp_L  
                    if propLS == ['thick', 'sld', 'rough']:
                        SparShare = SharedParLS[1+LStoSHARE.index(a_chemName+ " - sld")]
                        RparShare = SharedParLS[1+LStoSHARE.index(a_chemName+ " - rough")]
                        TparShare = SharedParLS[1+LStoSHARE.index(a_chemName+ " - thick")]
                        for Contrast in ConLSName:
                            temp = SLD(SparShare,name=a_chemName+"_"+Contrast)
                            temp_L = temp(TparShare, RparShare)
                            temp_L.thick.setp(TparShare)
                            temp_L.rough.setp(RparShare)
                            temp_L.sld.real.setp(SparShare)
                            compDict["{0}".format(a_chemName+"_"+Contrast)] = temp_L                    
    return(compDict)
    
def PreFormatTheModel(dfMods, dicExp, global_objective, ConLSNum, ConLSName, ModSlabLS, dicModP):
    y=0
    ParDicLS = []
    for i, name in enumerate([par.name for par in global_objective.parameters.flattened(unique=True)]):
        if name in pd.DataFrame.from_dict(dicModP)["Param"].tolist():
            sol = ''
            if name in dfMods["FreeVarPars"][0].split(','):
                sol = '_' + next((m for m in dicExp if m.get('expNum') == ConLSNum[y]), None)['Sol']
                if name == 'bkg':
                    y+=1
            ParDic = {'name': name+sol, 'value':[par.value for par in global_objective.parameters.flattened(unique=True)][i], 'err': '', 'bounds':([par.bounds for par in global_objective.parameters.flattened(unique=True)][i].lb,[par.bounds for par in global_objective.parameters.flattened(unique=True)][i].ub), 'vary': [par.vary for par in global_objective.parameters.flattened(unique=True)][i]}
            ParDicLS.append(ParDic)
        else:
            if name.split(' ')[0].split('_')[0] in ModSlabLS:
                if name.split(' ')[2] in ('thick', 'sld', 'rough'):
                    ParDic = {'name': name, 'value':[par.value for par in global_objective.parameters.flattened(unique=True)][i], 'err': '', 'bounds':([par.bounds for par in global_objective.parameters.flattened(unique=True)][i].lb,[par.bounds for par in global_objective.parameters.flattened(unique=True)][i].ub), 'vary': [par.vary for par in global_objective.parameters.flattened(unique=True)][i]}
                    ParDicLS.append(ParDic)
    return(ParDicLS)

def MkModLs(dicModP, dfMods, ConLSNum, dicExp, ModSlabLS, FreeParsLSName, ModelNum):
    """
    Construct list of refnx Structure objects for all contrasts.
    
    Builds the layer structure for each experimental contrast, handling
    parameter sharing and orientation (positive vs negative angle).
    
    Parameters
    ----------
    dicModP : list of dict
        Parameter specifications
    dfMods : pandas.DataFrame
        Model definitions
    ConLSNum : list of int
        Experiment numbers for each contrast
    dicExp : list of dict
        Experiment metadata with 'expNum', 'Sol', 'Angle'
    ModSlabLS : list of str
        Layer names in the structure
    FreeParsLSName : list of str
        Parameters that vary across contrasts
    ModelNum : int
        Model index
    
    Returns
    -------
    tuple of (list, dict)
        ModLS : List of refnx.reflect.Structure objects (one per contrast)
        compDict : Component dictionary from INIcompDict_Clean
    
    Notes
    -----
    For each contrast:
    1. Select appropriate components (shared or contrast-specific)
    2. Build structure using modOut (handles up to 13 layers)
    3. Set reverse_structure=True for negative angles (substrate on top)
    
    Example structure: Air | SiO2 | Protein | D2O
    - Air, SiO2: Shared across contrasts
    - Protein: May vary (different SLD in D2O vs H2O)
    - D2O/H2O: Contrast-specific
    """
    compDict = INIcompDict_Clean(dicModP, dfMods, ModelNum)
    ModLS = []
    for x in ConLSNum:
        recordExp = next((m for m in dicExp if m.get('expNum') == int(x)), None)
        xSol = recordExp['Sol']
        xAng = recordExp['Angle']
        TmodD = {}
        for y in ModSlabLS:
            if y in FreeParsLSName:
                for key, value in compDict.items():
                    if key == y+"_"+xSol:
                        TmodD["{0}".format(key)] = value             
            else:
                for key, value in compDict.items():
                    if key == y:
                        TmodD["{0}".format(key)] = value 
        for key, value in compDict.items():
            if key == xSol:
                TmodD["{0}".format(key)] = value
        structure = modOut(TmodD)       
        if xAng > 0:
            structure.reverse_structure=True
        ModLS.append(structure)
    return(ModLS, compDict)
# Adding roughness constraint
class Roughness_Residual:
    """
    Physical constraint enforcing roughness ≤ 0.5 × thickness.
    
    Implements a hard constraint in the log-posterior to prevent
    unphysical models where interface roughness exceeds layer thickness.
    
    Attributes
    ----------
    ConstraintPars : list of [list, list]
        [0] : List of thickness parameters for each layer
        [1] : List of roughness parameters for each interface
    
    Methods
    -------
    __call__(model, data)
        Evaluate constraint, returning 0 if satisfied, -inf if violated
    
    Notes
    -----
    Physical justification:
    Interface roughness represents the width of the transition region
    between layers. If roughness exceeds layer thickness, the layer
    structure becomes ill-defined.
    
    The constraint is: r_i ≤ 0.5 × min(t_{i-1}, t_i)
    where r_i is roughness at interface i, and t are layer thicknesses.
    
    Fronting and backing media have infinite thickness, so their
    roughness is unconstrained.
    """
    def __init__(self, ConstraintPars=None):
        self.ConstraintPars = ConstraintPars

    def __call__(self, model, data):
        #constraining the roughness to half thickness
        ts = [p.value for p in self.ConstraintPars[0]]
        rs = [p.value for p in self.ConstraintPars[1]]

        ts[0] = ts[-1] = np.inf
        
        for i, r in enumerate(rs):
            if i == 0:
                # roughness of fronting medium is never used anywhere
                continue
            if r > 0.5 * ts[i - 1] or r > 0.5 * ts[i]:
                return -np.inf
        return 0

def INIgolbObj_New(ConLSNum, dicModP, dicExp, ROOT_DIR, ModLS, Data_Dir):
    """
    Initialize global objective for multi-contrast analysis.
    
    Creates refnx Objective for each contrast and combines them into
    a GlobalObjective for simultaneous fitting. Estimates background
    and applies roughness constraints.
    
    Parameters
    ----------
    ConLSNum : list of int
        Experiment numbers for contrasts to include
    dicModP : list of dict
        Parameter specifications
    dicExp : list of dict
        Experiment metadata with 'expNum', 'fileName', etc.
    ROOT_DIR : str
        Root directory (currently unused)
    ModLS : list of refnx.reflect.Structure
        Structure objects from MkModLs
    Data_Dir : str
        Directory containing .dat files
    
    Returns
    -------
    refnx.analysis.GlobalObjective
        Combined objective for all contrasts with:
        - Individual objectives for each dataset
        - Shared parameters linked across contrasts
        - Background estimated from data
        - Scale factor with bounds
        - Roughness constraint applied
    
    Notes
    -----
    For each contrast:
    1. Load reflectivity data from .dat file
    2. Create ReflectModel with appropriate structure
    3. Estimate background using estBck (from high-Q tail)
    4. Set scale bounds (from dicModP)
    5. Apply roughness ≤ 0.5×thickness constraint
    6. Use logY transform (fit in log space)
    
    GlobalObjective enables:
    - Simultaneous fitting of all contrasts
    - Parameter sharing across datasets
    - Combined likelihood calculation
    """
    objLS = []
    for count, a in enumerate(ConLSNum):
        recordExp = next((m for m in dicExp if m.get('expNum') == a), None)
        xFile = recordExp['fileName']
        xElec = recordExp['Electrode']
        xExpr = recordExp['Experiment']
        xCont = recordExp['Sol']
        xFilePath = Data_Dir + str(xFile)
        data = ReflectDataset(xFilePath)
        model = ReflectModel(ModLS[count])
        strc = model.structure
        thick_rough = [[l.thick for l in strc],[l.rough for l in strc]]
        bkg, pointsUSED = estBck(data)
        minBkg = bkg*0.5
        maxBkg = bkg*1.5
        Scale = next((m for m in dicModP if m.get('Param') == 'scale'), None).get('val')
        minScale = next((m for m in dicModP if m.get('Param') == 'scale'), None).get('min')
        maxScale = next((m for m in dicModP if m.get('Param') == 'scale'), None).get('max')
        model.scale.setp(Scale, vary=True, bounds=(minScale,maxScale))
        model.bkg.setp(bkg, vary=True, bounds=(minBkg,maxBkg))

        # add roughness constraint
        logp_extra_class = Roughness_Residual(ConstraintPars=thick_rough)
        
        objective = Objective(
            model, 
            data, 
            transform=Transform('logY'), 
            logp_extra=logp_extra_class
        )

        objLS.append(objective)
    global_objective = GlobalObjective(objLS)
    return(global_objective)


def Dimensional_Reducer_(scaled_data, Number_Reduced_Dimensions):
    """
    Reduce dimensionality of parameter space using UMAP.
    
    Projects high-dimensional posterior samples into a lower-dimensional
    space that preserves local structure, making clustering more effective.
    
    Parameters
    ----------
    scaled_data : ndarray, shape (N_samples, N_params)
        Standardized posterior samples (from Reweight_Scale_Samples)
    Number_Reduced_Dimensions : int
        Target dimensionality (typically 2-7)
    
    Returns
    -------
    ndarray, shape (N_samples, Number_Reduced_Dimensions)
        Dimensionally-reduced samples preserving manifold structure
    
    Notes
    -----
    UMAP (Uniform Manifold Approximation and Projection) is used because:
    - Preserves both local and global structure better than PCA
    - Handles non-linear manifolds in parameter space
    - More robust than t-SNE for clustering applications
    
    A small jitter (1e-3) is added to avoid numerical issues when
    samples lie exactly on a simplex.
    """ 
    jitter_amount = 1e-3
    j_data= scaled_data + np.random.uniform(-jitter_amount, jitter_amount, size=scaled_data.shape)
    # Reduce samples into X-d parameter space
    reducer = umap.UMAP(n_components=Number_Reduced_Dimensions)
    reduced_data=reducer.fit_transform(j_data)
    return reduced_data
    

def Make_Clean_Output_Without_Clustering(Model_object, Return_Graphs):
    """
    Analyze posterior without clustering (assume monomodal).
    
    Processes dynesty results treating the entire posterior as a single
    mode. Use when clustering is unnecessary or fails.
    
    Parameters
    ----------
    Model_object : Clean_Model_Object_
        Must contain Clean_Res (dynesty results)
    Return_Graphs : str
        Graph output mode ('Suppress', 'Show', or 'Save')
    
    Returns
    -------
    Clean_Model_Object_
        Updated with:
        - Logz : [log evidence, error]
        - OverallAnalysis : Clean_Mode object for full posterior
        - WeigthedSampleArray : Reweighted samples
    
    Notes
    -----
    Use this function when:
    - Posterior is known to be monomodal
    - Clustering fails or is too slow
    - Quick analysis is needed
    
    Skips multimodality detection, treating all samples as one mode.
    """ 
    Result=Model_object.Clean_Res
    model_index =Model_object.Model_idx
    wt_sample_array, scaled_data=Reweight_Scale_Samples(Result)
    OverallAnalysis=Clean_Overall_Analysis(Model_object, wt_sample_array)
    Model_object.Logz=[Result['logz'][-1],Result['logzerr'][-1]]
    Model_object.OverallAnalysis=OverallAnalysis
    Model_object.WeigthedSampleArray=wt_sample_array
    return(Model_object)





def Make_Clean_Output(Model_object, Return_Graphs):
    # conduct cluster analysis and make mode object 
    Result=Model_object.Clean_Res
    model_index =Model_object.Model_idx
    cluster_labels, label_list, Best_Method_Index, Assement_String, noise, Modality, NumberOfModes, wt_sample_array, reduced_data, Mode_Samples_Dict_Array = Clean_Clusterer(Model_object, Return_Graphs)
    Mode_Samples_Dict_Array=Get_wt_Clustered_Samples(label_list, wt_sample_array)
    OverallAnalysis=Clean_Overall_Analysis(Model_object, wt_sample_array)
    Mode_List= Make_Clean_Mode_List(Model_object, Mode_Samples_Dict_Array, wt_sample_array)
    NoiseAnal=AssessNoise(noise, NumberOfModes)
    Model_object.Logz=[Result['logz'][-1],Result['logzerr'][-1]]
    Model_object.ModalityLabel=Modality
    Model_object.NumberOfModes=NumberOfModes
    Model_object.OverallAnalysis=OverallAnalysis
    Model_object.ModeList=Mode_List
    Model_object.Noise=NoiseAnal
    Model_object.WeigthedSampleArray=wt_sample_array
    Model_object.ClusterLabelsList=label_list
    Model_object.ReducedDimensionData=reduced_data
    return(Model_object)


def Clean_Clusterer(Model_object, Return_Graphs, R_dim_ls=None, HDBSCAN_arg_ls=None):
    """
    Detect and analyze multimodality in posterior distributions using clustering.
    
    Performs dimensionality reduction (UMAP) followed by density-based clustering
    (HDBSCAN) to identify distinct modes in the posterior. Tests multiple
    clustering configurations and selects the best result based on quality metrics.
    
    Parameters
    ----------
    Model_object : Clean_Model_Object_
        Contains:
        - Clean_Res : dynesty results with posterior samples
        - G_Objective : refnx global objective for parameter bounds
        - Quantiles : confidence interval levels
    Return_Graphs : str
        'Suppress' : No plots
        'Show' : Display plots interactively
        'Save' : Save plots as PNG files
    R_dim_ls : list of int, optional
        Dimensionalities to test for UMAP reduction. Default: [3, 5, 7]
    HDBSCAN_arg_ls : list of list, optional
        HDBSCAN parameters [min_samples, min_cluster_size_fraction, epsilon]
        Default: [[1, .01, 50], [1, .01, 20], [1, .01, 10], [1, .01, 4]]
    
    Returns
    -------
    tuple of (ndarray, list, int, str, bool, str, int, ndarray, ndarray, dict)
        cluster_labels : Numerical cluster assignments (-1 for noise)
        label_list : String labels ('Mode 1', 'Mode 2', ..., 'Noise')
        Best_Method_Index : Index of selected clustering method
        Assement_String : 'Clusterer succeeded' or 'Clusterer failed'
        noise : True if noise points detected
        Modality : 'Monomodal', 'Bimodal', 'Trimodal', or 'Multimodal'
        NumberOfModes : Number of distinct modes found
        wt_sample_array : Reweighted posterior samples
        reduced_data : Dimensionally-reduced data used for clustering
        Mode_Samples_Dict_Array : Dict mapping mode labels to sample arrays
    
    Notes
    -----
    Clustering quality assessment:
    1. Noise fraction < 30%
    2. Primary mode contains > 40% of non-noise samples
    3. Inter-mode separation > 15% of parameter range
    
    The algorithm tries up to 3 attempts with different configurations,
    selecting the method that maximizes the number of well-separated modes.
    """
    Result=Model_object.Clean_Res
    Weighted_Samples, scaled_data=Reweight_Scale_Samples(Result)

    # For normalising the median innter mode parameter distances
        # With min and max of dataset 
    # Parameter_Mins_Array=np.min(Weighted_Samples, axis=0)
    # Parameter_Maxs_Array=np.max(Weighted_Samples, axis=0)
        # With upper and lower bounds of parameters 
    Parameter_Mins_Array, Parameter_Maxs_Array = Get_Vary_Pars_Bounds(Model_object.G_Objective)

    if R_dim_ls == None:
        Number_Reduced_Dimensions_List=[3,5,7]
    else:
        Number_Reduced_Dimensions_List=R_dim_ls
    if HDBSCAN_arg_ls == None:
        Cluster_Samples_Arguments_List=[[1, .01, 50], [1, .01, 20], [1, .01, 10], [1, .01, 4]]#IDK why raising [x,min samples in mode (fraction), x] prevents clustering ???
    else:
        Cluster_Samples_Arguments_List=HDBSCAN_arg_ls
    Clustering_Attempt_Number = 1
    while Clustering_Attempt_Number < 3:
        Noise_Fraction_List=[]
        Mode_1_Fraction_Excluding_Noise_List=[]
        Number_of_Modes_List=[]
        Mode_Clustered_Samples_Dictionary_List=[]
        Clustering_Success_Outcome_List= []
        label_list_list = []
        cluster_labels_list =[]
        reduced_data_list = []
        Method_Number=0
        for Number_Reduced_Dimensions in Number_Reduced_Dimensions_List:
            for Cluster_Samples_Arguments in Cluster_Samples_Arguments_List:
                Method_Number+=1
                reduced_data=Dimensional_Reducer_(scaled_data, Number_Reduced_Dimensions)
                reduced_data_list.append(reduced_data)
                cluster_labels=Cluster_Samples(reduced_data, Cluster_Samples_Arguments[0], Cluster_Samples_Arguments[1], Cluster_Samples_Arguments[2])
                cluster_labels_list.append(cluster_labels)
                if -1 in cluster_labels:
                    noise=True
                else:
                    noise=False
                # Convert cluster_labels (numerical representation into strings titling the clusters in priority order
                label_list=Get_Label_List(cluster_labels, noise)
                label_list_list.append(label_list)
                Unique_Cluster_Labels=list(set(label_list))
                if noise:
                    Unique_Cluster_Labels.remove('Noise')
                    Noise_Fraction=label_list.count("Noise")/len(label_list)
                    if "Mode 1" in label_list:
                        Mode_1_Fraction_Excluding_Noise= label_list.count("Mode 1")/(len(label_list)-label_list.count("Noise"))
                    else:
                        Mode_1_Fraction_Excluding_Noise=0
                else:
                    Noise_Fraction=0
                    Mode_1_Fraction_Excluding_Noise=label_list.count("Mode 1")/len(label_list)
    
                Number_of_Modes=len(Unique_Cluster_Labels)
                
                Noise_Fraction_List.append(Noise_Fraction)
                Mode_1_Fraction_Excluding_Noise_List.append(Mode_1_Fraction_Excluding_Noise)
                Number_of_Modes_List.append(Number_of_Modes)
    
                Mode_Samples_Dict = {}
                Mode_Size_List=[]
                for label in Unique_Cluster_Labels:
                    Mode_Sample_Len= sum(1 for item in label_list if item == label)
                    Mode_Size_List.append(Mode_Sample_Len)
                Sorted_Cluster_Labels = [x for x, _ in sorted(zip(Unique_Cluster_Labels, Mode_Size_List), key=lambda pair: pair[1], reverse=True)]
                if noise:
                    Sorted_Cluster_Labels.append('Noise')
                for Mode_Label in Sorted_Cluster_Labels:
                    Mode_Samples_Dict[Mode_Label] = []
                for key, row in zip(label_list, Weighted_Samples):
                    Mode_Samples_Dict[key].append(row)
                     
                Mode_Samples_Dict_Array = {key: np.array(value) for key, value in Mode_Samples_Dict.items()}
                Mode_Clustered_Samples_Dictionary_List.append(copy.deepcopy(Mode_Samples_Dict_Array))
                
                # get median inter modal median parameter disatances (normalised with par bounds lower upper, or data min and maxes as above) 
            
                Normalised_Mode_Inter_Parameter_Distances_Array_List = Get_Median_Inter_Mode_Par_Dist_Normalised(Sorted_Cluster_Labels, Mode_Samples_Dict_Array, Parameter_Mins_Array, Parameter_Maxs_Array)

                
                # vet cluerter results based on simple rules: 1 - noise < 30%, 2 - Mode 1 size % of assigned samples > 40 %, 3 - At least 1 median parameter intermode distance btween each mode > 10 % of the posterior range
                Clustering_Assement_Outcome_String = Assess_Clustering_Success(Noise_Fraction, Mode_1_Fraction_Excluding_Noise, Number_of_Modes, Normalised_Mode_Inter_Parameter_Distances_Array_List)
                Clustering_Success_Outcome_List.append(Clustering_Assement_Outcome_String)
                
                #  Display graphs?
                if Return_Graphs != 'Suppress':
                    # Broken for clean????
                    Clean_Shorthand_Reduced_Dimension_Corner_Plot_PNG(
                        Model_object, Method_Number, Sorted_Cluster_Labels, reduced_data, 
                        label_list, Clustering_Assement_Outcome_String, Return_Graphs, 
                        Clustering_Attempt_Number, 200)
                    Clean_Shorthand_Corner_Plot_PNG(
                        Model_object, Method_Number, Sorted_Cluster_Labels, Weighted_Samples, 
                        Mode_Samples_Dict_Array, Clustering_Assement_Outcome_String, Return_Graphs, 
                        Clustering_Attempt_Number, 200)


        Assement_String, Best_Method_Index, Clustering_Attempt_Number = Select_Best_Clustering_Outcome(Clustering_Success_Outcome_List, Number_of_Modes_List, Mode_1_Fraction_Excluding_Noise_List, Clustering_Attempt_Number)
        if Assement_String == 'Clusterer succeeded':
            break
        else:
            Assement_String == 'Clusterer failed'

    if Assement_String == 'Clusterer succeeded':
        cluster_labels=cluster_labels_list[Best_Method_Index]
        label_list=label_list_list[Best_Method_Index]
        reduced_data = reduced_data_list [Best_Method_Index]
        Mode_Samples_Dict_Array = Mode_Clustered_Samples_Dictionary_List[Best_Method_Index]
    else:
        cluster_labels= [-1]*len(Weighted_Samples)
        label_list= ['Noise']*len(Weighted_Samples)
        reduced_data = reduced_data_list [0]
        Mode_Samples_Dict_Array = {'Noise': Weighted_Samples}
        
    noise, Modality, NumberOfModes = Assess_Modeality(cluster_labels)
    
    return cluster_labels, label_list, Best_Method_Index, Assement_String, noise, Modality, NumberOfModes, Weighted_Samples, reduced_data, Mode_Samples_Dict_Array



def Get_Clean_Chi2_CIs(Ref_ls, Obj_ls):
    # make chi squared object with different statistical methods and errors as the analysis 
    Chis_ls=[]
    for i, Ref in enumerate(Ref_ls):
        model= Obj_ls[i].model(Obj_ls[i].data.x, x_err=Obj_ls[i].data.x_err)
        y,y_err, model = Obj_ls[i]._data_transform(model)
        Chi2_Best=weighted_chi2(y1=y, y2=Ref.Best, err_y1=y_err)
        Chi2_Best_StdDev_err=weighted_chi2(y1=y, y2=Ref.Best, err_y1=y_err, err_y2=Ref.Wt_StdDev)
        Chi2_Wt_Mean=weighted_chi2(y1=y, y2=Ref.Wt_Mean, err_y1=y_err)
        Chi2_Wt_Mean_StdDev_err=weighted_chi2(y1=y, y2=Ref.Wt_Mean, err_y1=y_err, err_y2=Ref.Wt_StdDev)
        Chi2_Median=weighted_chi2(y1=y, y2=Ref.Median, err_y1=y_err)
        Chi2_Median_CI_err=weighted_chi2(y1=y, y2=Ref.Median, err_y1=y_err, err_y2=Ref.UpperCI-Ref.LowerCI)
        Chi2s=Chi_out(Best=Chi2_Best, Best_StdDev_err=Chi2_Best_StdDev_err, Wt_Mean=Chi2_Wt_Mean, Wt_Mean_StdDev_err=Chi2_Wt_Mean_StdDev_err, Median=Chi2_Median, Median_CI_err=Chi2_Median_CI_err)
        Chis_ls.append(Chi2s)
    return(Chis_ls)

class Clean_Mode():
    """
    Statistical analysis results for a single mode or full posterior.
    
    Contains SLD profiles, reflectivity curves, parameter estimates,
    and goodness-of-fit statistics computed using various estimators
    (best fit, weighted mean, median, confidence intervals).
    
    Attributes
    ----------
    ModeLabel : str
        Identifier: 'Total Posterior Analysis', 'Mode 1', 'Mode 2', ..., or 'Noise'
    SampleArray : ndarray, shape (N_samples, N_params)
        Posterior samples belonging to this mode
    PosteriorFraction : float
        Fraction of total samples in this mode (0 to 1)
    SLDs : list of Plots_out objects
        SLD profile for each contrast with multiple estimators:
        - Best : Highest likelihood profile
        - Wt_Mean : Weighted mean profile
        - Wt_StdDev : Weighted standard deviation
        - LowerCI, Median, UpperCI : Confidence interval bounds
    Refs : list of Plots_out objects
        Reflectivity curves for each contrast (same structure as SLDs)
    Par : Pars_out object
        Parameter estimates with multiple estimators
    Chis : list of Chi_out objects
        Chi-squared values for each contrast using different estimators:
        - Best, Wt_Mean, Median : Central estimates
        - With/without model uncertainty included
    
    Notes
    -----
    Multiple estimators are provided to assess robustness:
    - Best: Maximum likelihood (optimistic)
    - Wt_Mean: Posterior mean (balanced)
    - Median: Posterior median (robust to outliers)
    - CI: Confidence intervals (conservative)
    
    For monomodal posteriors, OverallAnalysis and ModeList[0] are similar.
    For multimodal posteriors, each mode represents a distinct solution.
    """
    def __init__(self, ModeLabel=None, SampleArray=None, PosteriorFraction=None, SLDs=None, Refs=None, Par=None, Chis=None):
        self.ModeLabel=ModeLabel
        self.SampleArray=SampleArray
        self.PosteriorFraction=PosteriorFraction
        self.SLDs=SLDs
        self.Refs=Refs
        self.Par=Par
        self.Chis=Chis
        """
        ModeLabel - String; Lable of the mode (Options: Overall Analysis, Mode 1, Mode ... , Noise)
        SampleArray - NpArray; Array of weighted (effective) samples included in the mode
        PosteriorFraction - Float; Fraction of weighted (effective) smaples in the modfe vs number of total weighted (effective) samples 
        SLDs - List; List of Plots_out objects including the different analysis types used to extract the SLD plots and errors for each contrast
        Refs - List; List of Plots_out objects including the different analysis types used to extract the Reflection plots and errors for each contrast
        Par - Object; Pars_out object including the different analysis types used to extract the parameter values and errors plots
        Chis - List; List of Chi_out objects including the values from refelction data produced with different analysis types used to extract plots and different error inclusion  for each contrast
        """    
def Make_Clean_Mode_List(Model_object, Mode_Samples_Dict_Array, wt_sample_array):
    # Analyse the posterior data samples from the spearate modes in the dynamic nested analysis runand retrun a list of mode objects
    zed=Model_object.Zed
    Quantiles=Model_object.Quantiles
    # define list for the modes to be added
    Mode_List=[]
    TempObj=copy.deepcopy(Model_object.G_Objective)
    # copy the refnx objective model for the specific model being analysed to reuse the structure 
    for Label in Mode_Samples_Dict_Array:
        wt_Clustered_Samples=Mode_Samples_Dict_Array[Label]
        # set up lists for making arrays of plot values of each contrast 
        SLDarrays=[]
        REFarrays=[]
        for i in TempObj.objectives:
            SLDarrays.append([])
            REFarrays.append([])      
        #Best SLD & REF y value list setups
        Best_SLDs=[]
        Best_REFs=[]
        # iterate through all mode samples changing the objective object parameter values to that of the current samples
        for idx, sample in enumerate(wt_Clustered_Samples):
            for i, param in enumerate(TempObj.varying_parameters()):
                param.setp(value=sample[i])
            # get reflection plot y vals
            for i, Objective in enumerate(TempObj.objectives):
                null, null, REFprofY = Objective._data_transform(Objective.model(Objective.data.x, x_err=Objective.data.x_err))
                # get SLD plot y-vals
                SLDprofY=Objective.model.structure.sld_profile(z=zed)[1]
                SLDarrays[i].append(SLDprofY)
                REFarrays[i].append(REFprofY)    
                # add best y vals for ref and sld plots 
                if idx == len(wt_sample_array)-1:
                    Best_SLD= np.transpose(np.array(SLDprofY))
                    Best_REF= np.transpose(np.array(REFprofY))
                    Best_SLDs.append(Best_SLD)
                    Best_REFs.append(Best_REF)
            # define the best parameters from the best likelyhood sample
            if idx == len(wt_sample_array)-1:
                Best_PAR= np.transpose(np.array(sample))

        # get CIs,median, mean, sd, and best values for SLD plots of each contrast
        TempSLD_ls=[]
        for i, SLDarray in enumerate(SLDarrays):
            SLD_CIs=get_CIs(SLDarray, Quantiles)
            SLD_Mean_Stds=Get_Mean_StdDevs(SLDarray)
            SLD_Vals=np.vstack((SLD_Mean_Stds, SLD_CIs))
            SLD_Vals=np.vstack((Best_SLDs[i], SLD_Vals))
            TempSLD=Plots_out(xVals=zed, Best=SLD_Vals[0], Wt_Mean=SLD_Vals[1], Wt_StdDev=SLD_Vals[2], LowerCI=SLD_Vals[3], Median=SLD_Vals[4], UpperCI=SLD_Vals[5])
            TempSLD_ls.append(TempSLD)
        # get CIs,median, mean, sd, and best values for Ref plots of each contrast
        TempRef_ls=[]
        for i, REFarray in enumerate(REFarrays):
            REF_CIs=get_CIs(REFarray, Quantiles)
            REF_Mean_Stds=Get_Mean_StdDevs(REFarray)
            REF_Vals=np.vstack((REF_Mean_Stds, REF_CIs))
            REF_Vals=np.vstack((Best_REFs[i], REF_Vals))
            TempRef=Plots_out(xVals=TempObj.objectives[i].data.x, Best=REF_Vals[0], Wt_Mean=REF_Vals[1], Wt_StdDev=REF_Vals[2], LowerCI=REF_Vals[3], Median=REF_Vals[4], UpperCI=REF_Vals[5])
            TempRef_ls.append(TempRef)
        # get CIs,median, mean, sd, and best values for all model parameters
        PAR_CIs=get_CIs(wt_Clustered_Samples, Quantiles)
        # get weighted mean and weighted standard deviation values for  parameters
        PAR_Mean_Stds=Get_Mean_StdDevs(wt_Clustered_Samples)
        # combine means and confidence interval arrays
        PAR_Vals=np.vstack((PAR_Mean_Stds, PAR_CIs))
        # combine best and other stats numpy arrays
        PAR_Vals=np.vstack((Best_PAR, PAR_Vals))
        # get list of string for parameter values
        ParNames=[]
        for Par in TempObj.varying_parameters():
            ParNames.append(Par.name)
        # add the names to the parameter values analysis array
        PAR_Vals=np.vstack((np.array(ParNames), PAR_Vals))
        # set values for each of the plot objects, parameter object, the mode and the Chi object  
        TempPar=Pars_out(Names=PAR_Vals[0] , Best=PAR_Vals[1], Wt_Mean=PAR_Vals[2], Wt_StdDev=PAR_Vals[3], LowerCI=PAR_Vals[4], Median=PAR_Vals[5], UpperCI=PAR_Vals[6])
        #Make mode instance
        TempMode=Clean_Mode(ModeLabel=Label, SampleArray=wt_Clustered_Samples, PosteriorFraction=len(wt_Clustered_Samples)/len(wt_sample_array), SLDs=TempSLD_ls, Refs=TempRef_ls, Par=TempPar)

        TempMode.Chis=Get_Clean_Chi2_CIs(TempMode.Refs, TempObj.objectives)
        Mode_List.append(TempMode)
    return(Mode_List)

def Clean_Overall_Analysis(Model_object, wt_sample_array):
    # Analyse the entire posterior data samples from the dynamic nested analysis run 
    zed=Model_object.Zed
    Quantiles=Model_object.Quantiles
    # copy the refnx objective model for the specific model being analysed to reuse the structure 
    TempObj=copy.deepcopy(Model_object.G_Objective)
    # set up lists for making arrays of plot values of each contrast 
    SLDarrays=[]
    REFarrays=[]
    for i in TempObj.objectives:
        SLDarrays.append([])
        REFarrays.append([])    

    #Best SLD & REF y value list setups
    Best_SLDs=[]
    Best_REFs=[]
    # iterate through all mode samples changing the objective object parameter values to that of the current samples
    for idx, sample in enumerate(wt_sample_array):
        for i, param in enumerate(TempObj.varying_parameters()):
            param.setp(value=sample[i])
        # get reflection plot y vals
        for i, Objective in enumerate(TempObj.objectives):
            null, null, REFprofY = Objective._data_transform(Objective.model(Objective.data.x, x_err=Objective.data.x_err))
            # get SLD plot y-vals
            names=[j.name for j in  Objective.model.structure.parameters]
            if 'Air' in names:
                Tobj=copy.deepcopy(Objective)
                Tobj.model.structure.reverse_structure=False    
                SLDprofY=Tobj.model.structure.sld_profile(z=zed)[1]
            else:
                SLDprofY=Objective.model.structure.sld_profile(z=zed)[1]
            SLDarrays[i].append(SLDprofY)
            REFarrays[i].append(REFprofY)
            # add best y vals for ref and sld plots 
            if idx == len(wt_sample_array)-1:
                Best_SLD= np.transpose(np.array(SLDprofY))
                Best_REF= np.transpose(np.array(REFprofY))
                Best_SLDs.append(Best_SLD)
                Best_REFs.append(Best_REF)
        # define the best SLD, reflection plots and parameters from the best likelyhood sample
        if idx == len(wt_sample_array)-1:
            Best_PAR= np.transpose(np.array(sample))

    # get CIs,median, mean, sd, and best values for SLD plots of each contrast
    TempSLD_ls=[]
    for i, SLDarray in enumerate(SLDarrays):
        SLD_CIs=get_CIs(SLDarray, Quantiles)
        SLD_Mean_Stds=Get_Mean_StdDevs(SLDarray)
        SLD_Vals=np.vstack((SLD_Mean_Stds, SLD_CIs))
        SLD_Vals=np.vstack((Best_SLDs[i], SLD_Vals))
        TempSLD=Plots_out(xVals=zed, Best=SLD_Vals[0], Wt_Mean=SLD_Vals[1], Wt_StdDev=SLD_Vals[2], LowerCI=SLD_Vals[3], Median=SLD_Vals[4], UpperCI=SLD_Vals[5])
        TempSLD_ls.append(TempSLD)
    # get CIs,median, mean, sd, and best values for Ref plots of each contrast
    TempRef_ls=[]
    for i, REFarray in enumerate(REFarrays):
        REF_CIs=get_CIs(REFarray, Quantiles)
        REF_Mean_Stds=Get_Mean_StdDevs(REFarray)
        REF_Vals=np.vstack((REF_Mean_Stds, REF_CIs))
        REF_Vals=np.vstack((Best_REFs[i], REF_Vals))
        TempRef=Plots_out(xVals=TempObj.objectives[i].data.x, Best=REF_Vals[0], Wt_Mean=REF_Vals[1], Wt_StdDev=REF_Vals[2], LowerCI=REF_Vals[3], Median=REF_Vals[4], UpperCI=REF_Vals[5])
        TempRef_ls.append(TempRef)
    # get CIs,median, mean, sd, and best values for all model parameters
    PAR_CIs=get_CIs(wt_sample_array, Quantiles)
    # get weighted mean and weighted standard deviation values for  parameters
    PAR_Mean_Stds=Get_Mean_StdDevs(wt_sample_array)
    # combine means and confidence interval arrays
    PAR_Vals=np.vstack((PAR_Mean_Stds, PAR_CIs))
    # combine best and other stats numpy arrays
    PAR_Vals=np.vstack((Best_PAR, PAR_Vals))
    # get list of string for parameter values
    ParNames=[]
    for Par in TempObj.varying_parameters():
        ParNames.append(Par.name)
    # add the names to the parameter values analysis array
    PAR_Vals=np.vstack((np.array(ParNames), PAR_Vals))
    # set values for each of the plot objects, parameter object, the mode and the Chi object  
    TempPar=Pars_out(Names=PAR_Vals[0] , Best=PAR_Vals[1], Wt_Mean=PAR_Vals[2], Wt_StdDev=PAR_Vals[3], LowerCI=PAR_Vals[4], Median=PAR_Vals[5], UpperCI=PAR_Vals[6])
    #Make mode instance
    TempMode=Clean_Mode(ModeLabel='Total Posterior Analysis', SampleArray=wt_sample_array, PosteriorFraction=len(wt_sample_array)/len(wt_sample_array), SLDs=TempSLD_ls, Refs=TempRef_ls, Par=TempPar)
    TempMode.Chis=Get_Clean_Chi2_CIs(TempMode.Refs, TempObj.objectives)
    return(TempMode)


def Clean_Shorthand_Corner_Plot_PNG(Model_object, Method_Number, Sorted_Cluster_Labels, Weighted_Samples, Mode_Samples_Dict_Array, 
                                    Clustering_Assement_Outcome_String, Return_Graphs, Clustering_Attempt_Number, dpi):
    ModelNumber=Model_object.Model_idx
    SmoothFactor=0.02
    if len(Sorted_Cluster_Labels)>6:
        num_modes=len(Sorted_Cluster_Labels)
        cmap = plt.get_cmap('tab20')
        colors = [cmap(i) for i in range(num_modes)]
        color_map = {}
        for i in range(num_modes):
            mode_name = f'Mode {i+1}'
            color_map[mode_name] = mcolors.to_hex(colors[i])
        color_map['Noise'] = 'k'
    else:
        color_map = {'Mode 1': 'mediumblue', 'Mode 2': 'blueviolet', 'Mode 3': 'violet', 'Mode 4': 'deeppink', 'Mode 5': 'lightpink', 'Noise': 'k'} 
    color_list=[color_map[val] for val in Sorted_Cluster_Labels][::-1]
    ALPHA=0.005
    # Extract all weighted samples.
    samples = Weighted_Samples.T
    
    # Determine plotting bounds.
    span=[]
    for parmeterValues in samples:
        span.append((np.min(parmeterValues), np.max(parmeterValues)))
    # Slice samples based on provided `dims`.
    ndim, nsamps = samples.shape
    
    # Set labels
    Parameters_List=[]
    for item in Model_object.Parameters_In:
        if item.get('vary') is True:
            Parameters_List.append(item.get('name'))
    Parameter_Labels=[]
    for Parameter in Parameters_List:
        if 'shared' in Parameter:
            Parameter_Labels.append(r'Surface RMS Roughness / $\AA$')
        elif 'rough' in Parameter:
            Parameter_Labels.append(Parameter.split()[0]+r' RMS Roughness / $\AA$')
        elif 'thick' in Parameter:
            Parameter_Labels.append(Parameter.split()[0]+r' Thickness / $\AA$')
        elif 'sld' in Parameter:
            Parameter_Labels.append(Parameter.split()[0]+r' SLD / $10^{-6} \AA^{-2}$')
        elif 'scale' in Parameter:
            Parameter_Labels.append(Parameter.split('_')[1]+r' Scale Factor')
        elif 'bkg' in Parameter:
            Parameter_Labels.append(Parameter.split('_')[1]+r' Background')
            
    labels = Parameter_Labels
    # Smoothing for density plots
    smooth = [SmoothFactor for i in range(ndim)]
    
    # Setup axis layout (from `corner.py`).
    factor = 2.0  # size of side of one panel
    lbdim = 0.5 * factor  # size of left/bottom margin
    # trdim = 0.5*factor # size of top/right margin
    trdim = 0.5*factor + 0.05 * factor * (ndim-5)  # size of top/right margin
    whspace = 0.05  # size of width/height margin
    plotdim = factor * ndim + factor * (ndim - 1.) * whspace  # plot size
    dim = lbdim + plotdim + trdim  # total size
    
    # Initialize figure.
    fig, axes = _make_subplots(ndim, ndim, dim, dim)
    
    # Format figure.
    lb = lbdim / dim
    tr = (lbdim + plotdim) / dim
    fig.subplots_adjust(left=lb,
                        bottom=lb,
                        right=tr,
                        top=tr,
                        wspace=whspace,
                        hspace=whspace)
    
    Basefontsize=10
    scale_fontsize=Basefontsize*(plotdim/8)
    # Plotting.
    for i in range(ndim):
        ax = axes[i, i]
    
        # Plot the 1-D marginalized posteriors.
    
        # Setup axes
        ax.set_xlim(span[i])
        ax.xaxis.set_major_locator(MaxNLocator(5, prune="lower"))
        ax.yaxis.set_major_locator(NullLocator())
        # Label axes.
        sf = ScalarFormatter(useMathText=False)
        ax.xaxis.set_major_formatter(sf)
        if i < ndim - 1:
           ax.set_xticklabels([])
        else:
            rotate_ticks(ax, 'x')
            ax.set_xlabel(labels[i])
            # ax.set_xlabel(labels[i], **label_kwargs)
            ax.xaxis.set_label_coords(0.5, -0.3)
        # Generate distribution.
        sx = smooth[i]
        # Oversample the data relative to the
        # smoothing filter by a factor of 10, then use a Gaussian
        # filter to smooth the results.
        bins = int(round(10. / sx))
        for idx, mode in enumerate(reversed(Sorted_Cluster_Labels)):
            x=Mode_Samples_Dict_Array[mode].T[i]
            n, b = np.histogram(x,
                                bins=bins,
                                range=np.sort(span[i]))
            n = norm_kde(n, 10.)
            b0 = 0.5 * (b[1:] + b[:-1])
            n, b, _ = ax.hist(b0,
                              bins=b,
                              weights=n,
                              range=np.sort(span[i]),
                              color=color_list[idx],
                              alpha=0.25
                             )
            # Plot medians.
            if mode != 'Noise':
                q = np.median(x)
                ax.axvline(q, lw=2, ls="dashed", color=color_list[idx])
            if idx == len(Sorted_Cluster_Labels)-1:
                # Set titles.
                if mode != 'Noise':
                    fmt = "{{0:{0}}}".format('.2f').format
                    title = r"${{{0}}}$"
                    title = title.format(fmt(q))
                    title = "{0}\n{1}".format(labels[i], title)
                    ax.set_title(title, fontsize=Basefontsize)
                else:
                    title = labels[i]
                    ax.set_title(title, fontsize=Basefontsize)
                   
    
        for j in range(ndim):
            if ndim == 1:
                ax = axes
            else:
                ax = axes[i, j]
    
            # Plot the 2-D marginalized posteriors.
    
            # Setup axes.
            if j > i:
                ax.set_frame_on(False)
                ax.set_xticks([])
                ax.set_yticks([])
                continue
            elif j == i:
                continue
    
            ax.xaxis.set_major_locator(
                MaxNLocator(5, prune="lower"))
            ax.yaxis.set_major_locator(
                MaxNLocator(5, prune="lower"))
            # Label axes.
            sf = ScalarFormatter(useMathText=False)
            ax.xaxis.set_major_formatter(sf)
            ax.yaxis.set_major_formatter(sf)
            if i < ndim - 1:
                ax.set_xticklabels([])
            else:
                rotate_ticks(ax, 'x')
                ax.set_xlabel(labels[j])
                # ax.set_xlabel(labels[j], **label_kwargs)
                ax.xaxis.set_label_coords(0.5, -0.3)
            if j > 0:
                ax.set_yticklabels([])
            else:
                rotate_ticks(ax, 'y')
                ax.set_ylabel(labels[i])
                # ax.set_ylabel(labels[i], **label_kwargs)
                ax.yaxis.set_label_coords(-0.3, 0.5)
            for idx, mode in enumerate(reversed(Sorted_Cluster_Labels)):
                x=Mode_Samples_Dict_Array[mode].T[j]
                y=Mode_Samples_Dict_Array[mode].T[i]
                ax.scatter(x, y, s=1, color=color_list[idx], alpha=.05)
            SPAN=[span[j], span[i]]
            ax.set_xlim(SPAN[0])
            ax.set_ylim(SPAN[1])
    
    # add mode lable ledgend:
    MODE_LABELS=[]
    for mode in Sorted_Cluster_Labels:
        MODE_LABELS.append(mode+" - Posterior Fraction: "+ f"{(len(Mode_Samples_Dict_Array[mode].T[0])/nsamps):.{2}f}")
    legend_handles = [plt.Line2D([], [], color=color_list[::-1][i], label=label) for i, label in enumerate(MODE_LABELS)]
    fig.legend(handles=legend_handles, loc='center right', fontsize=scale_fontsize*.8, title = "Modes", title_fontsize =scale_fontsize, frameon = False, labelspacing=2)
    titleText="Corner plot depicting posterior distribution of clean model "+str(ModelNumber+1)+" clustered using method "+str(Method_Number)+".\n"+Clustering_Assement_Outcome_String
    fig.suptitle(titleText, wrap=True, fontsize=scale_fontsize*.8)

    if Return_Graphs == 'Show':
        plt.show()
    elif Return_Graphs == 'Save':
        OutDirName=Model_object.OutDir
        ClusteringDir=OutDirName+'/Graphs/ClusterMethodPlots/Corner/Model_'+str(ModelNumber+1)+'/'
        if not os.path.exists(ClusteringDir):
            os.makedirs(ClusteringDir)
        plt.savefig(ClusteringDir+'Model_'+str(ModelNumber+1)+'_Attempt_'+str(Clustering_Attempt_Number)+'_Method_'+str(Method_Number)+'_Corner.png', dpi=dpi)
    plt.close(fig)
    del fig


def Clean_Shorthand_Reduced_Dimension_Corner_Plot_PNG(Model_object, Method_Number, Sorted_Cluster_Labels, reduced_data, 
                                                      label_list, Clustering_Assement_Outcome_String, Return_Graphs, 
                                                      Clustering_Attempt_Number, dpi):
    Model_Number=Model_object.Model_idx
    SmoothFactor=0.02
    if len(Sorted_Cluster_Labels)>6:
        num_modes=len(Sorted_Cluster_Labels)
        cmap = plt.get_cmap('tab20')
        colors = [cmap(i) for i in range(num_modes)]
        color_map = {}
        for i in range(num_modes):
            mode_name = f'Mode {i+1}'
            color_map[mode_name] = mcolors.to_hex(colors[i])
        color_map['Noise'] = 'k'
    else:
        color_map = {'Mode 1': 'mediumblue', 'Mode 2': 'blueviolet', 'Mode 3': 'violet', 'Mode 4': 'deeppink', 'Mode 5': 'lightpink', 'Noise': 'k'} 
    color_list=[color_map[val] for val in Sorted_Cluster_Labels][::-1]
    ALPHA=0.005
    
    red_wt_sample_array=reduced_data
    Mode_Reduced_Samples_Dict_Array=Get_wt_Clustered_Samples(label_list, red_wt_sample_array)
    ModeList=Sorted_Cluster_Labels
    color_list=[color_map[val] for val in ModeList][::-1]

    # Extract all weighted reduced dimension samples.
    samples = reduced_data.T
    # Determine plotting bounds.
    span=[]
    for parmeterValues in samples:
        span.append((np.min(parmeterValues), np.max(parmeterValues)))
    # Slice samples based on provided `dims`.
    ndim, nsamps = samples.shape
    # Set labels
    labels=[]
    for Value in range(1,10):
        if Value<=ndim:
            labels.append('Dimension '+str(Value)+r' / a.u.')
    
    # Setup axis layout (from `corner.py`).
    factor = 2.0  # size of side of one panel
    lbdim = 0.5 * factor  # size of left/bottom margin
    # trdim = 0.5*factor # size of top/right margin
    trdim = 0.5*factor + 0.05 * factor * (ndim-5)  # size of top/right margin
    whspace = 0.05  # size of width/height margin
    plotdim = factor * ndim + factor * (ndim - 1.) * whspace  # plot size
    dim = lbdim + plotdim + trdim  # total size
    
    # Initialize figure.
    fig, axes = _make_Reduced_Dimension_subplots(ndim, ndim, dim, dim)
    
    # Format figure.
    lb = lbdim / dim
    tr = (lbdim + plotdim) / dim
    fig.subplots_adjust(left=lb,
                        bottom=lb,
                        right=tr,
                        top=tr,
                        wspace=whspace,
                        hspace=whspace)
    
    Basefontsize=10
    scale_fontsize=Basefontsize*(plotdim/8)

    # Plotting.
    if ndim == 2:
        ax = axes[0,0]
        for idx, mode in enumerate(reversed(ModeList)):
            x=Mode_Reduced_Samples_Dict_Array[mode].T[0]
            y=Mode_Reduced_Samples_Dict_Array[mode].T[1]
            ax.scatter(x, y, s=1, color=color_list[idx], alpha=.05)
        ax.set_xlim(span[0])
        ax.set_ylim(span[1])
        ax.set_xlabel(labels[0])
        ax.set_ylabel(labels[1])
    
    
    for i in range(ndim-1):
        for j in range(ndim-1):
        # for j in range(ndim-1, 1,-1):
            ax = axes[i, j]
    
            # Plot the 2-D marginalized posteriors.
    
            # Setup axes.
            if j > i:
                ax.set_frame_on(False)
                ax.set_xticks([])
                ax.set_yticks([])
                continue
                
    
            # Label axes.
            if i < ndim - 2:
                ax.set_xticklabels([])
            else:
                ax.set_xticklabels([])
                ax.set_xlabel(labels[j])
            if j > 0:
                ax.set_yticklabels([])
            else:
                ax.set_yticklabels([])
                ax.set_ylabel(labels[i+1])
            for idx, mode in enumerate(reversed(ModeList)):
                x=Mode_Reduced_Samples_Dict_Array[mode][:, j]
                y=Mode_Reduced_Samples_Dict_Array[mode][:, i+1]
                ax.scatter(x, y, s=1, color=color_list[idx], alpha=.05)
            SPAN=[span[j], span[i+1]]
            ax.set_xlim(SPAN[0])
            ax.set_ylim(SPAN[1])


    # add mode lable ledgend:
    MODE_LABELS=[]
    for mode in Sorted_Cluster_Labels:
        MODE_LABELS.append(mode+" - Posterior Fraction: "+ f"{(len(Mode_Reduced_Samples_Dict_Array[mode].T[0])/nsamps):.{2}f}")
    legend_handles = [plt.Line2D([], [], color=color_list[::-1][i], label=label) for i, label in enumerate(MODE_LABELS)]
    if ndim==2:
        ax.legend(handles=legend_handles, loc='upper right', fontsize="small", title = "Modes", title_fontsize ="small", labelspacing=2, facecolor='lightgray')
    elif ndim==3:
        fig.legend(handles=legend_handles, loc=(0.6, 0.7), fontsize="small", title = "Modes", title_fontsize ="small", labelspacing=2, frameon = False)
    else:
        fig.legend(handles=legend_handles, loc='center right', fontsize="small", title = "Modes", title_fontsize ="small", frameon = False, labelspacing=2)

        
    titleText="Corner plot depicting a dimensional reduction of the posterior distribution model "+str(Model_Number+1)+" clustered using method "+str(Method_Number)+".\n"+Clustering_Assement_Outcome_String
    fig.suptitle(titleText, wrap=True, fontsize="small")

    if Return_Graphs == 'Show':
        plt.show()
    elif Return_Graphs == 'Save':
        OutDirName=Model_object.OutDir
        ClusteringDir=OutDirName+'/Graphs/ClusterMethodPlots/Reduced/Model_'+str(Model_Number+1)+'/'
        if not os.path.exists(ClusteringDir):
            os.makedirs(ClusteringDir)
        plt.savefig(ClusteringDir+'Model_'+str(Model_Number+1)+'_Attempt_'+str(Clustering_Attempt_Number)+'_Method_'+str(Method_Number)+'_Reduced_Corner.png', dpi=dpi)
    plt.close(fig)
    del fig

# initisalising pickles needs putting in the .py for moving to scratch
def MK_Dir_Pickle_FILE_Clean(RunCode, OUT_DIR_ROOT, xElec, ModelNum):
    '''
    Make outfile and create directory
    '''
    out_file_name = OUT_DIR_ROOT+r'Output_Pickles/Experiments/'+RunCode+'/Clean/'+str(xElec)+'_'+RunCode +'_'+str(ModelNum)+'.p'
    if Path(OUT_DIR_ROOT+r'Output_Pickles/Experiments/'+RunCode+'/Clean/').exists()==False:
        os.makedirs(OUT_DIR_ROOT+r'Output_Pickles/Experiments/'+RunCode+'/Clean/')
    Outfile = open(out_file_name,'wb')
    return(Outfile, out_file_name)


# need to feed out
def MK_Clean_Object(dicModP, dfMods, dicExp, OUT_DIR_ROOT, RunCode, Data_Dir, OutDir, Zed, QUANTILES, STATS, RUNCODE, xElec):
    Clean_Pickel_Paths=[]
    for ModelNum in range(0, len(dfMods['Model'])):
        modelname=dfMods["Model"][ModelNum]
        ConLSNum = dfMods["Contrast"][ModelNum].split('|')[1].split('_')
        ConLSNum = [int(x) for x in ConLSNum]
        ConLSName = dfMods["Contrast"][ModelNum].split('|')[0].split(',')
        ModSlabLS = dfMods["Structure"][ModelNum].split(',')
        FreeParsLS = dfMods["FreeVarPars"][ModelNum].split(',')
        FreeParsLSName = [x.split(' ')[0] for x in FreeParsLS]    
        FixedParsLS = dfMods["FixedPars"][ModelNum].split(',')
        ModLS, compDict = MkModLs(dicModP, dfMods, ConLSNum, dicExp, ModSlabLS, FreeParsLSName, ModelNum)
        global_objective = INIgolbObj_New(ConLSNum, dicModP, dicExp, ROOT_DIR, ModLS, Data_Dir)
        Parameters_In=PreFormatTheModel(dfMods, dicExp, global_objective, ConLSNum, ConLSName, ModSlabLS, dicModP)
        Dat_Files=[]
        for count, a in enumerate(ConLSNum):
            recordExp = next((m for m in dicExp if m.get('expNum') == a), None)
            xFile = recordExp['fileName']
            xFilePath = Data_Dir + str(xFile)
            Dat_Files.append(xFilePath )
        CleanModelArr_Object=Clean_Model_Object_(G_Objective=global_objective, Parameters_In=Parameters_In, 
                                                 Contrast_Names=ConLSName, FilePaths=Dat_Files, Zed=Zed, OutDir=OutDir, 
                                                 Model_idx=ModelNum, Model_name=modelname, Quantiles=QUANTILES,
                                                Stats=STATS, RunCode=RUNCODE)
        Outfile=MK_Dir_Pickle_FILE_Clean(RunCode, OUT_DIR_ROOT, xElec, ModelNum)
        pickle.dump(CleanModelArr_Object,Outfile)
        Clean_Pickel_Paths.append(Path)
    return (Clean_Pickel_Paths)



    '''
    
    Kinetic Modelling code
    
    '''



class SLDresidual:
    """
    Temporal smoothness constraint for kinetic reflectometry analysis.

    Penalises large changes in SLD profiles between consecutive time points,
    encouraging smooth evolution while allowing data-driven changes. Combined
    with a roughness-to-thickness constraint for physical validity.

    Attributes:
    zed : ndarray
        Spatial distance array for SLD profile evaluation (Angstrom).
    past_sld : tuple of (ndarray, ndarray) or None
        SLD profile from previous time point: (z, SLD(z)).
    future_sld : tuple of (ndarray, ndarray) or None
        SLD profile from next time point: (z, SLD(z)).
    scale : float or Parameter
        Strength of smoothness penalty (larger values apply a stronger constraint).
    ConstraintPars : list of [list, list]
        [0] : Layer thickness parameters.
        [1] : Layer roughness parameters.
    SLDresidualBool : bool
        If True, apply the SLD smoothness penalty; if False, apply only the
        roughness constraint.

    Methods:
    __init__(...)
        Initialises spatial grid, adjacent SLD reference profiles, penalty
        scale, parameter constraint lists, and SLD residual toggle.
    __call__(model, data)
        Evaluates combined roughness and temporal SLD smoothness constraints,
        returning a log-probability penalty (or -np.inf if out of bounds).

    Workflow (__call__):
    1. Extract current thickness and roughness parameter values from
       ConstraintPars and set semi-infinite fronting/backing thicknesses to np.inf.
    2. Check roughness against half the adjacent layer thicknesses (skipping
       index 0, as fronting roughness is unused); return -np.inf if violated.
    3. Return 0 if SLDresidualBool is False; otherwise compute squared SLD
       differences against past_sld (when future_sld is None) or the mean of
       squared differences against past_sld and future_sld, scaled by
       -float(self.scale) * np.sum(...).

    Note: This acts as a regularisation penalty term rather than a formal
    likelihood; scale governs the trade-off between data fit and smoothness.
    """
    def __init__(self, zed=None, past_sld=None, future_sld=None, scale=None, ConstraintPars=None, SLDresidualBool=bool):
        self.zed = zed
        self.past_sld = past_sld
        self.future_sld = future_sld
        self.scale = possibly_create_parameter(scale)
        self.ConstraintPars = ConstraintPars
        self.SLDresidualBool = SLDresidualBool

# reverted for computational efficiency
    def __call__(self, model, data):
#constraining the roughness to half thickness
        ts = [p.value for p in self.ConstraintPars[0]]
        rs = [p.value for p in self.ConstraintPars[1]]

        ts[0] = ts[-1] = np.inf
        
        for i, r in enumerate(rs):
            if i == 0:
                # roughness of fronting medium is never used anywhere
                continue
            if r > 0.5 * ts[i - 1] or r > 0.5 * ts[i]:
                return -np.inf
        
# Encorperating SLD residual 
        if self.SLDresidualBool == False:
            return 0
        if self.future_sld == None:
            sld_profile = model.structure.sld_profile(z=self.zed)[1]
            logl = 0.0
            past_sld_y = self.past_sld[1]
            logl += (past_sld_y - sld_profile) ** 2
            return -float(self.scale) *  np.sum(logl)
        sld_profile = model.structure.sld_profile(z=self.zed)[1]
        logl = 0.0
        past_sld_y = self.past_sld[1]
        future_sld_y = self.future_sld[1]
        logl += ((past_sld_y - sld_profile) ** 2)/2
        logl += ((future_sld_y - sld_profile) ** 2)/2
        return -float(self.scale) *  np.sum(logl)


class T_slice():
    '''
    Container holding experimental data, candidate fitting objectives, nested
    sampling outputs, and post-processed results for a single kinetic time slice.

    Attributes:
    Time : float
        Start time of the dataset in seconds.
    FilePath : str
        File path to the experimental .dat reflectivity file.
    R_Dat : ndarray
        Array containing reflectivity profile x, y, and error values for the
        time slice.
    ObjectiveT : list
        List of refnx objective objects for candidate models.
    Res : list
        List of dynesty results objects produced by dynamic nested sampling.
    Outputs : list
        List of Output objects storing post-processed multimodality results.
    BestSLD : list
        Selected SLD profile y-values formatted as [lower_error_SLD,
        best_SLD, upper_error_SLD].
    Con : list
        Constraint parameter sets per model structured as [thicknesses,
        roughnesses] (populated from ConstraintParsLS).
    Idx : int
        Index of the best-selected model (e.g., from find_best_model).
    zed : ndarray
        Spatial coordinate array along which SLD profiles are evaluated.
    Quantiles : list
        Quantile levels defining parameter and profile confidence intervals.
    Stats : str
        Summary statistic method used during post-processing ('Best', 'Mean',
        or 'Median').
    '''
    def __init__(self, Time=None, R_Dat=None, ObjectiveT=None, FilePath=None, Res=None, Outputs=None, BestSLD=None, ConstraintParsLS=None, Idx=None, zed=None, Quantiles=None, Stats=None):
        self.Time = Time
        self.FilePath = FilePath
        self.R_Dat = R_Dat
        self.ObjectiveT = ObjectiveT
        self.Res=Res
        self.Outputs=Outputs
        self.BestSLD=BestSLD
        self.Con=ConstraintParsLS
        self.Idx=Idx
        self.zed=zed
        self.Quantiles=Quantiles
        self.Stats=Stats

        
class Output():
    def __init__(self, Logz=None, ModalityLabel=None, NumberOfModes=None, OverallAnalysis=None, ModeList=None, Noise=None, WeigthedSampleArray=None, ClusterLabelsList=None, ReducedDimensionData=None):
        self.Logz=Logz
        self.ModalityLabel=ModalityLabel
        self.NumberOfModes=NumberOfModes
        self.OverallAnalysis=OverallAnalysis
        self.ModeList=ModeList
        self.Noise=Noise
        self.WeigthedSampleArray=WeigthedSampleArray
        self.ClusterLabelsList=ClusterLabelsList
        self.ReducedDimensionData=ReducedDimensionData
        """
        Logz - List; [logz, logzerr] values for the dynamic nested sampling analysis
        ModalityLabel - String; A lable used to define to result of the clustering analysis (options: noise, monomodal, bimodal, trimodal, multimodal)
        NumberOfModes - integer; Values defining the number of modes determined by the clustering analysis 
        OverallAnalysis - Object; A mode object with the entire weighted (effective) samples used for the analysis. 
                        Used when monomodal hence also includes any noise present.
        ModeList - List; List of mode objects containing an ordered list of modes by number of samples contained in each mode with noise (if present) included at the end.        
        Noise - Object; Noise object containing bools of if noise is present in the clusting andlysi and if it is included in the analysis. 
        WeigthedSampleArray - NpArray; Array of entire weighted (effective) samples
        ClusterLabelsList - ClusterLabelsList; List of cluster labels coresponding to samples contained in WeigthedSampleArray with identifiers of the clusters they are included in. (options: Mode 1, Mode 2, Mode ... , Noise) 
        ReducedDimensionData - NpArray; Normalised reduced dimensional samples array used in the clustering analysis 
        """

class Noise():
    def __init__(self, Present=None, Included=None):
        self.Present=Present
        self.Included=Included
        """
        Present - Bool; If noise samples present in the output of the clustering analysis
        Included - Bool; If noise samples included in the analysis of best SLD
        """        

class Mode():
    def __init__(self, ModeLabel=None, SampleArray=None, PosteriorFraction=None, SLD=None, Ref=None, Par=None, Chi=None):
        self.ModeLabel=ModeLabel
        self.SampleArray=SampleArray
        self.PosteriorFraction=PosteriorFraction
        self.SLD=SLD
        self.Ref=Ref
        self.Par=Par
        self.Chi=Chi
        """
        ModeLabel - String; Lable of the mode (Options: Overall Analysis, Mode 1, Mode ... , Noise)
        SampleArray - NpArray; Array of weighted (effective) samples included in the mode
        PosteriorFraction - Float; Fraction of weighted (effective) smaples in the modfe vs number of total weighted (effective) samples 
        SLD - Object; Plots_out object including the different analysis types used to extract the SLD plots and errors
        Ref - Object; Plots_out object including the different analysis types used to extract the Reflection plots and errors
        Par - Object; Pars_out object including the different analysis types used to extract the parameter values and errors plots
        Chi - Object; Chi_out object including the values from refelction data produced with different analysis types used to extract plots and different error inclusion
        """        

class Plots_out():
    def __init__(self, xVals=None, Best=None, Wt_Mean=None, Wt_StdDev=None, LowerCI=None, Median=None, UpperCI=None):
        self.xVals=xVals
        self.Best=Best
        self.Wt_Mean=Wt_Mean
        self.Wt_StdDev=Wt_StdDev
        self.LowerCI=LowerCI
        self.Median=Median
        self.UpperCI=UpperCI
        """
        xVals - NpArray; Array of the x-values for the plot (Reflection or SLD) 
        Best - NpArray; Array of best y-values for the plot in the mode (Reflection or SLD) 
        Wt_Mean -  NpArray; Array of weighted mean y-values for the plot in the mode (Reflection or SLD) 
        Wt_StdDev -  NpArray; Array of weighted standard deviation y-values for the plot in the mode (Reflection or SLD) 
        LowerCI -  NpArray; Array of the lower confidence interval y-values for the plot in the mode (Reflection or SLD) 
        Median -  NpArray; Array of median y-values for the plot in the mode (Reflection or SLD) 
        UpperCI -  NpArray; Array of  upper confidence interval y-values for the plot in the mode (Reflection or SLD)
        """        

class Pars_out():
    def __init__(self, Names=None, Best=None, Wt_Mean=None, Wt_StdDev=None, LowerCI=None, Median=None, UpperCI=None):
        self.Names=Names
        self.Best=Best
        self.Wt_Mean=Wt_Mean
        self.Wt_StdDev=Wt_StdDev
        self.LowerCI=LowerCI
        self.Median=Median
        self.UpperCI=UpperCI
        """
        Names - List; List of varying parameter values in the model 
        Best - NpArray; Array of best varying parameter values in the mode 
        Wt_Mean -  NpArray; Array of weighted mean varying parameter values in the mode 
        Wt_StdDev -  NpArray; Array of weighted standard deviation varying parameter values in the mode
        LowerCI -  NpArray; Array of the lower confidence interval varying parameter values in the mode
        Median -  NpArray; Array of median varying parameter values in the mode
        UpperCI -  NpArray; Array of  upper confidence interval varying parameter values in the mode
        """        

class Chi_out():
    def __init__(self, Best=None, Best_StdDev_err=None, Wt_Mean=None, Wt_Mean_StdDev_err=None, Median=None, Median_CI_err=None):
        self.Best=Best
        self.Best_StdDev_err=Best_StdDev_err
        self.Wt_Mean=Wt_Mean
        self.Wt_Mean_StdDev_err=Wt_Mean_StdDev_err
        self.Median=Median
        self.Median_CI_err=Median_CI_err
        """
        Best - Float; Chi squared value of the best reflection plot vs error weighted experimental reflection data 
        Best_StdDev_err - Float; Chi squared value of the best reflection plot with weigthed standard deviation error inclusion vs error weighted experimental reflection data 
        Wt_Mean - Float; Chi squared value of the weighted mean reflection plot vs error weighted experimental reflection data 
        Wt_Mean_StdDev_err - Float; Chi squared value of the weighted mean reflection plot with weigthed standard deviation error inclusion vs error weighted experimental reflection data 
        Median - Float; Chi squared value of the best reflection median vs error weighted experimental reflection data 
        Median_CI_err - Float; Chi squared value of the median reflection plot with range of the confidance interval as error vs error weighted experimental reflection data 
        """        

    '''
    
    New code for working out clustered samples in multimodal parapaterspace
    
    
    
    '''

# Conductes a search of correct clustering parameters and selects the 'best' method. It prioritises reduced noise and a larger primary mode in order to allow exclusion of secondary modes without over assesing modes and causing accidental secondary mode selection.  
def Clusterer(Tslice, Model_Number, Tseg, Return_Graphs):
"""
    Searches candidate dimensionality-reduction and clustering parameter sets
    for a fitted model and selects the best valid clustering solution.

    Prioritises low noise fractions and a dominant primary mode ("Mode 1") so
    secondary modes can be isolated cleanly without over-splitting modes or
    mistakenly selecting a secondary mode as primary.

    Parameters:
    Tslice : T_slice object containing sampling results (Res) and objectives
        (ObjectiveT) for the current time slice.
    Model_Number : int index selecting the candidate model within Tslice.
    Tseg : identifier for the current time segment (used in diagnostic plots).
    Return_Graphs : str controlling diagnostic plot output ('Suppress', 'Show',
        or 'Save').

    Workflow:
    1. Retrieve nested sampling results for Model_Number, reweight/scale
       samples, and obtain parameter bounds for distance normalisation.
    2. Iterate across candidate reduced dimensions (2, 3, 4) and clustering
       argument sets across up to two outer attempts:
       a. Reduce sample dimensionality and cluster reduced coordinates.
       b. Convert numeric cluster IDs to priority-ordered labels ('Mode 1',
          ..., 'Noise'), compute noise and Mode 1 fractions, and group
          weighted samples by mode sorted by descending mode size.
       c. Compute normalised inter-mode median parameter distances against
          parameter prior bounds and evaluate clustering validity rules
          (noise fraction < 30%, Mode 1 share of clustered samples > 40%, and
          at least one inter-mode parameter distance > 15% of prior range).
       d. Optionally generate reduced-space and parameter corner plots when
          Return_Graphs != 'Suppress'.
    3. Select the best clustering method via Select_Best_Clustering_Outcome;
       if 'Clusterer succeeded', extract the winning labels, reduced data, and
       mode sample arrays, or else fall back to all samples marked as 'Noise'.
    4. Assess final modality summary metrics and return clustering outputs.

    Note: In the original loop, Clustering_Attempt_Number increments inside the
    inner parameter grid loop rather than at the end of the outer while pass,
    and the fallback branch assigns all samples to 'Noise' while leaving
    Best_Method_Index from Select_Best_Clustering_Outcome.
    """
    Result=Tslice.Res[Model_Number]
    Weighted_Samples, scaled_data=Reweight_Scale_Samples(Result)

    # For normalising the median innter mode parameter distances
        # With min and max of dataset 
    # Parameter_Mins_Array=np.min(Weighted_Samples, axis=0)
    # Parameter_Maxs_Array=np.max(Weighted_Samples, axis=0)
        # With upper and lower bounds of parameters 
    Parameter_Mins_Array, Parameter_Maxs_Array = Get_Vary_Pars_Bounds(Tslice.ObjectiveT[Model_Number])

    Number_Reduced_Dimensions_List=[2,3,4]
    Cluster_Samples_Arguments_List=[[100, .3, 3],[50, .3, 1.5],[50, .2, 1.5],[25, .2, .5],[25, .1, .5],[10, .1, .2]]
    Clustering_Attempt_Number = 1
    while Clustering_Attempt_Number < 3:
        Noise_Fraction_List=[]
        Mode_1_Fraction_Excluding_Noise_List=[]
        Number_of_Modes_List=[]
        Mode_Clustered_Samples_Dictionary_List=[]
        Clustering_Success_Outcome_List= []
        label_list_list = []
        cluster_labels_list =[]
        reduced_data_list = []
        Method_Number=0
        for Number_Reduced_Dimensions in Number_Reduced_Dimensions_List:
            for Cluster_Samples_Arguments in Cluster_Samples_Arguments_List:
                Method_Number+=1
                reduced_data=Dimensional_Reducer_(scaled_data, Number_Reduced_Dimensions)
                reduced_data_list.append(reduced_data)
                cluster_labels=Cluster_Samples(reduced_data, Cluster_Samples_Arguments[0], Cluster_Samples_Arguments[1], Cluster_Samples_Arguments[2])
                cluster_labels_list.append(cluster_labels)
                if -1 in cluster_labels:
                    noise=True
                else:
                    noise=False
                # Convert cluster_labels (numerical representation into strings titling the clusters in priority order
                label_list=Get_Label_List(cluster_labels, noise)
                label_list_list.append(label_list)
                Unique_Cluster_Labels=list(set(label_list))
                if noise:
                    Unique_Cluster_Labels.remove('Noise')
                    Noise_Fraction=label_list.count("Noise")/len(label_list)
                    if "Mode 1" in label_list:
                        Mode_1_Fraction_Excluding_Noise= label_list.count("Mode 1")/(len(label_list)-label_list.count("Noise"))
                    else:
                        Mode_1_Fraction_Excluding_Noise=0
                else:
                    Noise_Fraction=0
                    Mode_1_Fraction_Excluding_Noise=label_list.count("Mode 1")/len(label_list)
    
                Number_of_Modes=len(Unique_Cluster_Labels)
                
                Noise_Fraction_List.append(Noise_Fraction)
                Mode_1_Fraction_Excluding_Noise_List.append(Mode_1_Fraction_Excluding_Noise)
                Number_of_Modes_List.append(Number_of_Modes)
    
                Mode_Samples_Dict = {}
                Mode_Size_List=[]
                for label in Unique_Cluster_Labels:
                    Mode_Sample_Len= sum(1 for item in label_list if item == label)
                    Mode_Size_List.append(Mode_Sample_Len)
                Sorted_Cluster_Labels = [x for x, _ in sorted(zip(Unique_Cluster_Labels, Mode_Size_List), key=lambda pair: pair[1], reverse=True)]
                if noise:
                    Sorted_Cluster_Labels.append('Noise')
                for Mode_Label in Sorted_Cluster_Labels:
                    Mode_Samples_Dict[Mode_Label] = []
                for key, row in zip(label_list, Weighted_Samples):
                    Mode_Samples_Dict[key].append(row)
                     
                Mode_Samples_Dict_Array = {key: np.array(value) for key, value in Mode_Samples_Dict.items()}
                Mode_Clustered_Samples_Dictionary_List.append(copy.deepcopy(Mode_Samples_Dict_Array))
                
                # get median inter modal median parameter disatances (normalised with par bounds lower upper, or data min and maxes as above) 
            
                Normalised_Mode_Inter_Parameter_Distances_Array_List = Get_Median_Inter_Mode_Par_Dist_Normalised(Sorted_Cluster_Labels, Mode_Samples_Dict_Array, Parameter_Mins_Array, Parameter_Maxs_Array)

                
                # vet cluerter results based on simple rules: 1 - noise < 30%, 2 - Mode 1 size % of assigned samples > 40 %, 3 - At least 1 median parameter intermode distance btween each mode > 15 % of the prior range
                Clustering_Assement_Outcome_String = Assess_Clustering_Success(Noise_Fraction, Mode_1_Fraction_Excluding_Noise, Number_of_Modes, Normalised_Mode_Inter_Parameter_Distances_Array_List)
                Clustering_Success_Outcome_List.append(Clustering_Assement_Outcome_String)
                
                #  Display graphs?
                if Return_Graphs != 'Suppress':
                    Shorthand_Reduced_Dimension_Corner_Plot_PNG(Tslice, Method_Number, Tseg, Model_Number, Sorted_Cluster_Labels, reduced_data, label_list, Clustering_Assement_Outcome_String, Return_Graphs, Clustering_Attempt_Number, 200)
                    Shorthand_Corner_Plot_PNG(Tslice, Method_Number, Tseg, Model_Number, Sorted_Cluster_Labels, Weighted_Samples, Mode_Samples_Dict_Array, Clustering_Assement_Outcome_String, Return_Graphs, Clustering_Attempt_Number, 200)

                Clustering_Attempt_Number += 1

        Assement_String, Best_Method_Index, Clustering_Attempt_Number = Select_Best_Clustering_Outcome(Clustering_Success_Outcome_List, Number_of_Modes_List, Mode_1_Fraction_Excluding_Noise_List, Clustering_Attempt_Number)
        if Assement_String == 'Clusterer succeeded':
            break
        else:
            Assement_String == 'Clusterer failed'

    if Assement_String == 'Clusterer succeeded':
        cluster_labels=cluster_labels_list[Best_Method_Index]
        label_list=label_list_list[Best_Method_Index]
        reduced_data = reduced_data_list [Best_Method_Index]
        Mode_Samples_Dict_Array = Mode_Clustered_Samples_Dictionary_List[Best_Method_Index]
    else:
        cluster_labels= [-1]*len(Weighted_Samples)
        label_list= ['Noise']*len(Weighted_Samples)
        reduced_data = reduced_data_list [0]
        Mode_Samples_Dict_Array = {'Noise': Weighted_Samples}
        
    noise, Modality, NumberOfModes = Assess_Modeality(cluster_labels)
    
    return cluster_labels, label_list, Best_Method_Index, Assement_String, noise, Modality, NumberOfModes, Weighted_Samples, reduced_data, Mode_Samples_Dict_Array

def Get_Vary_Pars_Bounds(OBJECTIVE):
    '''
    converts parameter bounds into arrays for "Clusterer" function 
    '''
    params = OBJECTIVE.varying_parameters()
    bounds_list=[]
    for param in params:
        lower_bound = param.bounds.lb
        upper_bound = param.bounds.ub
        bounds_list.append((lower_bound, upper_bound))
    lower_bound_list = [tuple[0] for tuple in bounds_list]
    upper_bound_list = [tuple[1] for tuple in bounds_list]
    
    lower_bound_array = np.array(lower_bound_list)
    upper_bound_array = np.array(upper_bound_list)

    return (lower_bound_array, upper_bound_array)

def Get_Median_Inter_Mode_Par_Dist_Normalised(Sorted_Cluster_Labels, Mode_Samples_Dict_Array, Parameter_Mins_Array, Parameter_Maxs_Array):
    # get median inter modal median parameter disatances (normalised) 
    Normalised_Median_Mode_Parameter_Array_List=[]
    for Mode_Label in Sorted_Cluster_Labels:
        if Mode_Label != 'Noise':
            Median_Array=np.median(Mode_Samples_Dict_Array[Mode_Label], axis=0)
            Normalised_Median_Mode_Parameter_Array_List.append((Median_Array - Parameter_Mins_Array) / (Parameter_Maxs_Array - Parameter_Mins_Array))            
    Normalised_Mode_Inter_Parameter_Distances_Array_List=pairwise_differences(Normalised_Median_Mode_Parameter_Array_List)
    return (Normalised_Mode_Inter_Parameter_Distances_Array_List)

def Update_Tslice(Tslice, Return_Graphs):
    #  update Tslice object with analysis attribute outputs
    Output_List=[]
    for model_index in range(len(Tslice.Res)):
        OutPutAnalysis=Make_Output(Tslice, model_index, Return_Graphs)
        Output_List.append(OutPutAnalysis)
    Tslice.Outputs=Output_List
    Tslice.Idx=find_best_model(Tslice)
    Tslice.BestSLD=select_BestSLD(Tslice)
    return(Tslice)

def Make_Output(Tslice, model_index, Return_Graphs):
    # conduct cluster analysis and make mode object 
    Result=Tslice.Res[model_index]
    # 30 s ius the incriment for analysis here acts as a fudge factor to get Tseg as nopo defined in the Tslice class
    Tseg = int(Tslice.Time/30)
    cluster_labels, label_list, Best_Method_Index, Assement_String, noise, Modality, NumberOfModes, Weighted_Samples, reduced_data, Mode_Samples_Dict_Array = Clusterer(Tslice, model_index, Tseg, Return_Graphs)
    Mode_Samples_Dict_Array=Get_wt_Clustered_Samples(label_list, Weighted_Samples)
    OverallAnalysis=Overall_Analysis(Tslice, model_index, Weighted_Samples)
    Mode_List=Make_Mode_List(Tslice, model_index, Mode_Samples_Dict_Array, Weighted_Samples)
    NoiseAnal=AssessNoise(noise, NumberOfModes)
    OutPutAnalysis=Output(Logz=[Result['logz'][-1],Result['logzerr'][-1]], ModalityLabel=Modality, NumberOfModes=NumberOfModes, OverallAnalysis=OverallAnalysis, ModeList=Mode_List, Noise=NoiseAnal, WeigthedSampleArray=Weighted_Samples, ClusterLabelsList=label_list, ReducedDimensionData=reduced_data)
    return(OutPutAnalysis)


# Reweighting produced a new sample arrar acounting for the weights provided during the dynamic nested sampling
def Reweight_Scale_Samples(Result):
    """
    Extract and normalize posterior samples from dynesty results.
    
    Converts dynesty's nested sampling output into equally-weighted samples
    and normalizes them for clustering analysis.
    
    Parameters
    ----------
    Result : dynesty.results.Results
        Dynesty results object containing:
        - samples : raw posterior samples
        - weights : importance weights
    
    Returns
    -------
    tuple of (ndarray, ndarray)
        data : Equally-weighted posterior samples (N_samples × N_params)
        scaled_data : Standardized samples (mean=0, std=1 for each parameter)
    
    Notes
    -----
    The samples_equal() method resamples the posterior using importance
    weights to create an equally-weighted representation. This is necessary
    because nested sampling produces weighted samples.
    
    StandardScaler normalization ensures all parameters have equal influence
    in clustering, regardless of their native scales (e.g., Å vs 10⁻⁶ Å⁻²).
    """
    data = Result.samples_equal()
    # normailise parameter space 
    scaled_data = StandardScaler().fit_transform(data)
    return data, scaled_data


# Clusters samples using the HDBSCAN package which allows for noise and an unknown number of clusters to be searched for
def Cluster_Samples(reduced_data, MIN_samples, MIN_cluster_size_fraction, cluster_selection_epsilon):
    """
    Identify clusters in reduced-dimension parameter space using HDBSCAN.
    
    Performs hierarchical density-based clustering to identify distinct modes
    in the posterior distribution, allowing for noise detection.
    
    Parameters
    ----------
    reduced_data : ndarray, shape (N_samples, N_dims)
        Dimensionally-reduced samples from Dimensional_Reducer_()
    MIN_samples : int
        Minimum samples for a point to be considered a core point
    MIN_cluster_size_fraction : float
        Minimum cluster size as fraction of total samples (e.g., 0.1 = 10%)
    cluster_selection_epsilon : float
        Distance threshold for merging clusters
    
    Returns
    -------
    ndarray of int
        Cluster labels for each sample:
        - 0, 1, 2, ... : Cluster assignments
        - -1 : Noise points (don't belong to any cluster)
    
    Notes
    -----
    HDBSCAN (Hierarchical Density-Based Spatial Clustering) advantages:
    - Automatically determines number of clusters
    - Identifies noise points (outliers)
    - Handles clusters of varying density
    - More robust than k-means for complex posteriors
    
    The 'leaf' selection method chooses the most stable clusters from
    the condensed tree, providing robust mode identification.
    """
    clusterer = hdbscan.HDBSCAN(min_cluster_size=int(len(reduced_data[:, 0])*MIN_cluster_size_fraction), min_samples=MIN_samples,allow_single_cluster=True, cluster_selection_method='leaf', cluster_selection_epsilon=cluster_selection_epsilon)    # cluster_labels returns a list where each integer defines a different mode (0, 1, 2, etc) -1 denotes a sample as noise. Indexes of the list coresponds to index of samples in the array used to do the clustering.
    cluster_labels = clusterer.fit_predict(reduced_data)
    return (cluster_labels)
    
def Make_Label_Map_Dict(Sorted_Cluster_Labels):
    # makes a dictionary map for the assingment of string labels for the mode integer labels 
    label_map={-1: 'Noise'}
    for idx, key in enumerate(Sorted_Cluster_Labels):
        label_map[key]='Mode '+str(idx+1)
    return(label_map)
    
def Get_Label_List(cluster_labels, noise):
    # Returns a list of strings for labels of indervidual mode samples 
    if noise:
        Unique_Cluster_Labels=list(set(cluster_labels))
        Denoised_Unique_Cluster_Labels = [element for element in Unique_Cluster_Labels if element != -1]
        ClusterSizeList=[]
        for label in Denoised_Unique_Cluster_Labels:
            ClusterSizeList.append(np.sum(cluster_labels==label))
        Sorted_Cluster_Labels = [x for x, _ in sorted(zip(Denoised_Unique_Cluster_Labels, ClusterSizeList), key=lambda pair: pair[1], reverse=True)]
        label_map = Make_Label_Map_Dict(Sorted_Cluster_Labels)
        label_list= [label_map[val] for val in cluster_labels]
    else:
        Unique_Cluster_Labels=list(set(cluster_labels))
        ClusterSizeList=[]
        for label in Unique_Cluster_Labels:
            ClusterSizeList.append(np.sum(cluster_labels==label))
        Sorted_Cluster_Labels = [x for x, _ in sorted(zip(Unique_Cluster_Labels, ClusterSizeList), key=lambda pair: pair[1], reverse=True)]
        label_map = Make_Label_Map_Dict(Sorted_Cluster_Labels)
        label_list= [label_map[val] for val in cluster_labels]
    return(label_list)

def Check_Inter_Mode_Distances(Normalised_Mode_Inter_Parameter_Distances_Array_List, Minumum_Distance_For_Mode_Separation):
    for Normalised_Inter_Mode_Distance_Array in Normalised_Mode_Inter_Parameter_Distances_Array_List:
        if np.max(Normalised_Inter_Mode_Distance_Array) < Minumum_Distance_For_Mode_Separation:
            return ('Fail')
    return ('Pass')


def pairwise_differences(arrays):
    """Calculates the pairwise differences between arrays in a list.

    Args:
    arrays: A list of arrays of equal length.

    Returns:
    A list of difference arrays.
    """
    differences = []
    for arr1, arr2 in itertools.combinations(arrays, 2):
    difference = np.abs(arr1 - arr2)
    differences.append(difference)
    return differences

def Assess_Clustering_Success(Noise_Fraction, Mode_1_Fraction_Excluding_Noise, Number_of_Modes, Normalised_Mode_Inter_Parameter_Distances_Array_List):
    """
    Evaluate quality of clustering results using multiple criteria.
    
    Determines if clustering successfully identified well-separated modes
    or if results are unreliable due to noise, poor separation, or
    fragmentation.
    
    Parameters
    ----------
    Noise_Fraction : float
        Fraction of samples classified as noise (0 to 1)
    Mode_1_Fraction_Excluding_Noise : float
        Fraction of non-noise samples in the largest mode (0 to 1)
    Number_of_Modes : int
        Number of modes identified (excluding noise)
    Normalised_Mode_Inter_Parameter_Distances_Array_List : list of ndarray
        Pairwise parameter distances between mode medians,
        normalized by parameter ranges
    
    Returns
    -------
    str
        'Pass' : Clustering succeeded
        'Fail - High Noise' : >30% of samples are noise
        'Fail - Poor Intermodal Separation' : Modes too close together
        'Fail - Small Primary Mode' : Largest mode <40% of samples
    
    Notes
    -----
    Quality criteria (all must pass):
    1. Noise < 30% : Ensures most samples are assigned to modes
    2. Primary mode > 40% : Prevents over-fragmentation
    3. Inter-mode distance > 15% : Ensures modes are distinct
    
    These thresholds are empirically determined for reflectometry analysis
    and may need adjustment for other applications.
    """
    if Noise_Fraction>0.3:
        return 'Fail - High Noise'
    elif Check_Inter_Mode_Distances(Normalised_Mode_Inter_Parameter_Distances_Array_List, 0.15)=='Fail':
        return 'Fail - Poor Intermodal Separation'
    elif Mode_1_Fraction_Excluding_Noise < 0.4:
        return 'Fail - Small Primary Mode'
    else:
        return 'Pass'


def Select_Best_Clustering_Outcome(Cluster_Success_Assesment_List, Number_of_Modes_List, Mode_1_Fraction_Excluding_Noise_List, Clustering_Attempt_Number):
    Passed_Assement_Method_Index_List = []
    for index, Assement_String in enumerate(Cluster_Success_Assesment_List):
        if Assement_String == 'Pass':
            Passed_Assement_Method_Index_List.append(index)
    if len(Passed_Assement_Method_Index_List) == 0:
        Clustering_Attempt_Number += 1
        return 'Clusterer failed', 0,Clustering_Attempt_Number
    elif len(Passed_Assement_Method_Index_List) == 1:
        return 'Clusterer succeeded', Passed_Assement_Method_Index_List[0], Clustering_Attempt_Number
    else:
        Mode_Number_in_Passed_Cluster_Method_List=[]
        Mode_1_Fraction_Excluding_Noise_in_Passed_Cluster_Method_List=[]
        for index in Passed_Assement_Method_Index_List:
            Mode_Number_in_Passed_Cluster_Method_List.append(Number_of_Modes_List[index])
            Mode_1_Fraction_Excluding_Noise_in_Passed_Cluster_Method_List.append(Mode_1_Fraction_Excluding_Noise_List[index])
        Max_Number_of_Modes_Passed = max(Mode_Number_in_Passed_Cluster_Method_List)
        # get indexs of passed clustering which includes max number of modes passed
        Passed_Assement_With_Max_Modes_Method_Index_List = []
        Passed_Assement_With_Max_Modes_Method_Mode_1_Fraction_Excluding_Noise_List = []
        for index, Assement_String in enumerate(Cluster_Success_Assesment_List):
            if Assement_String == 'Pass' and Number_of_Modes_List[index] == Max_Number_of_Modes_Passed:
                Passed_Assement_With_Max_Modes_Method_Index_List.append(index)
                Passed_Assement_With_Max_Modes_Method_Mode_1_Fraction_Excluding_Noise_List.append(Mode_1_Fraction_Excluding_Noise_List[index])
        if len(Passed_Assement_With_Max_Modes_Method_Index_List) == 1:
            return 'Clusterer succeeded', Passed_Assement_With_Max_Modes_Method_Index_List[0], Clustering_Attempt_Number
        else:
            Max_Mode_Fraction_Excluding_Noise = max(Passed_Assement_With_Max_Modes_Method_Mode_1_Fraction_Excluding_Noise_List)
            Sublist_Index_of_Max_Mode_Fraction_Excluding_Noise = Passed_Assement_With_Max_Modes_Method_Mode_1_Fraction_Excluding_Noise_List.index(Max_Mode_Fraction_Excluding_Noise)
            Best_Method_Index = Passed_Assement_With_Max_Modes_Method_Index_List[Sublist_Index_of_Max_Mode_Fraction_Excluding_Noise]
            return 'Clusterer succeeded', Best_Method_Index, Clustering_Attempt_Number





def Assess_Modeality(cluster_labels):
    # code to check if noise is included "noise" boolean and then retuns a lable for the modality of the posterior distribution. Multimodal defines modality above 3. 
    Unique_Cluster_Labels=list(set(cluster_labels))
    if -1 in Unique_Cluster_Labels:
        noise = True
        if len(Unique_Cluster_Labels)==1:
            Modality = 'Noise'
            NumberOfModes = 0
        elif len(Unique_Cluster_Labels)==2:
            Modality = 'Monomodal'
            NumberOfModes = 1
        elif len(Unique_Cluster_Labels)==3:
            Modality = 'Bimodal'
            NumberOfModes = 2
        elif len(Unique_Cluster_Labels)==4:
            Modality = 'Trimodal'
            NumberOfModes = 3
        elif len(Unique_Cluster_Labels)>4:
            Modality = 'Multimodal'
            NumberOfModes = len(Unique_Cluster_Labels)-1
    else:
        noise = False
        if len(Unique_Cluster_Labels)==1:
            Modality = 'Monomodal'
            NumberOfModes = 1
        elif len(Unique_Cluster_Labels)==2:
            Modality = 'Bimodal'
            NumberOfModes = 2
        elif len(Unique_Cluster_Labels)==3:
            Modality = 'Trimodal'
            NumberOfModes = 3
        elif len(Unique_Cluster_Labels)>3:
            Modality = 'Multimodal'
            NumberOfModes = len(Unique_Cluster_Labels)
    return (noise, Modality, NumberOfModes)

    
def Get_wt_Clustered_Samples(label_list, wt_sample_array):
    """
    Organize posterior samples by cluster assignment.
    
    Groups samples into a dictionary based on their cluster labels,
    facilitating separate analysis of each mode.
    
    Parameters
    ----------
    label_list : list of str
        Cluster labels for each sample ('Mode 1', 'Mode 2', ..., 'Noise')
    wt_sample_array : ndarray, shape (N_samples, N_params)
        Posterior samples (equally weighted)
    
    Returns
    -------
    dict of {str: ndarray}
        Keys: Mode labels ('Mode 1', 'Mode 2', ..., 'Noise')
        Values: Arrays of samples belonging to each mode
        Modes are ordered by size (largest first), with noise last
    
    Notes
    -----
    This function enables separate statistical analysis of each mode,
    which is crucial for multimodal posteriors where different modes
    may represent physically distinct solutions.
    
    Example:
    --------
    If clustering identifies 2 modes plus noise:
    {
        'Mode 1': array([[...], ...]),  # Largest mode
        'Mode 2': array([[...], ...]),  # Second mode
        'Noise': array([[...], ...])    # Outliers
    }
    """  
    Mode_Samples_Dict = {}
    Unique_Cluster_Labels=list(set(label_list))
    if 'Noise' in Unique_Cluster_Labels:
        Unique_Cluster_Labels.remove('Noise')
        Mode_Size_List=[]
        for label in Unique_Cluster_Labels:
            Mode_Sample_Len= sum(1 for item in label_list if item == label)
            Mode_Size_List.append(Mode_Sample_Len)
        Sorted_Cluster_Labels = [x for x, _ in sorted(zip(Unique_Cluster_Labels, Mode_Size_List), key=lambda pair: pair[1], reverse=True)]
        Sorted_Cluster_Labels.append('Noise')    
    else:
        Mode_Size_List=[]
        for label in Unique_Cluster_Labels:
            Mode_Sample_Len= sum(1 for item in label_list if item == label)
            Mode_Size_List.append(Mode_Sample_Len)
        Sorted_Cluster_Labels = [x for x, _ in sorted(zip(Unique_Cluster_Labels, Mode_Size_List), key=lambda pair: pair[1], reverse=True)]
    for Mode_Label in Sorted_Cluster_Labels:
        Mode_Samples_Dict[Mode_Label] = []
    for key, row in zip(label_list, wt_sample_array):
        Mode_Samples_Dict[key].append(row)
    Mode_Samples_Dict_Array = {key: np.array(value) for key, value in Mode_Samples_Dict.items()}
    return(Mode_Samples_Dict_Array)




def get_CIs(nestedList, Quantiles):
    """
    Calculate confidence intervals from posterior samples.
    
    Computes specified quantiles for each parameter or plot value across
    all samples, providing uncertainty estimates.
    
    Parameters
    ----------
    nestedList : list of lists or ndarray
        Samples to analyze, shape (N_samples, N_values)
        Each row is one sample, each column is one parameter/point
    Quantiles : list of float
        Quantile levels to compute, typically [0.159, 0.5, 0.841]
        for 68.2% confidence intervals (±1σ equivalent)
    
    Returns
    -------
    ndarray, shape (3, N_values)
        Row 0: Lower confidence bound (e.g., 15.9th percentile)
        Row 1: Median (50th percentile)
        Row 2: Upper confidence bound (e.g., 84.1th percentile)
    
    Notes
    -----
    Uses dynesty.utils.quantile for robust quantile estimation.
    
    Common quantile sets:
    - [0.159, 0.5, 0.841] : 68.2% CI (±1σ for normal distribution)
    - [0.025, 0.5, 0.975] : 95% CI (±2σ for normal distribution)
    - [0.135, 0.5, 0.865] : 50% CI
    """
    ARRAY=np.array(nestedList)
    percentiles = np.zeros((ARRAY.shape[1], 3))
    for i in range(ARRAY.shape[1]):
        percentiles[i] = utils.quantile(
            ARRAY[:, i],
            np.array(Quantiles)
        )
    return (np.transpose(percentiles))
    
def Get_Mean_StdDevs(nestedList):
    """
    Calculate mean and standard deviation for posterior samples.
    
    Computes weighted mean and standard deviation for each parameter
    or plot value across all samples.
    
    Parameters
    ----------
    nestedList : list of lists or ndarray
        Samples to analyze, shape (N_samples, N_values)
    
    Returns
    -------
    ndarray, shape (2, N_values)
        Row 0: Mean values
        Row 1: Standard deviations (with Bessel's correction, ddof=1)
    
    Notes
    -----
    Uses ddof=1 (Bessel's correction) for unbiased standard deviation
    estimation. This is appropriate when estimating population parameters
    from a sample.
    
    For large N, ddof=1 vs ddof=0 makes negligible difference.
    For small N, ddof=1 provides more conservative (larger) uncertainties.
    """
    ARRAY=np.array(nestedList)
    results = np.zeros((ARRAY.shape[1], 2))
    for i in range(ARRAY.shape[1]):
        mean = np.average(ARRAY[:, i])
        std_dev = np.std(ARRAY[:, i], ddof=1)
        results[i, 0] = mean
        results[i, 1] = std_dev
    return np.transpose(results)

def Overall_Analysis(Tslice, model_index, wt_sample_array):
    # Analyse the entire posterior data samples from the dynamic nested analysis run 
    zed=Tslice.zed
    Quantiles=Tslice.Quantiles
    SLDarray=[]
    REFarray=[]
    # copy the refnx objective model for the specific model being analysed to reuse the structure 
    TempObj=copy.deepcopy(Tslice.ObjectiveT[model_index])
    # iterate through all samples changing the objective object parametervalues to that of the current samples
    for idx, sample in enumerate(wt_sample_array):
        for i, param in enumerate(TempObj.varying_parameters()):
            param.setp(value=sample[i])
        # get reflection plot y vals
        null, null, REFprofY = TempObj._data_transform(TempObj.model(TempObj.data.x, x_err=TempObj.data.x_err))
        # get SLD plot y-vals
        SLDprofY=TempObj.model.structure.sld_profile(z=zed)[1]
        SLDarray.append(SLDprofY)
        REFarray.append(REFprofY)
        # define the best SLD, reflection plots and parameters from the best likelyhood sample
        if idx == len(wt_sample_array)-1:
            Best_SLD= np.transpose(np.array(SLDprofY))
            Best_REF= np.transpose(np.array(REFprofY))
            Best_PAR= np.transpose(np.array(sample))
    # get CIs and median values for SLD, reflection plots and parameters
    SLD_CIs=get_CIs(SLDarray, Quantiles)
    REF_CIs=get_CIs(REFarray, Quantiles)
    PAR_CIs=get_CIs(wt_sample_array, Quantiles)
    # get weighted mean and weighted standard deviation values for SLD, reflection plots and parameters
    SLD_Mean_Stds=Get_Mean_StdDevs(SLDarray)
    REF_Mean_Stds=Get_Mean_StdDevs(REFarray)
    PAR_Mean_Stds=Get_Mean_StdDevs(wt_sample_array)
    # combine means and confidence interval arrays
    SLD_Vals=np.vstack((SLD_Mean_Stds, SLD_CIs))
    REF_Vals=np.vstack((REF_Mean_Stds, REF_CIs))
    PAR_Vals=np.vstack((PAR_Mean_Stds, PAR_CIs))
    # combine best and other stats numpy arrays
    SLD_Vals=np.vstack((Best_SLD, SLD_Vals))
    REF_Vals=np.vstack((Best_REF, REF_Vals))
    PAR_Vals=np.vstack((Best_PAR, PAR_Vals))
    # get list of string for parameter values
    ParNames=[]
    for Par in TempObj.varying_parameters():
        ParNames.append(Par.name)
    # add the names to the parameter values analysis array
    PAR_Vals=np.vstack((np.array(ParNames), PAR_Vals))
    # set values for each of the plot objects, parameter object, the mode and the Chi object  
    TempSLD=Plots_out(xVals=zed, Best=SLD_Vals[0], Wt_Mean=SLD_Vals[1], Wt_StdDev=SLD_Vals[2], LowerCI=SLD_Vals[3], Median=SLD_Vals[4], UpperCI=SLD_Vals[5])
    TempRef=Plots_out(xVals=TempObj.data.x, Best=REF_Vals[0], Wt_Mean=REF_Vals[1], Wt_StdDev=REF_Vals[2], LowerCI=REF_Vals[3], Median=REF_Vals[4], UpperCI=REF_Vals[5])
    TempPar=Pars_out(Names=PAR_Vals[0] , Best=PAR_Vals[1], Wt_Mean=PAR_Vals[2], Wt_StdDev=PAR_Vals[3], LowerCI=PAR_Vals[4], Median=PAR_Vals[5], UpperCI=PAR_Vals[6])
    TempMode=Mode(ModeLabel='Total Posterior Analysis', SampleArray=wt_sample_array, PosteriorFraction=len(wt_sample_array)/len(wt_sample_array), SLD=TempSLD, Ref=TempRef, Par=TempPar)
    TempMode.Chi=Get_Chi2_CIs(TempMode, TempObj)
    return(TempMode)

def Make_Mode_List(Tslice, model_index, Mode_Samples_Dict_Array, wt_sample_array):
    # Analyse the posterior data samples from the spearate modes in the dynamic nested analysis runand retrun a list of mode objects
    zed=Tslice.zed
    Quantiles=Tslice.Quantiles
    # define list for the modes to be added
    Mode_List=[]
    TempObj=copy.deepcopy(Tslice.ObjectiveT[model_index])
    # copy the refnx objective model for the specific model being analysed to reuse the structure 
    for Label in Mode_Samples_Dict_Array:
        wt_Clustered_Samples=Mode_Samples_Dict_Array[Label]
        SLDarray=[]
        REFarray=[]
        # iterate through all mode samples changing the objective object parameter values to that of the current samples
        for idx, sample in enumerate(wt_Clustered_Samples):
            for i, param in enumerate(TempObj.varying_parameters()):
                param.setp(value=sample[i])
            # get reflection plot y vals
            null, null, REFprofY = TempObj._data_transform(TempObj.model(TempObj.data.x, x_err=TempObj.data.x_err))
            # get SLD plot y-vals
            SLDprofY=TempObj.model.structure.sld_profile(z=zed)[1]
            SLDarray.append(SLDprofY)
            REFarray.append(REFprofY)    
            # define the best SLD, reflection plots and parameters from the best likelyhood sample
            if idx == len(wt_Clustered_Samples)-1:
                Best_SLD= np.transpose(np.array(SLDprofY))
                Best_REF= np.transpose(np.array(REFprofY))
                Best_PAR= np.transpose(np.array(sample))
        # get CIs and median values for SLD, reflection plots and parameters
        SLD_CIs=get_CIs(SLDarray, Quantiles)
        REF_CIs=get_CIs(REFarray, Quantiles)
        PAR_CIs=get_CIs(wt_Clustered_Samples, Quantiles)
        # get weighted mean and weighted standard deviation values for SLD, reflection plots and parameters
        SLD_Mean_Stds=Get_Mean_StdDevs(SLDarray)
        REF_Mean_Stds=Get_Mean_StdDevs(REFarray)
        PAR_Mean_Stds=Get_Mean_StdDevs(wt_Clustered_Samples)
        # combine means and confidence interval arrays
        SLD_Vals=np.vstack((SLD_Mean_Stds, SLD_CIs))
        REF_Vals=np.vstack((REF_Mean_Stds, REF_CIs))
        PAR_Vals=np.vstack((PAR_Mean_Stds, PAR_CIs))
        # combine best and other stats numpy arrays
        SLD_Vals=np.vstack((Best_SLD, SLD_Vals))
        REF_Vals=np.vstack((Best_REF, REF_Vals))
        PAR_Vals=np.vstack((Best_PAR, PAR_Vals))
        # get list of string for parameter values
        ParNames=[]
        for Par in TempObj.varying_parameters():
            ParNames.append(Par.name)
        # add the names to the parameter values analysis array
        PAR_Vals=np.vstack((np.array(ParNames), PAR_Vals))
        # set values for each of the plot objects, parameter object, the mode and the Chi object  
        TempSLD=Plots_out(xVals=zed, Best=SLD_Vals[0], Wt_Mean=SLD_Vals[1], Wt_StdDev=SLD_Vals[2], LowerCI=SLD_Vals[3], Median=SLD_Vals[4], UpperCI=SLD_Vals[5])
        TempRef=Plots_out(xVals=TempObj.data.x, Best=REF_Vals[0], Wt_Mean=REF_Vals[1], Wt_StdDev=REF_Vals[2], LowerCI=REF_Vals[3], Median=REF_Vals[4], UpperCI=REF_Vals[5])
        TempPar=Pars_out(Names=PAR_Vals[0] , Best=PAR_Vals[1], Wt_Mean=PAR_Vals[2], Wt_StdDev=PAR_Vals[3], LowerCI=PAR_Vals[4], Median=PAR_Vals[5], UpperCI=PAR_Vals[6])
        TempMode=Mode(ModeLabel=Label, SampleArray=wt_Clustered_Samples, PosteriorFraction=len(wt_Clustered_Samples)/len(wt_sample_array), SLD=TempSLD, Ref=TempRef, Par=TempPar)
        TempMode.Chi=Get_Chi2_CIs(TempMode, TempObj)
        Mode_List.append(TempMode)
    return(Mode_List)

def weighted_chi2(y1=None, y2=None, err_y1=None, err_y2=None):
    """
    Calculate weighted chi-squared statistic for goodness of fit.
    
    Computes χ² = Σ[(y1 - y2)² / σ²] where σ² can include errors from
    both datasets (if provided) or just the first dataset.
    
    Parameters
    ----------
    y1 : array_like
        First dataset (typically experimental data)
    y2 : array_like
        Second dataset (typically model prediction)
    err_y1 : array_like
        Errors/uncertainties for y1 (required)
    err_y2 : array_like, optional
        Errors/uncertainties for y2 (e.g., model uncertainty)
        If None, only err_y1 is used in denominator
    
    Returns
    -------
    float
        Chi-squared value. Lower values indicate better fit.
        For N data points with M parameters, χ²/(N-M) ≈ 1 for good fit.
    
    Notes
    -----
    Error propagation:
    - If err_y2 is None: σ² = err_y1²
    - If err_y2 provided: σ² = err_y1² + err_y2² (assumes independent errors)
    
    This is NOT reduced chi-squared (not divided by degrees of freedom).
    """ 
    if err_y2 is None:
        chiSqr = np.sum(((y1 - y2)**2) / (err_y1**2))
    else:
        chiSqr = np.sum(((y1 - y2)**2) / (err_y1**2 + err_y2**2))
    return chiSqr

def Get_Chi2_CIs(mode, Obj):
    """
    Calculate chi-squared values using different statistical estimators.
    
    Computes χ² for multiple combinations of central estimates (best, mean,
    median) and error estimates (standard deviation, confidence intervals)
    to provide comprehensive goodness-of-fit assessment.
    
    Parameters
    ----------
    mode : Mode or Clean_Mode object
        Contains reflection profile estimates:
        - Ref.Best : Best-fit reflection profile
        - Ref.Wt_Mean : Weighted mean profile
        - Ref.Median : Median profile
        - Ref.Wt_StdDev : Weighted standard deviation
        - Ref.LowerCI, UpperCI : Confidence interval bounds
    Obj : refnx.analysis.Objective
        Objective containing experimental data and model
    
    Returns
    -------
    Chi_out object
        Contains six chi-squared values:
        - Best : χ² for best fit (data errors only)
        - Best_StdDev_err : χ² for best fit (data + model std dev)
        - Wt_Mean : χ² for weighted mean (data errors only)
        - Wt_Mean_StdDev_err : χ² for weighted mean (data + model std dev)
        - Median : χ² for median (data errors only)
        - Median_CI_err : χ² for median (data + CI width as error)
    
    Notes
    -----
    Different χ² values serve different purposes:
    - Best: Optimistic (ignores model uncertainty)
    - StdDev_err: Includes model uncertainty from posterior spread
    - CI_err: Conservative (uses full confidence interval width)
    """ 
    Chis=[]
    model= Obj.model(Obj.data.x, x_err=Obj.data.x_err)
    y,y_err, model = Obj._data_transform(model)
    Chi2_Best=weighted_chi2(y1=y, y2=mode.Ref.Best, err_y1=y_err)
    Chi2_Best_StdDev_err=weighted_chi2(y1=y, y2=mode.Ref.Best, err_y1=y_err, err_y2=mode.Ref.Wt_StdDev)
    Chi2_Wt_Mean=weighted_chi2(y1=y, y2=mode.Ref.Wt_Mean, err_y1=y_err)
    Chi2_Wt_Mean_StdDev_err=weighted_chi2(y1=y, y2=mode.Ref.Wt_Mean, err_y1=y_err, err_y2=mode.Ref.Wt_StdDev)
    Chi2_Median=weighted_chi2(y1=y, y2=mode.Ref.Median, err_y1=y_err)
    Chi2_Median_CI_err=weighted_chi2(y1=y, y2=mode.Ref.Median, err_y1=y_err, err_y2=mode.Ref.UpperCI-mode.Ref.LowerCI)
    Chi2s=Chi_out(Best=Chi2_Best, Best_StdDev_err=Chi2_Best_StdDev_err, Wt_Mean=Chi2_Wt_Mean, Wt_Mean_StdDev_err=Chi2_Wt_Mean_StdDev_err, Median=Chi2_Median, Median_CI_err=Chi2_Median_CI_err)
    return(Chi2s)

def AssessNoise(noise, NumberOfModes):
    # make noise object
    if noise and NumberOfModes in [0, 1]:
        NoiseAnal=Noise(Present=True, Included=True)
    elif noise:
        NoiseAnal=Noise(Present=True, Included=False)
    else:
        NoiseAnal=Noise(Present=False, Included=False)
    return(NoiseAnal)

def find_best_model(tSlice):
    """
    Select best model using Bayesian model comparison with Bayes factors.
    
    Identifies the simplest model (lowest index) that is not significantly
    worse than the highest-evidence model. Uses Bayes factors with error
    propagation to account for evidence uncertainties.
    
    Parameters
    ----------
    tSlice : T_slice object
        Time slice containing:
        - Res : list of dynesty.results.Results objects, one per model
          Each must have 'logz' and 'logzerr' arrays
    
    Returns
    -------
    int
        Index of the selected best model (simplest acceptable model)
    
    Notes
    -----
    Selection algorithm:
    1. Find model with highest log evidence (logz)
    2. Calculate Bayes Factors: BF_i = exp(logz_max - logz_i)
    3. Propagate errors: σ_BF = BF × √(σ²_logz_max + σ²_logz_i)
    4. Accept models where BF - σ_BF < 3 (weak evidence threshold)
    5. Return simplest (lowest index) among acceptable models
    
    Bayes Factor interpretation (Kass & Raftery, 1995):
    - BF < 3: Weak evidence (models equivalent)
    - 3 < BF < 20: Positive evidence
    - 20 < BF < 150: Strong evidence
    - BF > 150: Very strong evidence
    
    This implements Occam's razor: prefer simpler models unless
    evidence strongly favors complexity.
    """
    logz = []
    logzerr = []
    for Result in tSlice.Res:
        logz.append(Result["logz"][-1])
        logzerr.append(Result["logzerr"][-1])
    
    # Find highest evidence model
    highest_evidence_idx = np.argmax(logz)
    highest_evidence = logz[highest_evidence_idx]
    highest_evidence_error = logzerr[highest_evidence_idx]
    
    # Calculate Bayes Factors and errors
    bayes_factors = np.exp(highest_evidence - np.array(logz))
    bf_errors = bayes_factors * np.sqrt(highest_evidence_error**2 + np.array(logzerr)**2)
    
    # Find acceptable models (BF - error < 3)
    acceptable_models = []
    for idx, (bf, bf_err) in enumerate(zip(bayes_factors, bf_errors)):
        if bf - bf_err < 3:
            acceptable_models.append(idx)
    
    # Return simplest (lowest index) acceptable model
    # Assumes models are ordered by complexity (simple → complex)
    return min(acceptable_models)

def select_BestSLD(Tslice):
    # Get the best SLD plot list [low error, values, high error], to be uesd for smoothing in the later iterations
    BestIdx=Tslice.Idx
    BestOutPut=Tslice.Outputs[BestIdx]
    if BestOutPut.Noise.Present and BestOutPut.NumberOfModes in [0, 1]:
        SLDobj=BestOutPut.OverallAnalysis.SLD
    else: 
        SLDobj=BestOutPut.ModeList[0].SLD    
    if Tslice.Stats=='Best':
        BestSLDList=[SLDobj.Best-SLDobj.Wt_StdDev, SLDobj.Best, SLDobj.Best+SLDobj.Wt_StdDev]
    elif Tslice.Stats=='Wt_Mean':
        BestSLDList=[SLDobj.Wt_Mean-SLDobj.Wt_StdDev, SLDobj.Wt_Mean, SLDobj.Wt_Mean+SLDobj.Wt_StdDev]
    elif Tslice.Stats=='Median':
        BestSLDList=[SLDobj.LowerCI, SLDobj.Median, SLDobj.UpperCI]
    return(BestSLDList)






        
def InitiateTslice(TdataFileTupSorted, KinNum, dfMods, dicModP, dicExp, TdataFol, zed, STATS, QUANTILES):
    '''
    Builds a nested list of T_slice instances across sorted kinetic data files.

    Initialises all candidate models for each timestamped data file, extracts
    layer thickness and roughness constraints from each model structure, and
    packages them into T_slice objects for downstream fitting.

    Parameters:
    TdataFileTupSorted : list of (filename, timestamp) tuples sorted in time order.
    KinNum : int or identifier indexing the experimental kinetic dataset.
    dfMods : pandas.DataFrame containing model definitions and parameter tables.
    dicModP : dict of model parameter configurations.
    dicExp : dict of experimental metadata and setup details.
    TdataFol : str directory path containing kinetic data files.
    zed : array-like spatial axis (e.g., 300-1000 Angstrom) for SLD evaluation.
    STATS : statistical summary method used to extract fitted parameter values.
    QUANTILES : quantile specification defining parameter uncertainty intervals.

    Workflow:
    1. Loop over each (filename, timestamp) entry in TdataFileTupSorted.
    2. For every model in dfMods['Model'], instantiate an objective via INIObj,
       record it in objectiveLS, and extract layer thicknesses and roughnesses
       from objective.model.structure into Con.
    3. Construct a T_slice instance for the current time point and append it to temp.
    4. Wrap temp inside TrunLS and return TrunLS.
    '''
    TrunLS = []
    temp =[]
    for a in TdataFileTupSorted:
        Con=[]
        objectiveLS = []
        for ModelNum in range(0,len(dfMods['Model'].tolist())):
            objective = INIObj(KinNum, dfMods, dicModP, dicExp, TdataFol, ModelNum, a[0])
            objectiveLS.append(objective)
            strc=objective.model.structure
            thick_rough = [[l.thick for l in strc],[l.rough for l in strc]]
            Con.append(thick_rough)
        TimeTemp = T_slice(Time=a[1], ObjectiveT=objectiveLS, FilePath=TdataFol+str(a[0]), ConstraintParsLS=Con, zed=zed , Quantiles=QUANTILES, Stats=STATS)
        temp.append(TimeTemp)
    TrunLS.append(temp)
    return(TrunLS)

def INIcompDict(dicModP, dfMods, ModelNum):
    '''
    makes the refnx dictionary used for making the refnx objects creates slab objects as dictionary references
    '''
    ConLSName = dfMods["Contrast"][ModelNum].split('|')[0].split(',')
    ModSlabLS = dfMods["Structure"][ModelNum].split(',')
    FixedParsLS = dfMods["FixedPars"][ModelNum].split(',')

    compDict = {}
    sharedR_val = next((m for m in dicModP if m.get('Param') == 'shared_rough'), None).get('val')
    sharedR_min = next((m for m in dicModP if m.get('Param') == 'shared_rough'), None).get('min')
    sharedR_max = next((m for m in dicModP if m.get('Param') == 'shared_rough'), None).get('max')
    shared_rough = Parameter(sharedR_val, 'shared_rough', bounds=(sharedR_min,sharedR_max), vary=True)

    # create shared pars for slabs with free pars
    for a, Param in enumerate(dicModP):
        if a % 3 == 0:
            a_chemName = Param.get('Param').split(' ')[0]
            a_Tini = Param.get('val')
            a_Tmin = Param.get('min')
            a_Tmax = Param.get('max')
            a_Sini = dicModP[a+1].get('val')
            a_Smin = dicModP[a+1].get('min')
            a_Smax = dicModP[a+1].get('max')
            a_Rini = dicModP[a+2].get('val')
            a_Rmin = dicModP[a+2].get('min')
            a_Rmax = dicModP[a+2].get('max')
            if a_chemName in ConLSName + ModSlabLS+['AUXb']:
                temp = SLD(a_Sini,name=a_chemName)
                temp_L = temp(a_Tini, a_Rini)
                temp_L.thick.setp(bounds=(a_Tmin,a_Tmax), vary=True)
                temp_L.rough.setp(bounds=(a_Rmin,a_Rmax), vary=True)
                temp_L.sld.real.setp(bounds=(a_Smin,a_Smax), vary=True)
                if Param.get('Type') == "C":
                    temp_L = temp(0, shared_rough)
                    temp_L.rough.setp(bounds=(sharedR_min,sharedR_max), vary=True)
                    if a_chemName == 'Air':
                        temp_L.sld.real.setp(vary=False)
                if Param.get('Type') == "F":
                    temp_L.sld.real.setp(vary=False)
                    temp_L.thick.setp(vary=False)
                    temp_L.rough.setp(vary=False)
                if Param.get('Param') in FixedParsLS:
                    temp_L.thick.setp(vary=False)
                if dicModP[a+1].get('Param') in FixedParsLS:
                    temp_L.sld.real.setp(vary=False)
                if dicModP[a+2].get('Param') in FixedParsLS:
                    temp_L.rough.setp(vary=False)
                compDict["{0}".format(a_chemName)] = temp_L   
    return(compDict)
    

def modOut(TmodD):
    '''
    Creates refnx models of up to 13 slabs for refnx objective creation 
    '''
    x=1
    for key, value in TmodD.items():
        globals()['slab%s' % x] = value
        x += 1
    if len(TmodD) == 1:
        structure = slab1
    elif len(TmodD) == 2:
        structure = slab1 | slab2
    elif len(TmodD) == 3:
        structure = slab1 | slab2 | slab3       
    elif len(TmodD) == 4:
        structure = slab1 | slab2 | slab3 | slab4
    elif len(TmodD) == 5:
        structure = slab1 | slab2 | slab3 | slab4 | slab5
    elif len(TmodD) == 6:
        structure = slab1 | slab2 | slab3 | slab4 | slab5 | slab6
    elif len(TmodD) == 7:
        structure = slab1 | slab2 | slab3 | slab4 | slab5 | slab6 | slab7
    elif len(TmodD) == 8:
        structure = slab1 | slab2 | slab3 | slab4 | slab5 | slab6 | slab7 | slab8
    elif len(TmodD) == 9:
        structure = slab1 | slab2 | slab3 | slab4 | slab5 | slab6 | slab7 | slab8 | slab9
    elif len(TmodD) == 10:
        structure = slab1 | slab2 | slab3 | slab4 | slab5 | slab6 | slab7 | slab8 | slab9 | slab10
    elif len(TmodD) == 11:
        structure = slab1 | slab2 | slab3 | slab4 | slab5 | slab6 | slab7 | slab8 | slab9 | slab10 | slab11
    elif len(TmodD) == 12:
        structure = slab1 | slab2 | slab3 | slab4 | slab5 | slab6 | slab7 | slab8 | slab9 | slab10 | slab11 | slab12
    elif len(TmodD) == 13:
        structure = slab1 | slab2 | slab3 | slab4 | slab5 | slab6 | slab7 | slab8 | slab9 | slab10 | slab11 | slab12 | slab13 
    return structure


def MkStructure(dicModP, dfMods, KinNum, dicExp, ModelNum):
    '''
    Makes structure model with fronting and backing slabs and accounts for negative vs positive reflection 
    '''
    ModSlabLS = dfMods["Structure"][ModelNum].split(',')
    compDict = INIcompDict(dicModP, dfMods, ModelNum)
    recordExp = next((m for m in dicExp if m.get('expNum') == int(KinNum)), None)
    xSol = recordExp['Sol']
    xAng = recordExp['Angle']
    TmodD = {}
    for y in ModSlabLS:
        for key, value in compDict.items():
            if key == y:
                TmodD["{0}".format(key)] = value 
    for key, value in compDict.items():
        if key == xSol:
            TmodD["{0}".format(key)] = value
    structure = modOut(TmodD)       
    if xAng > 0:
        structure.reverse_structure=True
    return(structure, compDict)

def INIObj(KinNum, dfMods, dicModP, dicExp, TdataFol, ModelNum, File):
    '''
    Creates refnx objective 
    '''
    structure, compDict = MkStructure(dicModP, dfMods, KinNum, dicExp, ModelNum)
    recordExp = next((m for m in dicExp if m.get('expNum') == KinNum), None)
    xElec = recordExp['Electrode']
    xExpr = recordExp['Experiment']
    xCont = recordExp['Sol']
    xFilePath = TdataFol + str(File)
    data = ReflectDataset(xFilePath)
    model = ReflectModel(structure)
    bkg=  next((m for m in dicModP if m.get('Param') == 'bkg'), None).get('val')
    Scale = next((m for m in dicModP if m.get('Param') == 'scale'), None).get('val')
    model.scale.setp(Scale, vary=False)
    model.bkg.setp(bkg, vary=False)
    objective = Objective(model, data, transform=Transform('logY'))
    return(objective)
    

def MK_Dir_Pickle_FILE(RunCode, OUT_DIR_ROOT, seg, dicExp, KinNum, RunNum):
    '''
    Make outfile and create directory
    '''
    out_file_name = OUT_DIR_ROOT+r'Output_Pickles/Experiments/'+RunCode+'/RunNum'+str(RunNum)+'/RunNum'+str(RunNum)+'_SegNum'+str(seg)+".p"
    if Path(OUT_DIR_ROOT+r'Output_Pickles/Experiments/'+RunCode+'/RunNum'+str(RunNum)+'/').exists()==False:
        os.makedirs(OUT_DIR_ROOT+r'Output_Pickles/Experiments/'+RunCode+'/RunNum'+str(RunNum)+"/")
    Outfile = open(out_file_name,'wb')
    return(Outfile)

def Initiate_Tsilces_NoSLDresidual(TrunLS, zed, scale, OUT_DIR_ROOT, dicExp, KinNum, RunNum):
    '''
    Make Tslices for all data and has no constriction between neibouring profiles used as first analysis step  
    '''
    for seg, Tslice in enumerate(TrunLS[0]):
        copy_Tslice=copy.deepcopy(Tslice)
        for count, obj in enumerate(copy_Tslice.ObjectiveT):
            ConstraintPars = copy_Tslice.Con[count]
            logp_extra_class = SLDresidual(zed=zed, scale=scale, ConstraintPars=ConstraintPars, SLDresidualBool=False)
            obj.logp_extra = logp_extra_class
        Outfile=MK_Dir_Pickle_FILE(RunCode, OUT_DIR_ROOT, seg, dicExp, KinNum, RunNum)
        pickle.dump(copy_Tslice,Outfile)

# EDITED FOR INCLUSION OF REF SLD AND PAR 95 CIS AND VALUE
def runFitterOne_Parallel_pool(Tslice):
    '''
    Runs dynamic nested sampling on a single fitting objective.

    Configures a dynesty DynamicNestedSampler using multi-ellipsoidal bounding
    and random slice sampling across all varying model parameters, then executes
    posterior sampling with posterior-focused weight allocation (pfrac=1.0).

    Parameters:
    x : Objective-like object exposing logl(u), prior_transform(u), and
        varying_parameters().

    Workflow:
    1. Initialise DynamicNestedSampler with log-likelihood, prior transform,
       parameter dimensionality, bound='multi', and sample='rslice'.
    2. Run nested sampling with wt_kwargs={'pfrac': 1.0} and silent progress
       output (print_progress=False) for clean parallel worker execution.
    3. Extract sampler results and return the (objective, results) tuple.    
    '''
    if __name__ == '__main__':
        pool = mp.Pool()
        resultsLS = list(pool.map(fitMulti_pool, [obj for obj in Tslice.ObjectiveT]))
        pool.close()
        pool.join()      
        Tslice.ObjectiveT= [item[0] for item in resultsLS]
        Tslice.Res= [item[1] for item in resultsLS]
        Tslice = Make_SLD_REF_LSs(Tslice)
        return(Tslice)


def fitMulti_pool(x):
    '''
    Defines sampling method for analysis
    '''
    dsampler = DynamicNestedSampler(
        x.logl,
        x.prior_transform,
        ndim=len(x.varying_parameters()),
        bound='multi',
        sample='rslice'
    )
    dsampler.run_nested(wt_kwargs={'pfrac': 1.0}, print_progress=False)
    Res = dsampler.results
    return (x, Res)


def RtnSortedTup(TdataFol):
    '''
    windows vs linux filename sorting issue
    organises files by their place in the dataset
    '''
    allfiles = [f for f in listdir(TdataFol) if isfile(join(TdataFol, f))]
    TdataFiles = list(filter(lambda x: x.endswith('.dat'), allfiles))
    TdataFileTup = [(s, int(s.split("_")[-1].split(".")[0])) for s in TdataFiles]
    TdataFileTupSorted = sorted(TdataFileTup, key=lambda x: x[1])
    return(TdataFileTupSorted)

class Echem_Class():
    '''
    for attaching echem data to the NR data
    '''
    def __init__(self, Name=None, Voltage_LS=None, Time_LS_s=None, Time_LS_h=None, Nyquist_ImCycleLS=None, Nyquist_ReCycleLS=None, NyquistTime_LS=None,  StartTime=None):
        self.Name=Name,  
        self.Voltage_LS=Voltage_LS, 
        self.Time_LS_s=Time_LS_s,  
        self.Time_LS_h=Time_LS_h,  
        self.Nyquist_ImCycleLS=Nyquist_ImCycleLS,  
        self.Nyquist_ReCycleLS=Nyquist_ReCycleLS,  
        self.NyquistTime_LS=NyquistTime_LS,   
        self.StartTime=StartTime
        

class Analysis_Class():
    '''
    Holds all information on the analysis run 
    '''
    def __init__(self, RunNum=None, ChargeStart=None, ChargeStop=None, zed=None, RunCode=None, OutDirName=None, Tslice_LS=None, Echem_Object=None, EchemStart=None):
        self.RunNum=RunNum
        self.RunCode=RunCode
        self.OutDirName=OutDirName
        self.ChargeStart=ChargeStart
        self.ChargeStop=ChargeStop
        self.EchemStart=EchemStart
        self.zed=zed
        self.Tslice_LS=Tslice_LS
        self.Echem_Object=Echem_Object 



def Make_Echem(Echem_Path, UnderTitle):
    Echem_Files = [join(Echem_Path, f) for f in listdir(Echem_Path) if isfile(join(Echem_Path, f))]
    orderLS=[]
    for file in Echem_Files:
        order=int(file.split('_')[-3])
        orderLS.append(order)
    sorted_lists = sorted(zip(orderLS, Echem_Files))
    orderLS, Echem_Files = zip(*sorted_lists)
    VoltLS = []
    TimeLS = []
    Nyquist_ImCycleLS = []
    Nyquist_ReCycleLS = []
    NyquistTime_LS = []
    for Count, Echem_File in enumerate(Echem_Files):
    #     Get dataframe of files 
        with open(Echem_File, 'r', encoding='cp1252') as f:
            lines = f.readlines()
        headNum = int(lines[1].split()[-1])
        df = pd.read_csv(Echem_File, skiprows=headNum-1,delimiter = "\t",  encoding = 'cp1252')
    # get voltage and time profile lists
        VoltLS.append(df['<Ewe>/V'].tolist())
        TimeLS.append(df['time/s'].tolist())
    # get nyquist plot details real imaginary impedance and time each cycle covers
        if 'GEIS_C' in Echem_File:
            if 'cycle number' in df.columns.tolist():
                MAXcycles = int(df['cycle number'].max())
                if MAXcycles == 1:
                    Nyquist_ImCycleLS.append(df['-Im(Z)/Ohm'].tolist())
                    Nyquist_ReCycleLS.append(df['Re(Z)/Ohm'].tolist())
                    NyquistTime_LS.append(df['time/s'].tolist())
                else:
                    ReList=df['Re(Z)/Ohm'].tolist()
                    ImList=df['-Im(Z)/Ohm'].tolist()
                    TimeList=df['time/s'].tolist()
                    CycleLen = df['cycle number'].value_counts()[1]
                    CycleCount=0
                    tempRe=[]
                    tempIm=[]
                    tempTime=[]
                    for cycle in range(1,MAXcycles+1):
                        CycleLen = df['cycle number'].value_counts()[cycle]
                        tempRe.append(ReList[CycleCount:CycleCount+CycleLen])
                        tempIm.append(ImList[CycleCount:CycleCount+CycleLen])
                        tempTime.append(TimeList[CycleCount:CycleCount+CycleLen])
                        CycleCount+=CycleLen
                    Nyquist_ImCycleLS.extend(tempIm)
                    Nyquist_ReCycleLS.extend(tempRe)
                    NyquistTime_LS.extend(tempTime)
    # combine all Voltage and time list of lists
    Voltage_LS=sum(VoltLS, [])
    Time_LS_s=np.array(sum(TimeLS, []))
    Time_LS_h=(Time_LS_s)/60**2
    Echem_Object = Echem_Class(Name=UnderTitle, Voltage_LS=Voltage_LS, Time_LS_s=Time_LS_s, Time_LS_h=Time_LS_h, Nyquist_ImCycleLS=Nyquist_ImCycleLS, Nyquist_ReCycleLS=Nyquist_ReCycleLS, NyquistTime_LS=NyquistTime_LS)
    return (Echem_Object)
    

def order_filenames(filenames):
    """
    Orders a list of filenames containing "RunNum#_SegNum$.p" format, ignoring the # part.

    Args:
    filenames: A list of strings containing filenames.

    Returns:
    A new list of filenames ordered by the integer value in "SegNum$".
    """
    pattern = r"RunNum[^_]*_SegNum(\d+)\.p"  # Regex pattern to capture integer, ignoring #

    def get_segment_number(filename):
        match = re.search(pattern, filename)
        if match:
            return int(match.group(1))  # Extract and convert captured integer to int
        else:
            return float("inf")  # Assign positive infinity for non-matching filenames

    return sorted(filenames, key=get_segment_number)

# changed / needs changing to format SLDs 
def Initiate_Tslices_RunPlusSLDresidual(PicklesOUT_ordered, zed, Prime_SLD_fit, scale, RunCode, OUT_DIR_ROOT, dicExp, KinNum, RunNum):
    Tslice_LS=[]
    for file in PicklesOUT_ordered:
        Tslice=pickle.load(open(file,'rb'))
        Tslice_LS.append(Tslice)
    
    for seg, Tslice in enumerate(Tslice_LS):
        copy_Tslice=copy.deepcopy(Tslice)
        for count, obj in enumerate(copy_Tslice.ObjectiveT):
            strc=obj.model.structure
            thick_rough = [[l.thick for l in strc],[l.rough for l in strc]]
            ConstraintPars = thick_rough
            if seg == 0:
                logp_extra_class = SLDresidual(zed=zed, past_sld=Prime_SLD_fit, future_sld=Tslice_LS[seg+1].BestSLD, scale=scale, ConstraintPars=ConstraintPars, SLDresidualBool=True)
            elif seg == len(Tslice_LS)-1:
                logp_extra_class = SLDresidual(zed=zed, past_sld=Tslice_LS[seg-1].BestSLD, scale=scale, ConstraintPars=ConstraintPars, SLDresidualBool=True)
            else:
                logp_extra_class = SLDresidual(zed=zed, past_sld=Tslice_LS[seg-1].BestSLD, future_sld=Tslice_LS[seg+1].BestSLD, scale=scale, ConstraintPars=ConstraintPars, SLDresidualBool=True)
            obj.logp_extra = logp_extra_class
        Outfile=MK_Dir_Pickle_FILE(RunCode, OUT_DIR_ROOT, seg, dicExp, KinNum, RunNum)
        pickle.dump(copy_Tslice,Outfile)




    '''
    
    
    Plotting code
    
    
                     
    '''


def Make_Run_Object(OutDirName, RunCode, RunNum, zed, Dummy=None, EchemStart=None, ChargeStart=None, ChargeStop=None,  Echem_Path = None, UnderTitle=None):
    # Create list of output pickles
    PicklesOUT = [join(OutDirName, f) for f in listdir(OutDirName) if isfile(join(OutDirName, f))]
    
    # Ordering of data here instead of below 
    PicklesOUT_ordered = order_filenames(PicklesOUT)
    GraphDirName =join(OutDirName, 'Graphs/')

    # Create output dir for graphs
    if not os.path.exists(GraphDirName):
        os.makedirs(GraphDirName)
    
    Tslice_LS=[]
    for file in PicklesOUT_ordered:
        Tslice=pickle.load(open(file,'rb'))
        Tslice_LS.append(Tslice)
    
    if Dummy == False:
        RunObject=Analysis_Class(
            Tslice_LS=Tslice_LS, 
            EchemStart=EchemStart, 
            ChargeStart=ChargeStart, 
            ChargeStop=ChargeStop, 
            zed=zed, 
            OutDirName=OutDirName, 
            RunCode=RunCode,
            RunNum=RunNum,
            Echem_Object=Make_Echem(Echem_Path, UnderTitle)
        )
        # for synthetic data
    elif Dummy == True:
        RunObject=Analysis_Class(
            Tslice_LS=Tslice_LS, 
            zed=zed, 
            OutDirName=OutDirName, 
            RunCode=RunCode,
            RunNum=RunNum
        )        
    
    PickleFileName=RunCode+'_R'+str(RunNum)+'_Object.p'
    pickle.dump(RunObject, open(join(GraphDirName, PickleFileName), 'wb'))
    return RunObject


'''
Experiment graphs wich include echem data
'''

def Generate_Graphs_Experiment(RunObject, Detail_Level, Echem_Exp_Name, Prime_SLD_fit, OutDirName, dpi, SubSample, RunCode, RunNum):
    if Detail_Level == 'Full Details':
        Make_ColourMap(RunObject, Echem_Exp_Name)
        Make_ColourMap_Err(RunObject, Echem_Exp_Name)
        SLD_Overview_Plt(RunObject, Echem_Exp_Name, SubSample)
        MkRefPlot(RunObject, Echem_Exp_Name, SubSample)
        # TsliceDataPlots_PNG(RunObject, Echem_Exp_Name, Prime_SLD_fit, dpi)
        # TsliceDataPlots_MP4(OutDirName, RunObject) Broken
        All_Parameters_Plt(RunObject, Echem_Exp_Name)
        Selected_Parameters_Plt(RunObject, Echem_Exp_Name)
        Selected_Models_Plt(RunObject, Echem_Exp_Name)
        Run_Logz_Chi_Overview(RunObject, Echem_Exp_Name)
        for Tseg, Tslice in enumerate(RunObject.Tslice_LS):
            for Model_Index, Output in enumerate(Tslice.Outputs):
                Clustered_Output_Corner_Plot_PNG(Output, Tseg, Model_Index, dpi, 'Save', OutDirName)
                Clustered_Output_Reduced_Dimension_Corner_Plot_PNG(Output, Tseg, Model_Index, dpi, 'Save', OutDirName)
            Time_Seg_Models_Modes_SLD_Plts(Tseg, RunCode, RunNum, Tslice, OutDirName, dpi)
            Time_Seg_Models_Modes_SLD_differnce_Plts(Tseg, RunCode, RunNum, Tslice, OutDirName, dpi)
            Time_Seg_Models_Modes_REF_Plts(Tseg, RunCode, RunNum, Tslice, OutDirName, dpi)
            Time_Seg_Models_Modes_REF_differnce_Plts(Tseg, RunCode, RunNum, Tslice, OutDirName, dpi)
            Time_Seg_Models_Best_Modes_SLD_Plt(Tseg, RunCode, RunNum, Tslice, OutDirName, dpi)
            Time_Seg_Models_Differences_Best_Modes_SLD_Plt(Tseg, RunCode, RunNum, Tslice, OutDirName, dpi)
            Time_Seg_Models_Best_Mode_REF_Plt(Tseg, RunCode, RunNum, Tslice, OutDirName, dpi)
            Time_Seg_Models_Best_Mode_REF_differnce_Plt(Tseg, RunCode, RunNum, Tslice, OutDirName, dpi)

        # Corner_Plot_Models_MP4(OutDirName) Broken
        # Corner_Plot_Best_MP4(RunObject) Broken
    elif Detail_Level == 'Overview':
        Make_ColourMap(RunObject, Echem_Exp_Name)
        Make_ColourMap_Err(RunObject, Echem_Exp_Name)
        SLD_Overview_Plt(RunObject, Echem_Exp_Name, SubSample)
        MkRefPlot(RunObject, Echem_Exp_Name, SubSample)
        Selected_Models_Plt(RunObject, Echem_Exp_Name)
        Run_Logz_Chi_Overview(RunObject, Echem_Exp_Name)


# reduced dimension and corner plt for use in testing clustering success and selection criteria
def _make_subplots(nx, ny, xsize, ysize):
    fig, axes = plt.subplots(nx, ny, figsize=(xsize, ysize))
    axes = np.asarray(axes).reshape(nx, ny)
    return fig, axes

def _make_Reduced_Dimension_subplots(nx, ny, xsize, ysize):
    fig, axes = plt.subplots(nx-1, ny-1, figsize=(xsize, ysize))
    axes = np.asarray(axes).reshape(nx-1, ny-1)
    return fig, axes

def rotate_ticks(ax, xy):
    if xy == 'x':
        labs = ax.get_xticklabels()
    else:
        labs = ax.get_yticklabels()
    for lab in labs:
        lab.set_rotation(45)

def return_string(boolean_value, TrueString, FlaseString):
  return TrueString if boolean_value else FlaseString
    

def Shorthand_Corner_Plot_PNG(Tslice, Method_Number, Tseg, Model_Number, Sorted_Cluster_Labels, Weighted_Samples, Mode_Samples_Dict_Array, Clustering_Assement_Outcome_String, Return_Graphs, Clustering_Attempt_Number, dpi):
    SmoothFactor=0.02
    color_map = {'Mode 1': 'mediumblue', 'Mode 2': 'blueviolet', 'Mode 3': 'violet', 'Mode 4': 'deeppink', 'Mode 5': 'lightpink', 'Noise': 'k'} 
    color_list=[color_map[val] for val in Sorted_Cluster_Labels][::-1]
    ALPHA=0.005
    # Extract all weighted samples.
    samples = Weighted_Samples.T
    
    # Determine plotting bounds.
    span=[]
    for parmeterValues in samples:
        span.append((np.min(parmeterValues), np.max(parmeterValues)))
    # Slice samples based on provided `dims`.
    ndim, nsamps = samples.shape
    
    # Set labels
    Parameters_List = Tslice.Outputs[Model_Number].OverallAnalysis.Par.Names
    Parameter_Labels=[]
    for Parameter in Parameters_List:
        if 'shared' in Parameter:
            Parameter_Labels.append(r'Surface RMS Roughness / $\AA$')
        elif 'rough' in Parameter:
            Parameter_Labels.append(Parameter.split()[0]+r' RMS Roughness / $\AA$')
        elif 'thick' in Parameter:
            Parameter_Labels.append(Parameter.split()[0]+r' Thickness / $\AA$')
        elif 'sld' in Parameter:
            Parameter_Labels.append(Parameter.split()[0]+r' SLD / $10^{-6} \AA^{-2}$')
    labels = Parameter_Labels
    # Smoothing for density plots
    smooth = [SmoothFactor for i in range(ndim)]
    
    # Setup axis layout (from `corner.py`).
    factor = 2.0  # size of side of one panel
    lbdim = 0.5 * factor  # size of left/bottom margin
    # trdim = 0.5*factor # size of top/right margin
    trdim = 0.5*factor + 0.05 * factor * (ndim-5)  # size of top/right margin
    whspace = 0.05  # size of width/height margin
    plotdim = factor * ndim + factor * (ndim - 1.) * whspace  # plot size
    dim = lbdim + plotdim + trdim  # total size
    
    # Initialize figure.
    fig, axes = _make_subplots(ndim, ndim, dim, dim)
    
    # Format figure.
    lb = lbdim / dim
    tr = (lbdim + plotdim) / dim
    fig.subplots_adjust(left=lb,
                        bottom=lb,
                        right=tr,
                        top=tr,
                        wspace=whspace,
                        hspace=whspace)
    
    Basefontsize=10
    scale_fontsize=Basefontsize*(plotdim/8)
    # Plotting.
    for i in range(ndim):
        ax = axes[i, i]
    
        # Plot the 1-D marginalized posteriors.
    
        # Setup axes
        ax.set_xlim(span[i])
        ax.xaxis.set_major_locator(MaxNLocator(5, prune="lower"))
        ax.yaxis.set_major_locator(NullLocator())
        # Label axes.
        sf = ScalarFormatter(useMathText=False)
        ax.xaxis.set_major_formatter(sf)
        if i < ndim - 1:
            ax.set_xticklabels([])
        else:
            rotate_ticks(ax, 'x')
            ax.set_xlabel(labels[i])
            # ax.set_xlabel(labels[i], **label_kwargs)
            ax.xaxis.set_label_coords(0.5, -0.3)
        # Generate distribution.
        sx = smooth[i]
        # Oversample the data relative to the
        # smoothing filter by a factor of 10, then use a Gaussian
        # filter to smooth the results.
        bins = int(round(10. / sx))
        for idx, mode in enumerate(reversed(Sorted_Cluster_Labels)):
            x=Mode_Samples_Dict_Array[mode].T[i]
            n, b = np.histogram(x,
                                bins=bins,
                                range=np.sort(span[i]))
            n = norm_kde(n, 10.)
            b0 = 0.5 * (b[1:] + b[:-1])
            n, b, _ = ax.hist(b0,
                              bins=b,
                              weights=n,
                              range=np.sort(span[i]),
                              color=color_list[idx],
                              alpha=0.25
                             )
            # Plot medians.
            if mode != 'Noise':
                q = np.median(x)
                ax.axvline(q, lw=2, ls="dashed", color=color_list[idx])
            if idx == len(Sorted_Cluster_Labels)-1:
                # Set titles.
                if mode != 'Noise':
                    fmt = "{{0:{0}}}".format('.2f').format
                    title = r"${{{0}}}$"
                    title = title.format(fmt(q))
                    title = "{0}\n{1}".format(labels[i], title)
                    ax.set_title(title, fontsize=Basefontsize)
                else:
                    title = labels[i]
                    ax.set_title(title, fontsize=Basefontsize)
                   
    
        for j in range(ndim):
            if ndim == 1:
                ax = axes
            else:
                ax = axes[i, j]
    
            # Plot the 2-D marginalized posteriors.
    
            # Setup axes.
            if j > i:
                ax.set_frame_on(False)
                ax.set_xticks([])
                ax.set_yticks([])
                continue
            elif j == i:
                continue
    
            ax.xaxis.set_major_locator(
                MaxNLocator(5, prune="lower"))
            ax.yaxis.set_major_locator(
                MaxNLocator(5, prune="lower"))
            # Label axes.
            sf = ScalarFormatter(useMathText=False)
            ax.xaxis.set_major_formatter(sf)
            ax.yaxis.set_major_formatter(sf)
            if i < ndim - 1:
                ax.set_xticklabels([])
            else:
                rotate_ticks(ax, 'x')
                ax.set_xlabel(labels[j])
                # ax.set_xlabel(labels[j], **label_kwargs)
                ax.xaxis.set_label_coords(0.5, -0.3)
            if j > 0:
                ax.set_yticklabels([])
            else:
                rotate_ticks(ax, 'y')
                ax.set_ylabel(labels[i])
                # ax.set_ylabel(labels[i], **label_kwargs)
                ax.yaxis.set_label_coords(-0.3, 0.5)
            for idx, mode in enumerate(reversed(Sorted_Cluster_Labels)):
                x=Mode_Samples_Dict_Array[mode].T[j]
                y=Mode_Samples_Dict_Array[mode].T[i]
                ax.scatter(x, y, s=1, color=color_list[idx], alpha=.05)
            SPAN=[span[j], span[i]]
            ax.set_xlim(SPAN[0])
            ax.set_ylim(SPAN[1])
    
    # add mode lable ledgend:
    MODE_LABELS=[]
    for mode in Sorted_Cluster_Labels:
        MODE_LABELS.append(mode+" - Posterior Fraction: "+ f"{(len(Mode_Samples_Dict_Array[mode].T[0])/nsamps):.{2}f}")
    legend_handles = [plt.Line2D([], [], color=color_list[::-1][i], label=label) for i, label in enumerate(MODE_LABELS)]
    fig.legend(handles=legend_handles, loc='center right', fontsize=scale_fontsize*.8, title = "Modes", title_fontsize =scale_fontsize, frameon = False, labelspacing=2)
    titleText="Corner plot depicting posterior distribution of time segment "+str(Tseg)+" model "+str(Model_Number+1)+" clustered using method "+str(Method_Number)+".\n"+Clustering_Assement_Outcome_String
    fig.suptitle(titleText, wrap=True, fontsize=scale_fontsize*.8)

    if Return_Graphs == 'Show':
        plt.show()
    elif Return_Graphs == 'Save':
        ClusteringDir=OutDirName+'/Graphs/ClusteringPlots/TimeSegment_'+str(Tseg)+'/Model_'+str(Model_Number+1)+'/'
        if not os.path.exists(ClusteringDir):
            os.makedirs(ClusteringDir)
        plt.savefig(ClusteringDir+'Tseg_'+str(Tseg)+'_Model_'+str(Model_Number+1)+'_Attempt_'+str(Clustering_Attempt_Number)+'_Method_'+str(Method_Number)+'_Corner.png', dpi=dpi)
    plt.close(fig)
    del fig

def Shorthand_Reduced_Dimension_Corner_Plot_PNG(Tslice, Method_Number, Tseg, Model_Number, Sorted_Cluster_Labels, reduced_data, label_list, Clustering_Assement_Outcome_String, Return_Graphs, Clustering_Attempt_Number, dpi):
    SmoothFactor=0.02
    color_map = {'Mode 1': 'mediumblue', 'Mode 2': 'blueviolet', 'Mode 3': 'violet', 'Mode 4': 'deeppink', 'Mode 5': 'lightpink', 'Noise': 'k'} 
    color_list=[color_map[val] for val in Sorted_Cluster_Labels][::-1]
    ALPHA=0.005
    
    red_wt_sample_array=reduced_data
    Mode_Reduced_Samples_Dict_Array=Get_wt_Clustered_Samples(label_list, red_wt_sample_array)
    ModeList=Sorted_Cluster_Labels
    color_list=[color_map[val] for val in ModeList][::-1]

    # Extract all weighted reduced dimension samples.
    samples = reduced_data.T
    # Determine plotting bounds.
    span=[]
    for parmeterValues in samples:
        span.append((np.min(parmeterValues), np.max(parmeterValues)))
    # Slice samples based on provided `dims`.
    ndim, nsamps = samples.shape
    # Set labels
    labels=[]
    for Value in range(1,10):
        if Value<=ndim:
            labels.append('Dimension '+str(Value)+r' / a.u.')
    
    # Setup axis layout (from `corner.py`).
    factor = 2.0  # size of side of one panel
    lbdim = 0.5 * factor  # size of left/bottom margin
    # trdim = 0.5*factor # size of top/right margin
    trdim = 0.5*factor + 0.05 * factor * (ndim-5)  # size of top/right margin
    whspace = 0.05  # size of width/height margin
    plotdim = factor * ndim + factor * (ndim - 1.) * whspace  # plot size
    dim = lbdim + plotdim + trdim  # total size
    
    # Initialize figure.
    fig, axes = _make_Reduced_Dimension_subplots(ndim, ndim, dim, dim)
    
    # Format figure.
    lb = lbdim / dim
    tr = (lbdim + plotdim) / dim
    fig.subplots_adjust(left=lb,
                        bottom=lb,
                        right=tr,
                        top=tr,
                        wspace=whspace,
                        hspace=whspace)
    
    Basefontsize=10
    scale_fontsize=Basefontsize*(plotdim/8)

    # Plotting.
    if ndim == 2:
        ax = axes[0,0]
        for idx, mode in enumerate(reversed(ModeList)):
            x=Mode_Reduced_Samples_Dict_Array[mode].T[0]
            y=Mode_Reduced_Samples_Dict_Array[mode].T[1]
            ax.scatter(x, y, s=1, color=color_list[idx], alpha=.05)
        ax.set_xlim(span[0])
        ax.set_ylim(span[1])
        ax.set_xlabel(labels[0])
        ax.set_ylabel(labels[1])
    
    
    for i in range(ndim-1):
        for j in range(ndim-1):
        # for j in range(ndim-1, 1,-1):
            ax = axes[i, j]
    
            # Plot the 2-D marginalized posteriors.
    
            # Setup axes.
            if j > i:
                ax.set_frame_on(False)
                ax.set_xticks([])
                ax.set_yticks([])
                continue
                
    
            # Label axes.
            if i < ndim - 2:
                ax.set_xticklabels([])
            else:
                ax.set_xticklabels([])
                ax.set_xlabel(labels[j])
            if j > 0:
                ax.set_yticklabels([])
            else:
                ax.set_yticklabels([])
                ax.set_ylabel(labels[i+1])
            for idx, mode in enumerate(reversed(ModeList)):
                x=Mode_Reduced_Samples_Dict_Array[mode][:, j]
                y=Mode_Reduced_Samples_Dict_Array[mode][:, i+1]
                ax.scatter(x, y, s=1, color=color_list[idx], alpha=.05)
            SPAN=[span[j], span[i+1]]
            ax.set_xlim(SPAN[0])
            ax.set_ylim(SPAN[1])


    # add mode lable ledgend:
    MODE_LABELS=[]
    for mode in Sorted_Cluster_Labels:
        MODE_LABELS.append(mode+" - Posterior Fraction: "+ f"{(len(Mode_Reduced_Samples_Dict_Array[mode].T[0])/nsamps):.{2}f}")
    legend_handles = [plt.Line2D([], [], color=color_list[::-1][i], label=label) for i, label in enumerate(MODE_LABELS)]
    if ndim==2:
        ax.legend(handles=legend_handles, loc='upper right', fontsize="small", title = "Modes", title_fontsize ="small", labelspacing=2, facecolor='lightgray')
    elif ndim==3:
        fig.legend(handles=legend_handles, loc=(0.6, 0.7), fontsize="small", title = "Modes", title_fontsize ="small", labelspacing=2, frameon = False)
    else:
        fig.legend(handles=legend_handles, loc='center right', fontsize="small", title = "Modes", title_fontsize ="small", frameon = False, labelspacing=2)

        
    titleText="Corner plot depicting a dimensional reduction of the posterior distribution of time segment "+str(Tseg)+" model "+str(Model_Number+1)+" clustered using method "+str(Method_Number)+".\n"+Clustering_Assement_Outcome_String
    fig.suptitle(titleText, wrap=True, fontsize="small")

    if Return_Graphs == 'Show':
        plt.show()
    elif Return_Graphs == 'Save':
        ClusteringDir=OutDirName+'/Graphs/ClusteringPlots/TimeSegment_'+str(Tseg)+'/Model_'+str(Model_Number+1)+'/'
        if not os.path.exists(ClusteringDir):
            os.makedirs(ClusteringDir)
        plt.savefig(ClusteringDir+'Tseg_'+str(Tseg)+'_Model_'+str(Model_Number+1)+'_Attempt_'+str(Clustering_Attempt_Number)+'_Method_'+str(Method_Number)+'_Reduced_Corner.png', dpi=dpi)
    plt.close(fig)
    del fig

def truncate_colormap(cmap, minval=0.0, maxval=1.0, n=-1):
    if n == -1:
        n = cmap.N
    new_cmap = mcolors.LinearSegmentedColormap.from_list(
         'trunc({name},{a:.2f},{b:.2f})'.format(name=cmap.name, a=minval, b=maxval),
         cmap(np.linspace(minval, maxval, n)))
    return new_cmap


def AmpFillBetween(RunObject, SubSample):
    TrunLS= RunObject.Tslice_LS
    StartTime=RunObject.EchemStart
    ChargeStart=RunObject.ChargeStart
    ChargeStop=RunObject.ChargeStop
    
    for Tseg, Tslice in enumerate(TrunLS):
        if Tslice.Time -StartTime >= ChargeStart:
            StartCycle=Tseg
            break
    for Tseg, Tslice in enumerate(TrunLS):
        if Tslice.Time -StartTime > ChargeStop:
            EndCycle=Tseg
            break
    obj=TrunLS[StartCycle].ObjectiveT
    maxIndexStart = TrunLS[StartCycle].Idx
    maxIndexEnd = TrunLS[EndCycle].Idx
    model=obj[maxIndexStart].model(obj[maxIndexStart].data.x, x_err=obj[maxIndexStart].data.x_err)
    dataY, dataY_err, startmodel = obj[maxIndexStart]._data_transform(model)

    obj=TrunLS[EndCycle].ObjectiveT
    model=obj[maxIndexEnd].model(obj[maxIndexEnd].data.x, x_err=obj[maxIndexEnd].data.x_err)
    dataY, dataY_err, endmodel = obj[maxIndexEnd]._data_transform(model)

    x=obj[maxIndexEnd].data.x
    startY=(startmodel-(len(RunObject.Tslice_LS)/SubSample-StartCycle/SubSample-1))/2
    endY= (endmodel-(len(RunObject.Tslice_LS)/SubSample-EndCycle/SubSample-1))/2
    return(x,startY,endY)


def MkRefPlot(RunObject, Echem_Exp_Name, SubSample):  
    OutDirName=RunObject.OutDirName
    StartTime=RunObject.EchemStart
    ChargeStart=RunObject.ChargeStart
    ChargeStop=RunObject.ChargeStop
    RunCode=RunObject.RunCode
    RunNum=RunObject.RunNum
    
       #     Colour list
    Tslice_LS_Len=len(RunObject.Tslice_LS)
    layerLen=len(RunObject.Tslice_LS[0].ObjectiveT)
    cmap = mpl.colormaps["YlGnBu"]
    cmap = truncate_colormap(cmap,minval=0.25, maxval=Tslice_LS_Len/Tslice_LS_Len, n=-1)
    colors = [cmap(i / (Tslice_LS_Len - 1)) for i in range(Tslice_LS_Len)]

    fig = plt.figure(figsize=[8.3, 11.7])
    incriment=SubSample*((RunObject.Tslice_LS[1].Time-RunObject.Tslice_LS[0].Time)/60)
    fmtIncriment=f"{incriment:.1f}"
    TitleText= Echem_Exp_Name+'\nOverview of reflectivity curves modelled for analysis run '+str(RunNum)+', subsampled at every '+str(incriment)+' minutes of aquisition'
    fig.suptitle(TitleText, fontsize=16, wrap=True, y=0.95)
    for Tseg, Tslice in enumerate(RunObject.Tslice_LS):
        if Tseg%SubSample == 0:
            maxIndex = Tslice.Idx
            maxLogz, maxLogzerr=Tslice.Outputs[maxIndex].Logz
            obj=Tslice.ObjectiveT[maxIndex]
            model=obj.model(obj.data.x, x_err=obj.data.x_err)
            dataY, dataY_err, model = obj._data_transform(model)
            # x=Tslice.Outputs[maxIndex].OverallAnalysis.xVals
            x=obj.data.x
            dataY=(dataY-(1*(Tslice_LS_Len/SubSample-Tseg/SubSample-1)))/2
            if Tslice.Outputs[maxIndex].Noise.Present and Tslice.Outputs[maxIndex].NumberOfModes in [0, 1]:
                BestChi=Tslice.Outputs[maxIndex].OverallAnalysis.Chi.Median_CI_err
                OutY=Tslice.Outputs[maxIndex].OverallAnalysis.Ref.Median
                OutY_errLo=Tslice.Outputs[maxIndex].OverallAnalysis.Ref.LowerCI
                OutY_errHi=Tslice.Outputs[maxIndex].OverallAnalysis.Ref.UpperCI
            else: 
                BestChi=Tslice.Outputs[maxIndex].ModeList[0].Chi.Median_CI_err
                OutY=Tslice.Outputs[maxIndex].ModeList[0].Ref.Median
                OutY_errLo=Tslice.Outputs[maxIndex].ModeList[0].Ref.LowerCI
                OutY_errHi=Tslice.Outputs[maxIndex].ModeList[0].Ref.UpperCI
            if Tseg ==0:
                dat=plt.errorbar(x, dataY, yerr=dataY_err, color='k', linestyle='', barsabove=True, marker = 'o', markersize = 2, label="Data" )
            else:
                plt.errorbar(x, dataY, yerr=dataY_err, color='k', linestyle='', barsabove=True, marker = 'o', markersize = 2 )
            plt.plot(x, (OutY-(1*(Tslice_LS_Len/SubSample-Tseg/SubSample-1)))/2, color=colors[Tseg])
            plt.fill_between(x, (OutY_errLo-(1*(Tslice_LS_Len/SubSample-Tseg/SubSample-1)))/2, (OutY_errHi-(1*(Tslice_LS_Len/SubSample-Tseg/SubSample-1)))/2, color=colors[Tseg], alpha = 0.3)
            # plt.plot(x, (np.log10(np.array(Tslice.Ref[maxIndex][1]))-(1*(Tslice_LS_Len/SubSample-Tseg/SubSample-1)))/2, color=colors[Tseg])
            # plt.fill_between(x, (np.log10(np.array(Tslice.Ref[maxIndex][0]))-(1*(Tslice_LS_Len/SubSample-Tseg/SubSample-1)))/2, (np.log10(np.array(Tslice.Ref[maxIndex][2]))-(1*(Tslice_LS_Len/SubSample-Tseg/SubSample-1)))/2, color=colors[Tseg], alpha = 0.3)
            fmtLogzerr=f"{maxLogzerr:.2f}"
            chiSqr='\u03C7$^2$: '+str(int(BestChi))+'\nLog Evidence: '+str(int(maxLogz))+' \u00B1 ' + fmtLogzerr
            plt.text(x[0]-0.028, dataY[0]-.05,chiSqr, fontsize=6)
    x,startY,endY=AmpFillBetween(RunObject, SubSample)
    plt.fill_between(x, startY, endY, color='k', alpha = 0.075)

    LedgPathes=[dat,Patch(facecolor='k',alpha=0.075, lw=0,
                    label='-2 mA applied')]
    plt.xlabel('Q /  \u00C5$^{-1}$', fontsize=16)    
    plt.ylabel('log(R)', fontsize=16)
#     plt.tight_layout()
    plt.xlim(-0.019, 0.09)
    # plt.ylim(-(Tslice_LS_Len)/SubSample, 1)
    plt.tick_params(axis='both', labelsize=14)
    plt.yticks([])
    
    TimeLS=[]
    for Tseg, Tslice in enumerate(RunObject.Tslice_LS):
        TimeLS.append(Tslice.Time)
    TickLabelTimes=[]
    for t in range(int(max(TimeLS))):
        if t%3600 == 0:
            TickLabelTimes.append(int(t/3600))


    timeTicksIndex=[]
    for target in TickLabelTimes:
        Target=target*60*60 + ChargeStart
        closest_index=min(range(len(TimeLS)), key=lambda i: abs(TimeLS[i] - Target))
        timeTicksIndex.append(closest_index)

    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(vmin=0, vmax=Tslice_LS_Len))
    cbar = plt.colorbar(sm,ax=fig.axes[0], orientation="vertical")
    cbar.set_ticks(ticks=timeTicksIndex)
    cbar.set_ticklabels(TickLabelTimes)
    cbar.ax.tick_params(labelsize=14)
    cbar.set_label('Time relative to start of applied current / h', fontsize=16)
    sm.set_array([])
    
    plt.savefig(OutDirName+'/Graphs/'+RunCode+"_Run"+str(RunNum)+"_AllREFs.svg", bbox_inches='tight')
    plt.close(fig)
    del fig
    
def SLD_Overview_Plt(RunObject, Echem_Exp_Name, SubSample):
    TrunLS= RunObject.Tslice_LS
    OutDirName=RunObject.OutDirName
    StartTime=RunObject.EchemStart
    ChargeStart=RunObject.ChargeStart
    ChargeStop=RunObject.ChargeStop
    RunCode=RunObject.RunCode
    RunNum=RunObject.RunNum
    zed=RunObject.zed

    #     Colour list
    Tslice_LS_Len=len(RunObject.Tslice_LS)
    layerLen=len(RunObject.Tslice_LS[0].ObjectiveT)
    cmap = mpl.colormaps["YlGnBu"]
    cmap = truncate_colormap(cmap,minval=0.25, maxval=Tslice_LS_Len/Tslice_LS_Len, n=-1)
    colors = [cmap(i / (Tslice_LS_Len - 1)) for i in range(Tslice_LS_Len)]

    fig = plt.figure(figsize=[8.3, 11.7])
    incriment=SubSample*((RunObject.Tslice_LS[1].Time-RunObject.Tslice_LS[0].Time)/60)
    fmtIncriment=f"{incriment:.1f}"
    TitleText= Echem_Exp_Name+'\nOverview of SLD profiles modelled for analysis run '+str(RunNum)+', subsampled at every '+str(incriment)+' minutes of aquisition'
    fig.suptitle(TitleText, fontsize=14, wrap=True, y=0.95)
    for Tseg, Tslice in enumerate(RunObject.Tslice_LS):
        if Tseg%SubSample == 0:
            maxIndex = Tslice.Idx
            maxLogz=Tslice.Outputs[maxIndex].Logz[0]
            y=Tslice.BestSLD[1]
            x=Tslice.zed
            plt.plot(x,y, color=colors[Tseg])
            plt.fill_between(x, Tslice.BestSLD[0], Tslice.BestSLD[2], color=colors[Tseg], alpha = 0.1)
    plt.xlabel(r'Distance / $\AA$', fontsize=16)
    plt.ylabel(r'SLD / $10^{-6} \AA^{-2}$', fontsize=16)
    plt.tick_params(axis='both', labelsize=14)

    TimeLS=[]
    for Tseg, Tslice in enumerate(RunObject.Tslice_LS):
        TimeLS.append(Tslice.Time)
        
    TickLabelTimes=[]
    for t in range(int(max(TimeLS))):
        if t%3600 == 0:
            TickLabelTimes.append(int(t/3600))


    timeTicksIndex=[]
    for target in TickLabelTimes:
        Target=target*60*60 + ChargeStart
        closest_index=min(range(len(TimeLS)), key=lambda i: abs(TimeLS[i] - Target))
        timeTicksIndex.append(closest_index)
    
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(vmin=0, vmax=Tslice_LS_Len))
    cbar = plt.colorbar(sm,ax=fig.axes[0], orientation="vertical")
    cbar.set_ticks(ticks=timeTicksIndex)
    cbar.set_ticklabels(TickLabelTimes)
    cbar.ax.tick_params(labelsize=14)
    cbar.set_label('Time relative to start of applied current / h', fontsize=16)
    sm.set_array([])

    plt.savefig(OutDirName+'/Graphs/'+RunCode+"_Run"+str(RunNum)+"_allSLDs.svg", bbox_inches='tight')
    plt.close(fig)
    del fig

def Make_SLD_Err_map(SLDs):
    SLDmap=np.array(SLDs[0])
    for Count in range(0,len(SLDs)-1):
        for i in range(0,30):
            SLDValues= SLDs[Count]+(((SLDs[Count+1]-SLDs[Count])/30)*i)
            SLDmap=np.vstack((SLDmap,SLDValues))
    SLDmap=np.transpose(SLDmap)
    return(SLDmap)

def Make_ColourMap_Err(RunObject, Echem_Exp_Name):
    zed=RunObject.zed
    OutDirName=RunObject.OutDirName
    RunNum= RunObject.RunNum
    StartTime=RunObject.EchemStart
    ChargeStart=RunObject.ChargeStart
    ChargeStop=RunObject.ChargeStop
    RunCode=RunObject.RunCode
    
    
    TimeData=np.asarray(RunObject.Echem_Object.Time_LS_s[0])-ChargeStart
    TimeLS_map=[]
    SLDs_map=[]
    for i, Tslice in enumerate(RunObject.Tslice_LS):
        TimeLS_map.append(Tslice.Time)
        maxIndex = Tslice.Idx    
        sld_err=np.array(Tslice.BestSLD[2])-np.array(Tslice.BestSLD[0])
        SLDs_map.append(sld_err)

    SLDmap = Make_SLD_Err_map(SLDs_map)
    Xaxis_Time_ColourPlot = np.arange(TimeLS_map[0],TimeLS_map[-1])-ChargeStart-StartTime

    #     contor map params
    max_level = 2
    min_level = 0
    Ticks=list(range(math.ceil(min_level), math.floor(max_level) + 1))
    step_level = 0.001

    timeTicks=[0]
    for a in range(1,100):
        if a*30*60 <= Xaxis_Time_ColourPlot[-1]+750:
            timeTicks.append(a*30*60)
        else:
            break
    timeLabels=[]
    for a in timeTicks:
        timeLabels.append(str(a/(60**2)))

        
    V=RunObject.Echem_Object.Voltage_LS[0]
    
    fig = plt.figure(figsize=[ 11.7,8.3])
    TitleText= Echem_Exp_Name+'\n68.2% Confidence Interval SLD map modelled from analysis run '+str(RunNum)+r' and voltage profile $\it{vs}$ time'
    fig.suptitle(TitleText, fontsize=14, wrap=True, y=0.95)
    AXS0=fig.subplots(2, 2, gridspec_kw={'height_ratios': [1, .4], 'width_ratios': [1,0.01]},sharex=True)

    #     SLD contour plot
    extent =[Xaxis_Time_ColourPlot[0],Xaxis_Time_ColourPlot[-1], zed.min(), zed.max()]
    cp = AXS0[0,0].imshow(SLDmap, cmap ='viridis', vmin = min_level, vmax = max_level,
                     extent =extent,  aspect='auto',
                        interpolation ='nearest', origin ='lower')
    cbar=fig.colorbar(cp, ax=AXS0[0] , ticks=Ticks, orientation='vertical')
    cbar.ax.tick_params(labelsize=14)
    cbar.set_label(r'68.2% Confidence Interval'+'\n'+r'SLD / $10^{-6} \AA^{-2}$', fontsize=16)
    AXS0[0,0].set_ylabel(r'Distnace to Si substrate / $\AA$', fontsize=16)
    AXS0[0,0].set_xlim((Xaxis_Time_ColourPlot[0],Xaxis_Time_ColourPlot[-1]))
    AXS0[0,0].spines['top'].set_visible(False) 
    AXS0[0,0].spines['right'].set_visible(False)
    AXS0[0,0].tick_params(axis='x', length=0)
    AXS0[0,0].tick_params(axis='y', labelsize=14)

    AXS0[0,1].axis('off')
    AXS0[1,1].axis('off')

    #     CPplot
    AXS0[1,0].plot(TimeData,V, color='k')
    AXS0[1,0].axvspan(0, ChargeStop-ChargeStart, color='k', alpha=0.075, lw=0)
    LedgPathes=[Patch(facecolor='k',alpha=0.1, lw=0,
                    label='Current: -2 mA')]
    AXS0[1,0].legend(handles=LedgPathes, loc='lower right', fancybox=False, frameon=False,fontsize=14)
    AXS0[1,0].set_xlim((Xaxis_Time_ColourPlot[0],Xaxis_Time_ColourPlot[-1] +750))
    AXS0[1,0].set_xticks(timeTicks)
    AXS0[1,0].set_xticklabels(labels=timeLabels)
    AXS0[1,0].set_xlabel('Time / h', fontsize=16)  # Adjust the font size of the x-axis label
    AXS0[1,0].set_ylabel(r'$E_{cell}$ / V', fontsize=16)  # Adjust the font size of the y-axis label
    AXS0[1,0].tick_params(axis='both', which='major', labelsize=14)  # Adjust the font size of the tick labels

    
    fig.subplots_adjust(hspace=0.1)
    
    plt.savefig(OutDirName+'/Graphs/'+RunCode+"_Run"+str(RunNum)+"_SLDerrmap.svg", bbox_inches='tight')
    plt.close(fig)
    del fig

def Make_SLD_map(SLDs):
    SLDmap=np.array(SLDs[0])
    for Count in range(0,len(SLDs)-1):
        for i in range(0,30):
            SLDValues= SLDs[Count]+(((SLDs[Count+1]-SLDs[Count])/30)*i)
            SLDmap=np.vstack((SLDmap,SLDValues))
    SLDmap=np.transpose(SLDmap)
    return(SLDmap)

    
def Make_ColourMap(RunObject, Echem_Exp_Name):
    zed=RunObject.zed
    OutDirName=RunObject.OutDirName
    RunNum= RunObject.RunNum
    StartTime=RunObject.EchemStart
    ChargeStart=RunObject.ChargeStart
    ChargeStop=RunObject.ChargeStop
    RunCode=RunObject.RunCode
    
    
    TimeData=np.asarray(RunObject.Echem_Object.Time_LS_s[0])-ChargeStart
    TimeLS_map=[]
    SLDs_map=[]
    for i, Tslice in enumerate(RunObject.Tslice_LS):
        TimeLS_map.append(Tslice.Time)
        maxIndex = Tslice.Idx    
        sld=Tslice.BestSLD[1]
        SLDs_map.append(sld)

    SLDmap = Make_SLD_map(SLDs_map)
    Xaxis_Time_ColourPlot = np.arange(TimeLS_map[0],TimeLS_map[-1])-ChargeStart-StartTime

    #     contor map params
    max_level = 7
    min_level = -.5
    Ticks=list(range(math.ceil(min_level), math.floor(max_level) + 1))
    step_level = 0.001

    timeTicks=[0]
    for a in range(1,100):
        if a*30*60 <= Xaxis_Time_ColourPlot[-1]+750:
            timeTicks.append(a*30*60)
        else:
            break
    timeLabels=[]
    for a in timeTicks:
        timeLabels.append(str(a/(60**2)))

        
    V=RunObject.Echem_Object.Voltage_LS[0]
    
    fig = plt.figure(figsize=[ 11.7,8.3])
    TitleText= Echem_Exp_Name+'\nSLD map modelled from analysis run '+str(RunNum)+r' and cell voltage profile $\it{vs}$ time'
    fig.suptitle(TitleText, fontsize=14, wrap=True, y=0.95)
    AXS0=fig.subplots(2, 2, gridspec_kw={'height_ratios': [1, .4], 'width_ratios': [1, .01]},sharex=True)

    #     SLD contour plot
    extent =[Xaxis_Time_ColourPlot[0],Xaxis_Time_ColourPlot[-1], zed.min(), zed.max()]
    cp = AXS0[0,0].imshow(SLDmap, cmap ='plasma', vmin = min_level, vmax = max_level,
                     extent =extent,  aspect='auto',
                        interpolation ='nearest', origin ='lower')
    cbar=fig.colorbar(cp, ax=AXS0[0] , ticks=Ticks, orientation='vertical')
    cbar.ax.tick_params(labelsize=14)
    cbar.set_label(r'SLD / $10^{-6} \AA^{-2}$', fontsize=16)
    AXS0[0,0].set_ylabel(r'Distnace to Si substrate / $\AA$', fontsize=16)
    AXS0[0,0].set_xlim((Xaxis_Time_ColourPlot[0],Xaxis_Time_ColourPlot[-1]))
    AXS0[0,0].spines['top'].set_visible(False) 
    AXS0[0,0].spines['right'].set_visible(False)
    AXS0[0,0].tick_params(axis='x', length=0)
    AXS0[0,0].tick_params(axis='y', labelsize=14)
    
    AXS0[0,1].axis('off')
    AXS0[1,1].axis('off')

    #     CPplot
    AXS0[1,0].plot(TimeData,V, color='k')
    AXS0[1,0].axvspan(0, ChargeStop-ChargeStart, color='k', alpha=0.075, lw=0)
    LedgPathes=[Patch(facecolor='k',alpha=0.1, lw=0,
                    label='Current: -2 mA')]
    AXS0[1,0].legend(handles=LedgPathes, loc='lower right', fancybox=False, frameon=False,fontsize=14)
    AXS0[1,0].set_xlim((Xaxis_Time_ColourPlot[0],Xaxis_Time_ColourPlot[-1] +750))
    AXS0[1,0].set_xticks(timeTicks)
    AXS0[1,0].set_xticklabels(labels=timeLabels)
    AXS0[1,0].set_xlabel('Time / h', fontsize=16)  # Adjust the font size of the x-axis label
    AXS0[1,0].set_ylabel(r'$E_{cell}$ / V', fontsize=16)  # Adjust the font size of the y-axis label
    AXS0[1,0].tick_params(axis='both', which='major', labelsize=14)  # Adjust the font size of the tick labels
    AXS0[1,0].sharex(AXS0[0,0])
    fig.subplots_adjust(hspace=0.1)
    plt.savefig(OutDirName+'/Graphs/'+RunCode+"_Run"+str(RunNum)+"_SLD_map.svg")
    plt.close(fig)
    del fig
 
def TsliceDataPlots_PNG(RunObject, Echem_Exp_Name, Prime_SLD_fit, dpi):
    zed=RunObject.zed
    OutDirName=RunObject.OutDirName
    RunNum= RunObject.RunNum
    StartTime=RunObject.EchemStart
    ChargeStart=RunObject.ChargeStart
    ChargeStop=RunObject.ChargeStop
    RunCode=RunObject.RunCode
    zed=RunObject.zed
    
#     Colour list
    Tslice_LS_Len=len(RunObject.Tslice_LS)
    layerLen=len(RunObject.Tslice_LS[0].ObjectiveT)
    cmap = mpl.colormaps["YlGnBu"]
    cmap = truncate_colormap(cmap,minval=0.25, maxval=Tslice_LS_Len/Tslice_LS_Len, n=-1)
    colors = [cmap(i / (Tslice_LS_Len - 1)) for i in range(Tslice_LS_Len)]

    # secondary colour list 
    cmap2 = mpl.colormaps["autumn"]
    cmap2 = truncate_colormap(cmap2,minval=0.25, maxval=Tslice_LS_Len/layerLen, n=-1)
    colors2=[cmap2(i / (Tslice_LS_Len - 1)) for i in range(Tslice_LS_Len)]

    T= RunObject.Echem_Object.Time_LS_h[0]
    V= RunObject.Echem_Object.Voltage_LS[0]
    ReCycleLS= RunObject.Echem_Object.Nyquist_ReCycleLS[0]
    ImCycleLS= RunObject.Echem_Object.Nyquist_ImCycleLS[0]
    NyquistTime_LS =  RunObject.Echem_Object.NyquistTime_LS[0]
    # Plot each tslice output individually 
    # Time slice plot
    for Tseg, Tslice in enumerate(RunObject.Tslice_LS):
        if Tseg==100:
            # evidence list and chisqe list
            LogzLS=[]
            for RES in Tslice.Res:
                LogzLS.append(RES['logz'][-1])
            maxIndex = Tslice.Idx
            maxLogz=Tslice.Outputs[maxIndex].Logz[0]
            maxLogzerr=Tslice.Outputs[maxIndex].Logz[1]
            ChiLS=[]
            for Output in Tslice.Outputs:
                Chi=Output.ModeList[0].Chi.Median_CI_err
                ChiLS.append(Chi)

            #     arange figure
            fig = plt.figure(figsize=[ 11.7,8.3])  
            TitleText= Echem_Exp_Name+' Overview of analysis from run '+str(RunNum)+' for data collected at ' + str(round((Tslice.Time-ChargeStart-StartTime)/60)) +' minutes from the start of the current applied'
            fig.suptitle(TitleText, fontsize=16, wrap=True, y=0.975)
            gs = gridspec.GridSpec(2, 2, width_ratios=[1.5, 1.], height_ratios=[1., .4], hspace=0.3, wspace=0.2)

            axs0_subplots = gs[0,0].subgridspec(layerLen, 1) 
            axs0_subplots_axs = [fig.add_subplot(axs0_subplots[i, 0]) for i in range(layerLen)]
            axs1 = fig.add_subplot(gs[0, 1])
            axs2 = fig.add_subplot(gs[1, 0])
            for cycle_num, time_List in enumerate(NyquistTime_LS):
                if min(time_List)-ChargeStart < RunObject.Tslice_LS[Tseg].Time-ChargeStart-StartTime < max(time_List)-ChargeStart:
                    Nq_Cycle = cycle_num
                    if max(ImCycleLS[Nq_Cycle])>50:  
                        axs3_subplots = gs[1, 1].subgridspec(1, 3, width_ratios=[1, 0.01, 1])  # Create a sub-gridspec for horizontal stacking
                        axs3_subplots_axs = [fig.add_subplot(axs3_subplots[0, i]) for i in range(3)]
                    else:
                        axs3 = fig.add_subplot(gs[1, 1])
            plt.subplots_adjust(hspace=0)

            #     CPplot
            axs2.plot(T-ChargeStart/60**2,V, color='k')
            axs2.set_xlabel('Time / h', fontsize= 14)
            axs2.set_ylabel('$E_{cell}$ / V', fontsize = 14)
            axs2.tick_params(axis='both', labelsize=12)
            axs2.set_title('Voltage Profile', fontsize=14)
            axs2.axvspan(0, (ChargeStop-ChargeStart)/60**2, color='k', alpha=0.1, lw=0)
            axs2.axvline(x=(Tslice.Time-ChargeStart-StartTime)/60**2, color=colors[Tseg], alpha=0.9, lw=1)
            LedgPathes=[Patch(facecolor='k',alpha=0.1, lw=0,
                            label='Current: -2 mA'),
                            Patch(facecolor=colors[Tseg], alpha=0.9, lw=0,
                            label='Time Segment')]
            axs2.legend(handles=LedgPathes, loc='lower right', fancybox=False, frameon=False,fontsize=10)
            axs2.set_xlim((T[0]-((StartTime+ChargeStart)/60**2),T[-1]))

            #     NyquistPlot
            for cycle_num, time_List in enumerate(NyquistTime_LS):
                if min(time_List)-ChargeStart-StartTime < RunObject.Tslice_LS[Tseg].Time-ChargeStart < max(time_List)-ChargeStart-StartTime:
                    Nq_Cycle = cycle_num
                    if max(ImCycleLS[Nq_Cycle])>20:  
                        axs3_subplots_axs[0].plot(ReCycleLS[Nq_Cycle], ImCycleLS[Nq_Cycle], color = 'k')
                        if Nq_Cycle!=0:
                            axs3_subplots_axs[0].plot(ReCycleLS[Nq_Cycle-1], ImCycleLS[Nq_Cycle-1], color = 'grey')
                        axs3_subplots_axs[0].set_xlabel(r'Re / $\Omega$', fontsize= 14)
                        axs3_subplots_axs[0].set_ylabel(r'-Im / $\Omega$', fontsize = 14)
                        axs3_subplots_axs[0].tick_params(axis='both', labelsize=12)
                        axs3_subplots_axs[0].set_aspect(aspect='equal')
                        axs3_subplots_axs[0].set_ylim((0,30))
                        axs3_subplots_axs[0].set_xlim((0,30))
                    #     Cropped View
                        axs3_subplots_axs[2].plot(ReCycleLS[Nq_Cycle], ImCycleLS[Nq_Cycle], color = 'k')
                        if  Nq_Cycle!=0:
                            axs3_subplots_axs[2].plot(ReCycleLS[Nq_Cycle-1], ImCycleLS[Nq_Cycle-1], color = 'grey')
                        axs3_subplots_axs[2].set_xlabel(r'Re / $\Omega$', fontsize= 14)
                        axs3_subplots_axs[2].set_aspect(aspect='equal')
                        axs3_subplots_axs[1].set_visible(False)
                        axs3_subplots_axs[0].set_title('Nyquist Plot', fontsize=14)
                    else:
                        axs3.plot(ReCycleLS[Nq_Cycle], ImCycleLS[Nq_Cycle], color = 'k')
                        if  Nq_Cycle!=0:
                            axs3.plot(ReCycleLS[Nq_Cycle-1], ImCycleLS[Nq_Cycle-1], color = 'grey')
                        axs3.set_xlabel(r'Re / $\Omega$', fontsize= 14)
                        axs3.set_ylabel(r'-Im / $\Omega$', fontsize = 14)
                        axs3.tick_params(axis='both', labelsize=12)
                        axs3.set_title('Nyquist Plot', fontsize=14)
                        axs3.set_aspect(aspect='equal')
                        axs3.set_ylim((0,15))
                        axs3.set_xlim((0,30))

            #     SLDplot
            if Tslice.Time == 0:
                y=Prime_SLD_fit[1]
            else:
                y=RunObject.Tslice_LS[Tseg-1].Outputs[maxIndex].OverallAnalysis.SLD.Median
            x=zed
            axs1.plot(x,y, color='gray', label='Previous SLD Proflie')
            for layers, out in enumerate(Tslice.Outputs):
                y=out.OverallAnalysis.SLD.Median
                x=zed
                if layers != maxIndex:
                    axs1.plot(x,y, color=colors2[layers], alpha=0.5)
                    axs1.fill_between(x, out.OverallAnalysis.SLD.LowerCI,out.OverallAnalysis.SLD.UpperCI, color=colors2[layers], alpha = 0.2)
            y = Tslice.Outputs[maxIndex].OverallAnalysis.SLD.Median
            axs1.plot(x,y, color=colors[Tseg], linewidth=2)
            axs1.plot(x,Tslice.Outputs[maxIndex].OverallAnalysis.SLD.LowerCI, color=colors[Tseg], linewidth=1)
            axs1.plot(x,Tslice.Outputs[maxIndex].OverallAnalysis.SLD.UpperCI, color=colors[Tseg], linewidth=1)
            axs1.fill_between(x, Tslice.Outputs[maxIndex].OverallAnalysis.SLD.LowerCI, Tslice.Outputs[maxIndex].OverallAnalysis.SLD.UpperCI, color=colors[Tseg], alpha = 0.5)
            axs1.set_xlabel(r'Distance / $\AA$', fontsize= 14)
            axs1.set_ylabel(r'SLD / $10^{-6} \AA^{-2}$', fontsize = 14)
            axs1.tick_params(axis='both', labelsize=12)

            axs1.set_title('SLD Profiles', fontsize=14)
            axs1.legend(fancybox=False, labelcolor='k', frameon=False, markerscale=0, fontsize=10)
            axs1.set_ylim((0.25,6.9))

            #  RefPlot
            obj=Tslice.ObjectiveT[0]
            x=obj.data.x
            model=obj.model(obj.data.x, x_err=obj.data.x_err)
            dataY, dataY_err, model = obj._data_transform(model)
            for layers, obj in enumerate(Tslice.ObjectiveT):
                axs0_subplots_axs[layers].tick_params(labelsize=12)
                if layers ==0:
                    axs0_subplots_axs[layers].errorbar(x, dataY, yerr=dataY_err, color='k', linestyle='', barsabove=True, marker = 'o', markersize = 2, label="Data" )
                else:
                    axs0_subplots_axs[layers].errorbar(x, dataY, yerr=dataY_err, color='k', linestyle='', barsabove=True, marker = 'o', markersize = 2 )
                if layers != maxIndex:
                    axs0_subplots_axs[layers].plot(x, Tslice.Outputs[layers].OverallAnalysis.Ref.Median, label = 'Model: '+str(layers+1), color=colors2[layers], alpha=0.5)
                    axs0_subplots_axs[layers].fill_between(x, Tslice.Outputs[layers].OverallAnalysis.Ref.LowerCI, Tslice.Outputs[layers].OverallAnalysis.Ref.UpperCI, color=colors2[layers], alpha = 0.2)
                else:
                    axs0_subplots_axs[layers].plot(x, Tslice.Outputs[layers].OverallAnalysis.Ref.Median, label = 'Model: '+str(layers+1), color=colors[Tseg])
                    axs0_subplots_axs[layers].fill_between(x, Tslice.Outputs[layers].OverallAnalysis.Ref.LowerCI, Tslice.Outputs[layers].OverallAnalysis.Ref.UpperCI, color=colors[Tseg], alpha = 0.3)
                if layers==0:
                    handles, Labels = axs0_subplots_axs[layers].get_legend_handles_labels()
                    if layers != maxIndex:
                        Handles=[mpl.lines.Line2D([], [], color=colors2[layers], alpha=0.5),mpl.lines.Line2D([], [], color='k', marker='o',markerfacecolor='k',linestyle='', markersize=2)]
                    else:
                        Handles=[mpl.lines.Line2D([], [], color=colors[Tseg]),mpl.lines.Line2D([], [], color='k', marker='o', markersize=2,linestyle='', markerfacecolor='k')]
                    axs0_subplots_axs[layers].legend(handles=Handles,labels=Labels,fancybox=False, labelcolor='k', frameon=False, markerscale=1, fontsize=10)
                else:
                    axs0_subplots_axs[layers].legend(fancybox=False, labelcolor='k', frameon=False, markerscale=0, fontsize=10)
                if layers==2:
                    axs0_subplots_axs[layers].set_ylabel('log(R)', fontsize = 14)
                if layers!= len(Tslice.ObjectiveT)-1:
                    axs0_subplots_axs[layers].set_xticklabels([])
                    axs0_subplots_axs[layers].set_xticks([])
                if layers != maxIndex:
                    chiSqr='\u03C7$^2$: '+str(int(ChiLS[layers]))+', Log Evidence: '+str(int(Tslice.Outputs[layers].Logz[0]))+' \u00B1 '+ f"{Tslice.Outputs[layers].Logz[1]:.2f}"
                    axs0_subplots_axs[layers].text(0.02, 0.05,chiSqr,transform=axs0_subplots_axs[layers].transAxes, fontsize=8)
                else:
                    chiSqr='\u03C7$^2$: '+str(int(ChiLS[layers]))+', Log Evidence: '+str(int(Tslice.Outputs[layers].Logz[0]))+' \u00B1 '+ f"{Tslice.Outputs[layers].Logz[1]:.2f}"+', Selected Model'
                    axs0_subplots_axs[layers].text(0.02, 0.05,chiSqr,transform=axs0_subplots_axs[layers].transAxes, fontweight='bold', fontsize=8, color=colors[Tseg])
            axs0_subplots_axs[0].set_title('Reflectivity Curves', fontsize=14)
            axs0_subplots_axs[-1].set_xlabel(r'Q / $\AA$$^-$$^1$', fontsize= 14)
            axs0_subplots_axs[-1].tick_params(axis='both', labelsize=12)
            KineticDir=OutDirName+'/Graphs/Slices/'
            if not os.path.exists(KineticDir):
                os.makedirs(KineticDir)
            plt.savefig(KineticDir+RunCode+"_Run"+str(RunNum)+"_TimeSeg_"+str(Tseg)+r".png",dpi=dpi)

            plt.close(fig)
            del fig

def TsliceDataPlots_MP4(OutDirName, RunObject):
    KineticDir=OutDirName+'/Graphs/Slices/'
    RunNum= RunObject.RunNum
    RunCode=RunObject.RunCode
    pngFiles = [join(KineticDir, f) for f in listdir(KineticDir) if isfile(join(KineticDir, f))]
    
    pattern =r"(?<=TimeSeg_)\d{1,4}" 
    def get_number(filename):
      match = re.search(pattern, filename)
      return int(match.group()) if match else 0 
    
    OrderedpngFiles = sorted(pngFiles, key=get_number)  
    
    fps = 1
    width = 2323  # Assuming all PNGs have the same width
    height = 1577  # Assuming all PNGs have the same height
    outFile=OutDirName+'/Graphs/'+RunCode+"_Run"+str(RunNum)+"_Kinetic_Slices.mp4"
    # Create video writer
    fourcc = cv2.VideoWriter_fourcc(*'mp4v')  # Define video codec (e.g., MP4)
    video = cv2.VideoWriter(outFile, fourcc, fps, (width, height))
    
    # Load PNGs and add them to the video
    for filename in OrderedpngFiles:
        img = cv2.imread(filename)
        video.write(img)
    
    # Release video writer
    video.release()

def All_Parameters_Plt(RunObject, Echem_Exp_Name):
    TrunLS= RunObject.Tslice_LS
    OutDirName=RunObject.OutDirName
    StartTime=RunObject.EchemStart
    ChargeStart=RunObject.ChargeStart
    ChargeStop=RunObject.ChargeStop
    RunCode=RunObject.RunCode
    RunNum=RunObject.RunNum
    zed=RunObject.zed


    for layer in range(0,4):
        parNAMES=RunObject.Tslice_LS[0].Outputs[layer].OverallAnalysis.Par.Names
        for idx, Parameter in enumerate(parNAMES):
            fig = plt.figure(figsize=[16.5, 9])
            TitleText= Echem_Exp_Name+' '+ Parameter +' values across analysis run '+str(RunNum)+' in model '+str(layer+1)
            fig.suptitle(TitleText, fontsize=16, wrap=True, y=0.95)
            Good_vals,Bad_vals=[],[]
            Good_lowCIs, Bad_lowCIs=[],[]
            Good_hiCIs, Bad_hiCIs=[],[]
            Good_TimeLS, Bad_TimeLS=[],[]
            for Tseg, Tslice in enumerate(RunObject.Tslice_LS):
                if Tslice.Outputs[layer].Noise.Present and Tslice.Outputs[layer].NumberOfModes in [0, 1]:
                    PARobj=Tslice.Outputs[layer].OverallAnalysis.Par
                else: 
                    PARobj=Tslice.Outputs[layer].ModeList[0].Par    

                if layer == Tslice.Idx:
                    Good_vals.append(float(PARobj.Median[idx]))
                    Good_lowCIs.append(abs(float(PARobj.LowerCI[idx])-float(PARobj.Median[idx])))
                    Good_hiCIs.append(abs(float(PARobj.UpperCI[idx])-float(PARobj.Median[idx])))
                    Good_TimeLS.append((Tslice.Time-ChargeStart-StartTime)/60**2)
                else:
                    Bad_vals.append(float(PARobj.Median[idx]))
                    Bad_lowCIs.append(abs(float(PARobj.LowerCI[idx])-float(PARobj.Median[idx])))
                    Bad_hiCIs.append(abs(float(PARobj.UpperCI[idx])-float(PARobj.Median[idx])))
                    Bad_TimeLS.append((Tslice.Time-ChargeStart-StartTime)/60**2)
            plt.xlabel(r'Time Since Start of Current Application / h', fontsize=16)
            if 'thick' in Parameter:
                plt.ylabel(r'Thickness / $\AA$', fontsize=16)
            elif 'rough' in Parameter:
                plt.ylabel(r'Root Mean Squared Roughness / $\AA$', fontsize=16)
            elif 'sld' in Parameter:
                plt.ylabel(r'SLD / $10^{-6} \AA^{-2}$', fontsize=16)
            plt.tick_params(axis='both', labelsize=14)
            if len(Good_vals)==0:
                plt.errorbar(Bad_TimeLS, Bad_vals, yerr=(Bad_lowCIs, Bad_hiCIs), linestyle='',c='k', barsabove=True, marker = 'o', markersize = 3)
            elif len(Bad_vals)==0:
                plt.errorbar(Good_TimeLS, Good_vals, yerr=(Good_lowCIs, Good_hiCIs), linestyle='',c='y', barsabove=True, marker = 'o', markersize = 3)
            else:
                plt.errorbar(Good_TimeLS, Good_vals, yerr=(Good_lowCIs, Good_hiCIs), linestyle='',c='y', barsabove=True, marker = 'o', markersize = 3)
                plt.errorbar(Bad_TimeLS, Bad_vals, yerr=(Bad_lowCIs, Bad_hiCIs), linestyle='',c='k', barsabove=True, marker = 'o', markersize = 3)
            x_tick_labels=[]
            x_tick_positions=[]
            for t in range(int(max([max(Bad_TimeLS),max(Good_TimeLS)]))):
                x_tick_labels.append(t)
                x_tick_positions.append(t)


            plt.xticks(x_tick_positions, x_tick_labels)
            plt.axvspan(0, (ChargeStop-ChargeStart)/60**2, color='k', alpha=0.1, lw=0)
            LedgPathes=[Patch(facecolor='k',alpha=0.1, lw=0,
                label='Current: -2 mA'),
                Patch(facecolor='k', alpha=1, lw=0,
                label='Unselected value'),
                Patch(facecolor='y', alpha=1, lw=0,
                label='Selected value')]
            plt.legend(handles=LedgPathes, loc='upper left', fontsize=10, frameon=True, facecolor='grey', framealpha=0.5, edgecolor='none')
            OutDir=OutDirName+'/Graphs/Parameters/'
            if not os.path.exists(OutDir):
                os.makedirs(OutDir)
            plt.savefig(OutDir+RunCode+"_Run"+str(RunNum)+"_Model"+str(layer+1)+"_Par"+Parameter+".svg")
            plt.close(fig)
            del fig

def Selected_Parameters_Plt(RunObject, Echem_Exp_Name):
    TrunLS= RunObject.Tslice_LS
    OutDirName=RunObject.OutDirName
    StartTime=RunObject.EchemStart
    ChargeStart=RunObject.ChargeStart
    ChargeStop=RunObject.ChargeStop
    RunCode=RunObject.RunCode
    RunNum=RunObject.RunNum
    zed=RunObject.zed
    x_tick_labels=[]
    x_tick_positions=[]
    maxTimeFloat=(RunObject.Tslice_LS[-1].Time-ChargeStart-StartTime)/60**2
    for t in range(int(maxTimeFloat)+1):
        x_tick_labels.append(t)
        x_tick_positions.append(t)
    Parameters_List = RunObject.Tslice_LS[0].Outputs[3].OverallAnalysis.Par.Names
    Good_vals, Good_lowCIs, Good_hiCIs, Good_TimeLS=[],[],[],[]
    for Parameter in Parameters_List:
        Good_vals.append([])
        Good_lowCIs.append([])
        Good_hiCIs.append([])
        Good_TimeLS.append([])    
    for Tslice in RunObject.Tslice_LS:
        BestIdx=Tslice.Idx
        TempParsLS=Tslice.Outputs[BestIdx].OverallAnalysis.Par.Names
        if Tslice.Outputs[BestIdx].Noise.Present and Tslice.Outputs[BestIdx].NumberOfModes in [0, 1]:
            PARobj=Tslice.Outputs[BestIdx].OverallAnalysis.Par
        else: 
            PARobj=Tslice.Outputs[BestIdx].ModeList[0].Par    
        for idx in range(0,len(TempParsLS)):
            if idx == len(TempParsLS)-1:
                Good_vals[len(Parameters_List)-1].append(float(PARobj.Median[idx]))
                Good_lowCIs[len(Parameters_List)-1].append(abs(float(PARobj.LowerCI[idx])-float(PARobj.Median[idx])))
                Good_hiCIs[len(Parameters_List)-1].append(abs(float(PARobj.UpperCI[idx])-float(PARobj.Median[idx])))
                Good_TimeLS[len(Parameters_List)-1].append((Tslice.Time-ChargeStart-StartTime)/60**2)    
            else:
                Good_vals[idx].append(float(PARobj.Median[idx]))
                Good_lowCIs[idx].append(abs(float(PARobj.LowerCI[idx])-float(PARobj.Median[idx])))
                Good_hiCIs[idx].append(abs(float(PARobj.UpperCI[idx])-float(PARobj.Median[idx])))
                Good_TimeLS[idx].append((Tslice.Time-ChargeStart-StartTime)/60**2)       
    for idx, Parameter in enumerate(Parameters_List):
        if len(Good_vals[idx])!= 0:
            fig = plt.figure(figsize=[16.5, 9])
            TitleText= Echem_Exp_Name+' selected '+ Parameter +' values across analysis run '+str(RunNum)
            fig.suptitle(TitleText, fontsize=16, wrap=True, y=0.95)
            plt.xlabel(r'Time Since Start of Current Application / h', fontsize=16)
            if 'thick' in Parameter:
                plt.ylabel(r'Thickness / $\AA$', fontsize=16)
            elif 'rough' in Parameter:
                plt.ylabel(r'Root Mean Squared Roughness / $\AA$', fontsize=16)
            elif 'sld' in Parameter:
                plt.ylabel(r'SLD / $10^{-6} \AA^{-2}$', fontsize=16)
            plt.tick_params(axis='both', labelsize=14)
            plt.errorbar(Good_TimeLS[idx], Good_vals[idx], yerr=(Good_lowCIs[idx], Good_hiCIs[idx]), linestyle='',c='y', barsabove=True, marker = 'o', markersize = 3)
            plt.xticks(x_tick_positions, x_tick_labels)
            plt.axvspan(0, (ChargeStop-ChargeStart)/60**2, color='k', alpha=0.1, lw=0)
            LedgPathes=[Patch(facecolor='k',alpha=0.1, lw=0,
                label='Current: -2 mA'),
                Patch(facecolor='y', alpha=1, lw=0,
                label='Selected value')]
            plt.legend(handles=LedgPathes, loc='upper left', fontsize=10, frameon=True, facecolor='grey', framealpha=0.5, edgecolor='none')
            OutDir=OutDirName+'/Graphs/Parameters/'
            if not os.path.exists(OutDir):
                os.makedirs(OutDir)
            plt.savefig(OutDir+RunCode+"_Run"+str(RunNum)+"_BestValues_"+Parameter+".svg")
            plt.close(fig)
            del fig

def Selected_Models_Plt(RunObject, Echem_Exp_Name):
    TrunLS= RunObject.Tslice_LS
    OutDirName=RunObject.OutDirName
    StartTime=RunObject.EchemStart
    ChargeStart=RunObject.ChargeStart
    ChargeStop=RunObject.ChargeStop
    RunCode=RunObject.RunCode
    RunNum=RunObject.RunNum
    zed=RunObject.zed
    x_tick_labels=[]
    x_tick_positions=[]
    maxTimeFloat=(RunObject.Tslice_LS[-1].Time-ChargeStart-StartTime)/60**2
    for t in range(int(maxTimeFloat)+1):
        x_tick_labels.append(t)
        x_tick_positions.append(t)

    SelectedModelLS, TimeLS=[],[]
    for Tslice in RunObject.Tslice_LS:
        SelectedModelLS.append(Tslice.Idx+1)
        TimeLS.append((Tslice.Time-ChargeStart-StartTime)/60**2)        
    fig = plt.figure(figsize=[16.5, 9])
    TitleText= Echem_Exp_Name+' selected model across analysis run '+str(RunNum)
    fig.suptitle(TitleText, fontsize=16, wrap=True, y=0.95)
    plt.xlabel(r'Time Since Start of Current Application / h', fontsize=16)
    plt.ylabel(r'Selected Model Number', fontsize=16)
    plt.tick_params(axis='both', labelsize=14)
    plt.scatter(TimeLS, SelectedModelLS, linestyle='',c='y', marker = 'o', s = 4)
    plt.xticks(x_tick_positions, x_tick_labels)
    y_tick_labels=[1,2,3,4]
    y_tick_positions=[1,2,3,4]
    plt.yticks(y_tick_positions, y_tick_labels)
    plt.axvspan(0, (ChargeStop-ChargeStart)/60**2, color='k', alpha=0.1, lw=0)
    LedgPathes=[Patch(facecolor='k',alpha=0.1, lw=0,
        label='Current: -2 mA')]
    plt.legend(handles=LedgPathes, loc='upper left', fontsize=10, frameon=True, facecolor='grey', framealpha=0.5, edgecolor='none')
    OutDir=OutDirName+'/Graphs/Parameters/'
    if not os.path.exists(OutDir):
        os.makedirs(OutDir)
    plt.savefig(OutDir+RunCode+"_Run"+str(RunNum)+"_BestModelNumber.svg")
    plt.close(fig)
    del fig

def Clustered_Output_Corner_Plot_PNG(OUTPUT, Tseg, Model_Index, dpi, Return_Graphs, OutDirName):
    Sorted_Cluster_Labels=[i.ModeLabel for i in OUTPUT.ModeList]
    SmoothFactor=0.02
    color_map = {'Mode 1': 'mediumblue', 'Mode 2': 'blueviolet', 'Mode 3': 'violet', 'Mode 4': 'deeppink', 'Mode 5': 'lightpink', 'Noise': 'k'} 
    color_list=[color_map[val] for val in Sorted_Cluster_Labels][::-1]
    ALPHA=0.005
    # Extract all weighted samples.
    samples=OUTPUT.WeigthedSampleArray.T
    
    # Determine plotting bounds.
    span=[]
    for parmeterValues in samples:
        span.append((np.min(parmeterValues), np.max(parmeterValues)))
    # Slice samples based on provided `dims`.
    ndim, nsamps = samples.shape

    # get quantiles for best modes
    if OUTPUT.Noise.Present and OUTPUT.NumberOfModes in [0, 1]:
        ParameterQuantileValues = np.array([OUTPUT.OverallAnalysis.Par.LowerCI, OUTPUT.OverallAnalysis.Par.Median, OUTPUT.OverallAnalysis.Par.UpperCI]).T.astype(float)
        MODE=OUTPUT.OverallAnalysis
    else: 
        ParameterQuantileValues = np.array([OUTPUT.ModeList[0].Par.LowerCI, OUTPUT.ModeList[0].Par.Median, OUTPUT.ModeList[0].Par.UpperCI]).T.astype(float)
        MODE=OUTPUT.ModeList[0]
    # Set labels
    Parameters_List = OUTPUT.OverallAnalysis.Par.Names
    Parameter_Labels=[]
    for Parameter in Parameters_List:
        if 'shared' in Parameter:
            Parameter_Labels.append(r'Surface RMS Roughness / $\AA$')
        elif 'rough' in Parameter:
            Parameter_Labels.append(Parameter.split()[0]+r' RMS Roughness / $\AA$')
        elif 'thick' in Parameter:
            Parameter_Labels.append(Parameter.split()[0]+r' Thickness / $\AA$')
        elif 'sld' in Parameter:
            Parameter_Labels.append(Parameter.split()[0]+r' SLD / $10^{-6} \AA^{-2}$')
    labels = Parameter_Labels
    # Smoothing for density plots
    smooth = [SmoothFactor for i in range(ndim)]
    
    # Setup axis layout (from `corner.py`).
    factor = 2.0  # size of side of one panel
    lbdim = 0.5 * factor  # size of left/bottom margin
    # trdim = 0.5*factor # size of top/right margin
    trdim = 0.5*factor + 0.05 * factor * (ndim-5)  # size of top/right margin
    whspace = 0.05  # size of width/height margin
    plotdim = factor * ndim + factor * (ndim - 1.) * whspace  # plot size
    dim = lbdim + plotdim + trdim  # total size
    
    # Initialize figure.
    fig, axes = _make_subplots(ndim, ndim, dim, dim)
    
    # Format figure.
    lb = lbdim / dim
    tr = (lbdim + plotdim) / dim
    fig.subplots_adjust(left=lb,
                        bottom=lb,
                        right=tr,
                        top=tr,
                        wspace=whspace,
                        hspace=whspace)
    
    Basefontsize=10
    scale_fontsize=Basefontsize*(plotdim/8)
    # Plotting.
    for i in range(ndim):
        ax = axes[i, i]
    
        # Plot the 1-D marginalized posteriors.
    
        # Setup axes
        ax.set_xlim(span[i])
        ax.xaxis.set_major_locator(MaxNLocator(5, prune="lower"))
        ax.yaxis.set_major_locator(NullLocator())
        # Label axes.
        sf = ScalarFormatter(useMathText=False)
        ax.xaxis.set_major_formatter(sf)
        if i < ndim - 1:
           ax.set_xticklabels([])
        else:
            rotate_ticks(ax, 'x')
            ax.set_xlabel(labels[i])
            # ax.set_xlabel(labels[i], **label_kwargs)
            ax.xaxis.set_label_coords(0.5, -0.3)
        # Generate distribution.
        sx = smooth[i]
        # Oversample the data relative to the
        # smoothing filter by a factor of 10, then use a Gaussian
        # filter to smooth the results.
        bins = int(round(10. / sx))
        for idx, mode in enumerate(reversed(Sorted_Cluster_Labels)):
            x=OUTPUT.ModeList[-(idx+1)].SampleArray.T[i]
            n, b = np.histogram(x,
                                bins=bins,
                                range=np.sort(span[i]))
            n = norm_kde(n, 10.)
            b0 = 0.5 * (b[1:] + b[:-1])
            n, b, _ = ax.hist(b0,
                              bins=b,
                              weights=n,
                              range=np.sort(span[i]),
                              color=color_list[idx],
                              alpha=0.25
                             )
            # Plot best mode quantiles.
            if idx == len(Sorted_Cluster_Labels)-1:
                ax.set_ylim([0., max(n) * 1.05])
                # Plot quantiles.
                qs = ParameterQuantileValues[i]
                for q in qs:
                    ax.axvline(q, lw=2, ls="dashed", color=color_list[idx])
                # Set titles.
                ql, qm, qh = qs
                q_minus, q_plus = qm - ql, qh - qm
                fmt = "{{0:{0}}}".format('.2f').format
                title = r"${{{0}}}_{{-{1}}}^{{+{2}}}$"
                title = title.format(fmt(qm), fmt(q_minus), fmt(q_plus))
                title = "{0}\n{1}".format(labels[i], title)
                ax.set_title(title, fontsize=Basefontsize)

        for j in range(ndim):
            if ndim == 1:
                ax = axes
            else:
                ax = axes[i, j]
    
            # Plot the 2-D marginalized posteriors.
    
            # Setup axes.
            if j > i:
                ax.set_frame_on(False)
                ax.set_xticks([])
                ax.set_yticks([])
                continue
            elif j == i:
                continue
    
            ax.xaxis.set_major_locator(
                MaxNLocator(5, prune="lower"))
            ax.yaxis.set_major_locator(
                MaxNLocator(5, prune="lower"))
            # Label axes.
            sf = ScalarFormatter(useMathText=False)
            ax.xaxis.set_major_formatter(sf)
            ax.yaxis.set_major_formatter(sf)
            if i < ndim - 1:
                ax.set_xticklabels([])
            else:
                rotate_ticks(ax, 'x')
                ax.set_xlabel(labels[j])
                # ax.set_xlabel(labels[j], **label_kwargs)
                ax.xaxis.set_label_coords(0.5, -0.3)
            if j > 0:
                ax.set_yticklabels([])
            else:
                rotate_ticks(ax, 'y')
                ax.set_ylabel(labels[i])
                # ax.set_ylabel(labels[i], **label_kwargs)
                ax.yaxis.set_label_coords(-0.3, 0.5)
            for idx, mode in enumerate(reversed(Sorted_Cluster_Labels)):
                x=OUTPUT.ModeList[-(idx+1)].SampleArray.T[j]
                y=OUTPUT.ModeList[-(idx+1)].SampleArray.T[i]
                ax.scatter(x, y, s=1, color=color_list[idx], alpha=.05)
            SPAN=[span[j], span[i]]
            ax.set_xlim(SPAN[0])
            ax.set_ylim(SPAN[1])
    
    # add mode lable ledgend:
    MODE_LABELS=[]
    for idx, mode in enumerate(Sorted_Cluster_Labels):
        MODE_LABELS.append(mode+" - Posterior Fraction: "+ f"{(len(OUTPUT.ModeList[idx].SampleArray.T[0])/nsamps):.{2}f}")
    legend_handles = [plt.Line2D([], [], color=color_list[::-1][i], label=label) for i, label in enumerate(MODE_LABELS)]
    fig.legend(handles=legend_handles, loc='center right', fontsize=scale_fontsize*.8, title = "Modes", title_fontsize =scale_fontsize, frameon = False, labelspacing=2)
    titleText="Corner plot depicting posterior distribution of time segment "+str(Tseg)+", model "+str(Model_Index+1)+", after post analysis clustering."
    fig.suptitle(titleText, wrap=True, fontsize=scale_fontsize*.8)

    if Return_Graphs == 'Show':
        plt.show()
    elif Return_Graphs == 'Save':
        OutDir=OutDirName+'/Graphs/Corner_Plt_Model'+str(Model_Index+1)+'/'
        if not os.path.exists(OutDir):
            os.makedirs(OutDir)
        plt.savefig(OutDir+"Corner_TimeSeg_"+str(Tseg)+'_Model'+str(Model_Index+1)+".png", dpi=dpi)
    plt.close(fig)
    del fig

def Clustered_Output_Reduced_Dimension_Corner_Plot_PNG(OUTPUT, Tseg, Model_Index, dpi, Return_Graphs, OutDirName):
    Sorted_Cluster_Labels=[i.ModeLabel for i in OUTPUT.ModeList]
    SmoothFactor=0.02
    color_map = {'Mode 1': 'mediumblue', 'Mode 2': 'blueviolet', 'Mode 3': 'violet', 'Mode 4': 'deeppink', 'Mode 5': 'lightpink', 'Noise': 'k'} 
    color_list=[color_map[val] for val in Sorted_Cluster_Labels][::-1]
    ALPHA=0.005
    # Extract all weighted samples.
    red_wt_sample_array=OUTPUT.ReducedDimensionData
    label_list=OUTPUT.ClusterLabelsList
    Mode_Reduced_Samples_Dict_Array=Get_wt_Clustered_Samples(label_list, red_wt_sample_array)

    # Extract all weighted reduced dimension samples.
    samples = red_wt_sample_array.T
    # Determine plotting bounds.
    span=[]
    for parmeterValues in samples:
        span.append((np.min(parmeterValues), np.max(parmeterValues)))
    # Slice samples based on provided `dims`.
    ndim, nsamps = samples.shape
    # Set labels
    labels=[]
    for Value in range(1,10):
        if Value<=ndim:
            labels.append('Dimension '+str(Value)+r" / $\it{a.u.}$")
    
    # Setup axis layout (from `corner.py`).
    factor = 2.0  # size of side of one panel
    lbdim = 0.5 * factor  # size of left/bottom margin
    # trdim = 0.5*factor # size of top/right margin
    trdim = 0.5*factor + 0.05 * factor * (ndim-5)  # size of top/right margin
    whspace = 0.05  # size of width/height margin
    plotdim = factor * ndim + factor * (ndim - 1.) * whspace  # plot size
    dim = lbdim + plotdim + trdim  # total size
    
    # Initialize figure.
    fig, axes = _make_Reduced_Dimension_subplots(ndim, ndim, dim, dim)
    
    # Format figure.
    lb = lbdim / dim
    tr = (lbdim + plotdim) / dim
    fig.subplots_adjust(left=lb,
                        bottom=lb,
                        right=tr,
                        top=tr,
                        wspace=whspace,
                        hspace=whspace)
    
    Basefontsize=10
    scale_fontsize=Basefontsize*(plotdim/8)

    # Plotting.
    if ndim == 2:
        ax = axes[0,0]
        for idx, mode in enumerate(reversed(Sorted_Cluster_Labels)):
            x=Mode_Reduced_Samples_Dict_Array[mode].T[0]
            y=Mode_Reduced_Samples_Dict_Array[mode].T[1]
            ax.scatter(x, y, s=1, color=color_list[idx], alpha=.05)
        ax.set_xlim(span[0])
        ax.set_ylim(span[1])
        ax.set_xlabel(labels[0])
        ax.set_ylabel(labels[1])
    
    
    for i in range(ndim-1):
        for j in range(ndim-1):
        # for j in range(ndim-1, 1,-1):
            ax = axes[i, j]
    
            # Plot the 2-D marginalized posteriors.
    
            # Setup axes.
            if j > i:
                ax.set_frame_on(False)
                ax.set_xticks([])
                ax.set_yticks([])
                continue
                
    
            # Label axes.
            if i < ndim - 2:
                ax.set_xticklabels([])
            else:
                ax.set_xticklabels([])
                ax.set_xlabel(labels[j])
            if j > 0:
                ax.set_yticklabels([])
            else:
                ax.set_yticklabels([])
                ax.set_ylabel(labels[i+1])
            for idx, mode in enumerate(reversed(Sorted_Cluster_Labels)):
                x=Mode_Reduced_Samples_Dict_Array[mode][:, j]
                y=Mode_Reduced_Samples_Dict_Array[mode][:, i+1]
                ax.scatter(x, y, s=1, color=color_list[idx], alpha=.05)
            SPAN=[span[j], span[i+1]]
            ax.set_xlim(SPAN[0])
            ax.set_ylim(SPAN[1])


    # add mode lable ledgend:
    MODE_LABELS=[]
    for mode in Sorted_Cluster_Labels:
        MODE_LABELS.append(mode+" - Posterior Fraction: "+ f"{(len(Mode_Reduced_Samples_Dict_Array[mode].T[0])/nsamps):.{2}f}")
    legend_handles = [plt.Line2D([], [], color=color_list[::-1][i], label=label) for i, label in enumerate(MODE_LABELS)]
    if ndim==2:
        ax.legend(handles=legend_handles, loc='upper right', fontsize="small", title = "Modes", title_fontsize ="small", labelspacing=2, facecolor='lightgray')
    elif ndim==3:
        fig.legend(handles=legend_handles, loc=(0.6, 0.7), fontsize="small", title = "Modes", title_fontsize ="small", labelspacing=2, frameon = False)
    else:
        fig.legend(handles=legend_handles, loc='center right', fontsize="small", title = "Modes", title_fontsize ="small", frameon = False, labelspacing=2)

        
    titleText="Corner plot depicting a dimensional reduction of the posterior distribution of time segment "+str(Tseg)+", model "+str(Model_Index+1)+", after post analysis clustering."
    fig.suptitle(titleText, wrap=True, fontsize="small")

    if Return_Graphs == 'Show':
        plt.show()
    elif Return_Graphs == 'Save':
        OutDir=OutDirName+'/Graphs/Reduced_Corner_Plt_Model'+str(Model_Index+1)+'/'
        if not os.path.exists(OutDir):
            os.makedirs(OutDir)
        plt.savefig(OutDir+"Reduced_Corner_TimeSeg_"+str(Tseg)+'_Model'+str(Model_Index+1)+".png", dpi=dpi)
    plt.close(fig)
    del fig



def Corner_Plot_Models_MP4(OutDirName, RunObject):
    RunNum= RunObject.RunNum
    RunCode=RunObject.RunCode

    for Model in range(0,4):
        ModelDir=OutDirName+'Graphs/Corner_Plt_Model'+str(Model+1)+'/'
        pngFiles = [join(ModelDir, f) for f in listdir(ModelDir) if isfile(join(ModelDir, f))]
        pattern =r"(?<=TimeSeg_)\d{1,4}" 
        def get_number(filename):
          match = re.search(pattern, filename)
          return int(match.group()) if match else 0 
        OrderedpngFiles = sorted(pngFiles, key=get_number)  
        fps = 1
        width, height  = 2000,  2000
        
        outFile=OutDirName+'/Graphs/'+RunCode+"_Run"+str(RunNum)+"_CornerPlt_Model"+str(Model+1)+".mp4"
        # Create video writer
        fourcc = cv2.VideoWriter_fourcc(*'mp4v')  # Define video codec (e.g., MP4)
        video = cv2.VideoWriter(outFile, fourcc, fps, (width, height))
        
        # Load PNGs and add them to the video
        for filename in OrderedpngFiles:
            img = cv2.imread(filename)
            resized_img = cv2.resize(img, (width, height), interpolation=cv2.INTER_AREA)
            video.write(resized_img)
        
        # Release video writer
        video.release()

def Corner_Plot_Best_MP4(RunObject):
    OutDirName=RunObject.OutDirName
    SelectedFiles=[]
    OrderKeys=[]
    for Model in range(0,4):
        ModelDir=OutDirName+'Graphs/Corner_Plt_Model'+str(Model+1)+'/'
        pngFiles = [join(ModelDir, f) for f in listdir(ModelDir) if isfile(join(ModelDir, f))]
        pattern =r"(?<=TimeSeg_)\d{1,4}" 
        def get_number(filename):
            match = re.search(pattern, filename)
            return int(match.group()) if match else 0 
        OrderedpngFiles = sorted(pngFiles, key=get_number)  
        for Seg, Slice in enumerate(RunObject.Tslice_LS):
            Idx=Slice.Idx
            if Idx==Model:
                SelectedFiles.append(OrderedpngFiles[Seg])
                OrderKeys.append(Seg)
            
    zipped_lists = zip(OrderKeys, SelectedFiles)
    sorted_zipped = sorted(zipped_lists)
    OrderedOrderKeys, OrderedSelectedFiles = zip(*sorted_zipped) 
    fps = 1
    width, height  = 2000,  2000
    
    outFile=OutDirName+'/Graphs/'+RunCode+"_Run"+str(RunNum)+"_BestCornerPlts.mp4"
    # Create video writer
    fourcc = cv2.VideoWriter_fourcc(*'mp4v')  # Define video codec (e.g., MP4)
    video = cv2.VideoWriter(outFile, fourcc, fps, (width, height))
    
    # Load PNGs and add them to the video
    for filename in OrderedSelectedFiles:
        img = cv2.imread(filename)
        resized_img = cv2.resize(img, (width, height), interpolation=cv2.INTER_AREA)
        video.write(resized_img)
    
    # Release video writer
    video.release()

def Time_Seg_Models_Modes_SLD_Plts(Tseg, RunCode, RunNum, Tslice, OutDirName, dpi):
    maxIndex=Tslice.Idx
    color_map = {'Mode 1': 'mediumblue', 'Mode 2': 'blueviolet', 'Mode 3': 'violet', 'Mode 4': 'deeppink', 'Mode 5': 'lightpink', 'Noise': 'k'} 
    # Tslice needs to be updated with zed 
    x=Tslice.zed
    for model_index, OUTPUT in enumerate(Tslice.Outputs):
        fig = plt.figure(figsize=[8.3, 11.7])
        ModesFound=OUTPUT.NumberOfModes 
        if ModesFound == 0:
            Mode = OUTPUT.OverallAnalysis
            mode_label = Mode.ModeLabel
            y=Mode.SLD.Median
            yMin=Mode.SLD.LowerCI
            yMax=Mode.SLD.UpperCI
            
            plt.plot(x,y, color='k', linewidth=2, label=mode_label)
            plt.plot(x,yMin, color='k', linewidth=1)
            plt.plot(x,yMax, color='k', linewidth=1)
            plt.fill_between(x, yMin, yMax, color='k', alpha = 0.5)
            if maxIndex == maxIndex:
                TitleText= 'SLD profile with 68.2% confidence intervals devived from the total posterior distribution\nof time slice '+str(Tseg)+' for model '+str(int(model_index)+1)+'.\nModel is selected as the highest evidence model for the time slice\nwith clustering unable to identify and catagorise any modes present.'
            else:
                TitleText= 'SLD profile with 68.2% confidence intervals devived from the total posterior distribution\nof time slice '+str(Tseg)+' for model '+str(int(model_index)+1)+'.\nModel is not selected as the highest evidence model for the time slice\nwith clustering unable to identify and catagorise any modes present.'
        else:
            for Mode in reversed(OUTPUT.ModeList):
                mode_label = Mode.ModeLabel
                if mode_label != "Noise":
                    y=Mode.SLD.Median
                    yMin=Mode.SLD.LowerCI
                    yMax=Mode.SLD.UpperCI
                    
                    plt.plot(x,y, color=color_map[mode_label], linewidth=2, label=mode_label+' - Posterior Fraction: '+ f"{(Mode.PosteriorFraction):.{2}f}" )
                    plt.plot(x,yMin, color=color_map[mode_label], linewidth=1)
                    plt.plot(x,yMax, color=color_map[mode_label], linewidth=1)
                    plt.fill_between(x, yMin, yMax, color=color_map[mode_label], alpha = 0.5)
            if model_index == maxIndex:
                TitleText= 'SLD profiles with 68.2% confidence intervals of each mode identified in the analysis\nof time slice '+str(Tseg)+' for model '+str(int(model_index)+1)+'.\nModel is selected as the highest evidence model for the time slice\nwith a '+OUTPUT.ModalityLabel+' clustering outcome.'
            else:
                TitleText= 'SLD profiles with 68.2% confidence intervals of each mode identified in the analysis\nof time slice '+str(Tseg)+' for model '+str(int(model_index)+1)+'.\nModel is not selected as the highest evidence model for the time slice\nwith a '+OUTPUT.ModalityLabel+' clustering outcome.'
                   
        plt.xlabel(r'Distance from Substrate / $\AA$', fontsize= 14)
        plt.ylabel(r'SLD / $10^{-6} \AA^{-2}$', fontsize = 14)
        plt.tick_params(axis='both', labelsize=12)
        plt.title(TitleText, fontsize=12)
    
        handles, labels = plt.gca().get_legend_handles_labels()
    
        # Reverse the order
        handles = handles[::-1]
        labels = labels[::-1]
    
        plt.legend(handles, labels,fancybox=False, labelcolor='k', frameon=False, markerscale=0, fontsize=10)
        
        OutDir=OutDirName+'/Graphs/TimeSegments/TimeSeg_'+str(Tseg)+'/'
        if not os.path.exists(OutDir):
            os.makedirs(OutDir)
        plt.savefig(OutDir+"TimeSeg_"+str(Tseg)+"_Model_"+str(int(model_index)+1)+"_Modes_SLD_Plots.png",dpi=dpi)
        plt.close(fig)
        del fig

def Time_Seg_Models_Modes_SLD_differnce_Plts(Tseg, RunCode, RunNum, Tslice, OutDirName, dpi):
    maxIndex=Tslice.Idx
    color_map = {'Mode 1': 'mediumblue', 'Mode 2': 'blueviolet', 'Mode 3': 'violet', 'Mode 4': 'deeppink', 'Mode 5': 'lightpink', 'Noise': 'k'} 
    x=Tslice.zed
    for model_index, OUTPUT in enumerate(Tslice.Outputs):
        ModesFound=OUTPUT.NumberOfModes 
        if ModesFound not in (0, 1):
            y1=OUTPUT.ModeList[0].SLD.Median
            y1Min=OUTPUT.ModeList[0].SLD.LowerCI
            y1Max=OUTPUT.ModeList[0].SLD.UpperCI
            fig = plt.figure(figsize=[8.3, 11.7])
            plt.plot(x,np.zeros(len(x)), color='k', alpha = 0.5, linewidth=0.5, linestyle='--')            
            for Mode in reversed(OUTPUT.ModeList):
                mode_label = Mode.ModeLabel
                if mode_label not in ("Noise", 'Mode 1'):
                    y=Mode.SLD.Median
                    yMin=Mode.SLD.LowerCI
                    yMax=Mode.SLD.UpperCI
                    
                    plt.plot(x,y-y1, color=color_map[mode_label], linewidth=2, label=mode_label+' - Mode 1', alpha = 0.8)
                    plt.plot(x,y-y1+((yMin-y)+(y1Min-y1))/2, color=color_map[mode_label], linewidth=1, alpha = 0.7)
                    plt.plot(x,y-y1+((yMax-y)+(y1Max-y1))/2, color=color_map[mode_label], linewidth=1, alpha = 0.7)
                    plt.fill_between(x, y-y1+((yMin-y)+(y1Min-y1))/2, y-y1+((yMax-y)+(y1Max-y1))/2, color=color_map[mode_label], alpha = 0.4)
                if model_index == maxIndex:
                    TitleText= 'SLD profiles with 68.2% confidence intervals of each mode identified in the analysis\nof time slice '+str(Tseg)+' for model '+str(model_index+1)+'.\nModel is selected as the most probable model for the time slice\nwith a '+OUTPUT.ModalityLabel+' clustering outcome.'
                else:
                    TitleText= 'SLD profiles with 68.2% confidence intervals of each mode identified in the analysis\nof time slice '+str(Tseg)+' for model '+str(model_index+1)+'.\nModel is not selected as the most probable model for the time slice\nwith a '+OUTPUT.ModalityLabel+' clustering outcome.'
                           
                plt.xlabel(r'Distance from Substrate / $\AA$', fontsize= 14)
                plt.ylabel(r'SLD Difference / $10^{-6} \AA^{-2}$', fontsize = 14)
                plt.tick_params(axis='both', labelsize=12)
                plt.title(TitleText, fontsize=12)
            
                handles, labels = plt.gca().get_legend_handles_labels()
            
                # Reverse the order
                handles = handles[::-1]
                labels = labels[::-1]
            
                plt.legend(handles, labels,fancybox=False, labelcolor='k', frameon=False, markerscale=0, fontsize=10)
                
            OutDir=OutDirName+'/Graphs/TimeSegments/TimeSeg_'+str(Tseg)+'/'
            if not os.path.exists(OutDir):
                os.makedirs(OutDir)
            plt.savefig(OutDir+"TimeSeg_"+str(Tseg)+"_Model_"+str(int(model_index)+1)+"_Modes_SLD_Differnce_Plots.png",dpi=dpi)
            plt.close(fig)
            del fig

def Time_Seg_Models_Modes_REF_Plts(Tseg, RunCode, RunNum, Tslice, OutDirName, dpi):
    maxIndex=Tslice.Idx
    color_map = {'Mode 1': 'mediumblue', 'Mode 2': 'blueviolet', 'Mode 3': 'violet', 'Mode 4': 'deeppink', 'Mode 5': 'lightpink', 'Noise': 'k'} 

    x = Tslice.ObjectiveT[0].data.x
    MODEL=Tslice.ObjectiveT[0].model(Tslice.ObjectiveT[0].data.x, x_err=Tslice.ObjectiveT[0].data.x_err)
    dataY, dataY_err, MODEL = Tslice.ObjectiveT[0]._data_transform(MODEL)
    for model_index, OUTPUT in enumerate(Tslice.Outputs):
        fig = plt.figure(figsize=[8.3, 11.7])
        ModesFound=OUTPUT.NumberOfModes 
        if ModesFound == 0:
            dat=plt.errorbar(x, dataY, yerr=dataY_err, color='k', linestyle='', barsabove=True, marker = 'o', markersize = 3, label="Data" )
            Mode = OUTPUT.OverallAnalysis
            mode_label = Mode.ModeLabel
            y=Mode.Ref.Median
            yMin=Mode.Ref.LowerCI
            yMax=Mode.Ref.UpperCI
            
            plt.plot(x,y, color='k', linewidth=2, label=mode_label+' - \u03C7$^2$: '+str(int(Mode.Chi.Median_CI_err)))
            plt.fill_between(x, yMin, yMax, color='k', alpha = 0.5)
            if maxIndex == maxIndex:
                TitleText= 'Reflection plots with 68.2% confidence intervals devived from the total posterior distribution\nof time slice '+str(Tseg)+' for model '+str(int(model_index)+1)+'.\nModel is selected as the highest evidence model for the time slice\nwith clustering unable to identify and catagorise any modes present.'
            else:
                TitleText= 'Reflection plots with 68.2% confidence intervals devived from the total posterior distribution\nof time slice '+str(Tseg)+' for model '+str(int(model_index)+1)+'.\nModel is not selected as the highest evidence model for the time slice\nwith clustering unable to identify and catagorise any modes present.'
        else:
            mode_count = 1
            for Mode in reversed(OUTPUT.ModeList):
                mode_label = Mode.ModeLabel
                if mode_label != "Noise":
                    dataYs = (dataY-(1*(ModesFound-mode_count)))/2
                    if mode_label == 'Mode 1':
                        dat=plt.errorbar(x, dataYs, yerr=dataY_err, color='k', linestyle='', barsabove=True, marker = 'o', markersize = 3, label="Data" )
                    else:
                        dat=plt.errorbar(x, dataYs, yerr=dataY_err, color='k', linestyle='', barsabove=True, marker = 'o', markersize = 3 )
                    y=Mode.Ref.Median
                    yMin=Mode.Ref.LowerCI
                    yMax=Mode.Ref.UpperCI
                    
                    plt.plot(x,(y-(1*(ModesFound-mode_count)))/2, color=color_map[mode_label], linewidth=2, label=mode_label+' - Posterior Fraction: '+ f"{(Mode.PosteriorFraction):.{2}f}"+', \u03C7$^2$: '+str(int(Mode.Chi.Median_CI_err)) )
                    plt.fill_between(x, (yMin-(1*(ModesFound-mode_count)))/2, (yMax-(1*(ModesFound-mode_count)))/2, color=color_map[mode_label], alpha = 0.5)
                    mode_count+=1
            if maxIndex == maxIndex:
                TitleText= 'Reflection plots with 68.2% confidence intervals of each mode identified in the analysis\nof time slice '+str(Tseg)+' for model '+str(int(model_index)+1)+'.\nModel is selected as the highest evidence model for the time slice\nwith a '+OUTPUT.ModalityLabel+' clustering outcome.'
            else:
                TitleText= 'Reflection plots with 68.2% confidence intervals of each mode identified in the analysis\nof time slice '+str(Tseg)+' for model '+str(int(model_index)+1)+'.\nModel is not selected as the highest evidence model for the time slice\nwith a '+OUTPUT.ModalityLabel+' clustering outcome.'
                   
        plt.xlabel('Q / \u00C5$^{-1}$', fontsize= 14)
        plt.ylabel('log(R)', fontsize = 14)
        plt.tick_params(axis='both', labelsize=12)
        plt.title(TitleText, fontsize=10)
        plt.yticks([])
        handles, labels = plt.gca().get_legend_handles_labels()
        plt.xticks(np.arange(0.01, 0.08, 0.02))
        # Reverse the order
        handles = handles[::-1]
        labels = labels[::-1]
    
        plt.legend(handles, labels,fancybox=False, labelcolor='k', frameon=False, markerscale=0, fontsize=10)
        
        OutDir=OutDirName+'/Graphs/TimeSegments/TimeSeg_'+str(Tseg)+'/'
        if not os.path.exists(OutDir):
            os.makedirs(OutDir)
        plt.savefig(OutDir+"TimeSeg_"+str(Tseg)+"_Model_"+str(int(model_index)+1)+"_Modes_REF_Plots.png",dpi=dpi)
        plt.close(fig)
        del fig

def Time_Seg_Models_Modes_REF_differnce_Plts(Tseg, RunCode, RunNum, Tslice, OutDirName, dpi):
    maxIndex=Tslice.Idx
    color_map = {'Mode 1': 'mediumblue', 'Mode 2': 'blueviolet', 'Mode 3': 'violet', 'Mode 4': 'deeppink', 'Mode 5': 'lightpink', 'Noise': 'k'} 
    x = Tslice.ObjectiveT[0].data.x
    MODEL=Tslice.ObjectiveT[0].model(Tslice.ObjectiveT[0].data.x, x_err=Tslice.ObjectiveT[0].data.x_err)
    dataY, dataY_err, MODEL = Tslice.ObjectiveT[0]._data_transform(MODEL)
    for model_index, OUTPUT in enumerate(Tslice.Outputs):
        ModesFound=OUTPUT.NumberOfModes 
        # y1=OUTPUT.ModeList[0].Ref.Median
        if ModesFound not in (0, 1):
            fig = plt.figure(figsize=[8.3, 11.7])
            ModesFound=OUTPUT.NumberOfModes 
            for Mode in reversed(OUTPUT.ModeList):
                mode_label = Mode.ModeLabel
                if mode_label != "Noise":
                    y=Mode.Ref.Median
                    yMin=Mode.Ref.LowerCI
                    yMax=Mode.Ref.UpperCI
                    # plt.plot(x,y-y1, color=color_map[mode_label], linewidth=2, label=mode_label+' - \u03C7$^2$: '+str(int(Mode.Chi.Median_CI_err)))
                    plt.plot(x,y-dataY, color=color_map[mode_label], linewidth=2, label=mode_label+' - \u03C7$^2$: '+str(int(Mode.Chi.Median_CI_err)), alpha = 0.8)
                    plt.plot(x,y-dataY+((yMin-y)-(dataY_err))/2, color=color_map[mode_label], linewidth=1, alpha = 0.7)
                    plt.plot(x,y-dataY+((yMax-y)+(dataY_err))/2, color=color_map[mode_label], linewidth=1, alpha = 0.7)
                    plt.fill_between(x, y-dataY+((yMin-y)-(dataY_err))/2, y-dataY+((yMax-y)+(dataY_err))/2, color=color_map[mode_label], alpha = 0.4)

            if maxIndex == maxIndex:
                TitleText= 'Differnece in reflection plots with 68.2% confidence intervals of each mode\nidentified in the analysis of time slice '+str(Tseg)+' for model '+str(model_index+1)+'.\nModel is selected as the highest evidence model for the time slice\nwith a '+OUTPUT.ModalityLabel+' clustering outcome.'
            else:
                TitleText= 'Differnece in reflection plots with 68.2% confidence intervals of each mode\nidentified in the analysis of time slice '+str(Tseg)+' for model '+str(model_index+1)+'.\nModel is not selected as the highest evidence model for the time slice\nwith a '+OUTPUT.ModalityLabel+' clustering outcome.'
                       
            plt.xlabel('Q / \u00C5$^{-1}$', fontsize= 14)
            plt.ylabel(r'log($R_{Mode\,x}$) - log($R_{Data}$)', fontsize = 14)
            plt.tick_params(axis='both', labelsize=12)
            plt.title(TitleText, fontsize=10)
            handles, labels = plt.gca().get_legend_handles_labels()
            plt.xticks(np.arange(0.01, 0.08, 0.02))
            # Reverse the order
            handles = handles[::-1]
            labels = labels[::-1]
        
            plt.legend(handles, labels,fancybox=False, labelcolor='k', frameon=False, markerscale=0, fontsize=10)
            
        
            OutDir=OutDirName+'/Graphs/TimeSegments/TimeSeg_'+str(Tseg)+'/'
            if not os.path.exists(OutDir):
                os.makedirs(OutDir)
            plt.savefig(OutDir+"TimeSeg_"+str(Tseg)+"_Model_"+str(int(model_index)+1)+"_Modes_REF_Plots.png",dpi=dpi)
            plt.close(fig)
            del fig

def Get_Bayes_Factor(logz1,logzerr1,logz2,logzerr2):
    BF = np.exp(logz1 - logz2)
    BFerr = BF * np.sqrt(
        logzerr1**2 + logzerr2**2
    )
    return BF, BFerr

def Get_Bayes_Factor_Outcome_String(BF, BFerr):
    if BF - BFerr < 3:
        return 'Anecdotal Evidence'
    elif BF - BFerr < 20:
        return  'Positive Evidence'
    elif BF - BFerr < 150:
        return  'Strong Evidence'
    else:
        return  'Very Strong Evidence'

def Get_Formatted_BF_value_string(BF):
    if BF <100:
        return(f"{BF:.2g}")
    else:
        mantissa, exponent = f"{BF:.1e}".split('e')
        formatted_string = f"{float(mantissa)} \u00D7 10$^{int(exponent)}$"
        return(formatted_string)

def Time_Seg_Models_Best_Modes_SLD_Plt(Tseg, RunCode, RunNum, Tslice, OutDirName, dpi):
    maxIndex=Tslice.Idx
    cmap = mpl.colormaps["YlOrRd_r"]
    cmap = truncate_colormap(cmap,minval=0, maxval=.75, n=len(Tslice.Res))
    colors = [cmap(i / (len(Tslice.Res) - 1)) for i in range(len(Tslice.Res))]
    x=Tslice.zed
    fig = plt.figure(figsize=[8.3, 11.7])
    Model_Idx_Selected = Tslice.Idx
    Best_logz, Best_logzerr = Tslice.Outputs[Model_Idx_Selected].Logz
    for model_index, OUTPUT in enumerate(Tslice.Outputs):
        ModesFound=OUTPUT.NumberOfModes 
        logz, logzerr = OUTPUT.Logz
        BF, BFerr= Get_Bayes_Factor(Best_logz,Best_logzerr,logz,logzerr)
        BFoutcome = Get_Bayes_Factor_Outcome_String(BF, BFerr)
        if ModesFound == 0:
            Mode = OUTPUT.OverallAnalysis
            y=Mode.SLD.Median
            yMin=Mode.SLD.LowerCI
            yMax=Mode.SLD.UpperCI
            if model_index==Model_Idx_Selected:
                plt.plot(x,y, color=colors[model_index], linewidth=2.5, alpha = 0.8, label='Model ' +str(model_index+1) +' - Modality: '+OUTPUT.ModalityLabel+', Overall Analysis Used\nSelected Model' )
            else:
                plt.plot(x,y, color=colors[model_index], linewidth=2.5, alpha = 0.8, label='Model ' +str(model_index+1) +' - Modality: '+OUTPUT.ModalityLabel+', Overall Analysis Used\nBayes Factor: '+ Get_Formatted_BF_value_string(BF)+'\n'+BFoutcome +' for Selected Model'  )

            plt.plot(x,yMin, color=colors[model_index], linewidth=.6, alpha = 0.7)
            plt.plot(x,yMax, color=colors[model_index], linewidth=.6, alpha = 0.7)
            plt.fill_between(x, yMin, yMax, color=colors[model_index], alpha = 0.4)
        else:
            y=OUTPUT.ModeList[0].SLD.Median
            yMin=OUTPUT.ModeList[0].SLD.LowerCI
            yMax=OUTPUT.ModeList[0].SLD.UpperCI
            
            if model_index==Model_Idx_Selected:
                plt.plot(x,y, color=colors[model_index], linewidth=2.5, alpha = 0.8, label='Model ' +str(model_index+1) +' - Modality: '+OUTPUT.ModalityLabel+'\nSelected Model' )
            else:
                plt.plot(x,y, color=colors[model_index], linewidth=2.5, alpha = 0.8, label='Model ' +str(model_index+1) +' - Modality: '+OUTPUT.ModalityLabel+'\nBayes Factor: '+ Get_Formatted_BF_value_string(BF)+'\n'+BFoutcome +' for Selected Model' )
            plt.plot(x,yMin, color=colors[model_index], linewidth=.6, alpha = 0.7)
            plt.plot(x,yMax, color=colors[model_index], linewidth=.6, alpha = 0.7)
            plt.fill_between(x, yMin, yMax, color=colors[model_index], alpha = 0.4)
    TitleText= 'SLD profiles with 68.2% confidence intervals of best mode selected\nfor all models in the analysis of time slice '+str(Tseg)+'.\nModel '+str(int(Model_Idx_Selected)+1)+' is selected as the most probable model for the time slice.'
               
    plt.xlabel(r'Distance from Substrate / $\AA$', fontsize= 14)
    plt.ylabel(r'SLD / $10^{-6} \AA^{-2}$', fontsize = 14)
    plt.tick_params(axis='both', labelsize=12)
    plt.title(TitleText, fontsize=12)


    plt.legend(fancybox=False, labelcolor='k', frameon=False, markerscale=0, fontsize=10, labelspacing=1.5)
    
    OutDir=OutDirName+'/Graphs/TimeSegments/TimeSeg_'+str(Tseg)+'/'
    if not os.path.exists(OutDir):
        os.makedirs(OutDir)
    plt.savefig(OutDir+"TimeSeg_"+str(Tseg)+"_AllModelsBestModeSLDPlots.png",dpi=dpi)
    plt.close(fig)
    del fig

def Time_Seg_Models_Differences_Best_Modes_SLD_Plt(Tseg, RunCode, RunNum, Tslice, OutDirName, dpi):
    maxIndex=Tslice.Idx
    cmap = mpl.colormaps["YlOrRd_r"]
    cmap = truncate_colormap(cmap,minval=0, maxval=.75, n=len(Tslice.Res))
    colors = [cmap(i / (len(Tslice.Res) - 1)) for i in range(len(Tslice.Res))]
    x=Tslice.zed
    fig = plt.figure(figsize=[8.3, 11.7])
    plt.plot(x,np.zeros(len(x)), color='k', alpha = 0.5, linewidth=0.5, linestyle='--')            
    Model_Idx_Selected = Tslice.Idx
    BestOutput = Tslice.Outputs[Model_Idx_Selected]
    if BestOutput.NumberOfModes == 0:
        Mode=BestOutput.OverallAnalysis
    else:
        Mode=BestOutput.ModeList[0]
    y1=Mode.SLD.Median
    y1Min=Mode.SLD.LowerCI
    y1Max=Mode.SLD.UpperCI
    Best_logz,Best_logzerr=BestOutput.Logz
    for model_index, OUTPUT in enumerate(Tslice.Outputs):
        logz, logzerr = OUTPUT.Logz
        BF, BFerr= Get_Bayes_Factor(Best_logz,Best_logzerr,logz,logzerr)
        ModesFound=OUTPUT.NumberOfModes
        if model_index != Model_Idx_Selected:
            if ModesFound == 0:
                Mode = OUTPUT.OverallAnalysis
                y=Mode.SLD.Median
                yMin=Mode.SLD.LowerCI
                yMax=Mode.SLD.UpperCI
                
                plt.plot(x,y-y1, color=colors[model_index], linewidth=2.5, alpha = 0.8, label='Model ' +str(model_index+1) +' - Bayes Factor: '+ Get_Formatted_BF_value_string(BF) )
                plt.plot(x,y-y1+((yMin-y)+(y1Min-y1))/2, color=colors[model_index], linewidth=1, alpha = 0.7)
                plt.plot(x,y-y1+((yMax-y)+(y1Max-y1))/2, color=colors[model_index], linewidth=1, alpha = 0.7)
                plt.fill_between(x, y-y1+((yMin-y)+(y1Min-y1))/2, y-y1+((yMax-y)+(y1Max-y1))/2, color=colors[model_index], alpha = 0.4)
            else:
                y=OUTPUT.ModeList[0].SLD.Median
                yMin=OUTPUT.ModeList[0].SLD.LowerCI
                yMax=OUTPUT.ModeList[0].SLD.UpperCI
                
                plt.plot(x,y-y1, color=colors[model_index], linewidth=2.5, alpha = 0.8, label='Model ' +str(model_index+1) +' - Bayes Factor: '+ Get_Formatted_BF_value_string(BF) )
                plt.plot(x,y-y1+((yMin-y)+(y1Min-y1))/2, color=colors[model_index], linewidth=1, alpha = 0.7)
                plt.plot(x,y-y1+((yMax-y)+(y1Max-y1))/2, color=colors[model_index], linewidth=1, alpha = 0.7)
                plt.fill_between(x, y-y1+((yMin-y)+(y1Min-y1))/2, y-y1+((yMax-y)+(y1Max-y1))/2, color=colors[model_index], alpha = 0.4)
    TitleText=r"SLD difference profiles with 68.2% confidence intervals of alternative models $\it{vs.}$"+'\nthe most probable model selected for the analysis of time slice '+str(Tseg)+'.\nModel '+str(int(Model_Idx_Selected)+1)+' is selected as the highest evidence model for the time slice.'
                   
    plt.xlabel(r'Distance from Substrate / $\AA$', fontsize= 14)
    plt.ylabel(r'SLD Difference/ $10^{-6} \AA^{-2}$', fontsize = 14)
    plt.tick_params(axis='both', labelsize=12)
    plt.title(TitleText, fontsize=12)

    
    plt.legend(fancybox=False, labelcolor='k', frameon=False, markerscale=0, fontsize=10)
        
    OutDir=OutDirName+'/Graphs/TimeSegments/TimeSeg_'+str(Tseg)+'/'
    if not os.path.exists(OutDir):
        os.makedirs(OutDir)
    plt.savefig(OutDir+"TimeSeg_"+str(Tseg)+"_AllModelsBestModeSLDDifferencePlots.png",dpi=dpi)
    plt.close(fig)
    del fig

def Time_Seg_Models_Best_Mode_REF_Plt(Tseg, RunCode, RunNum, Tslice, OutDirName, dpi):
    maxIndex=Tslice.Idx
    cmap = mpl.colormaps["YlOrRd_r"]
    cmap = truncate_colormap(cmap,minval=0, maxval=.75, n=len(Tslice.Res))
    colors = [cmap(i / (len(Tslice.Res) - 1)) for i in range(len(Tslice.Res))]
    x=Tslice.ObjectiveT[0].data.x
    MODEL=Tslice.ObjectiveT[0].model(Tslice.ObjectiveT[0].data.x, x_err=Tslice.ObjectiveT[0].data.x_err)
    dataY, dataY_err, MODEL = Tslice.ObjectiveT[0]._data_transform(MODEL)
    fig = plt.figure(figsize=[8.3, 11.7])
    for model_index, OUTPUT in enumerate(Tslice.Outputs):
        
        ModesFound=OUTPUT.NumberOfModes 
        dataYs = (dataY-(1*(len(Tslice.Outputs)-model_index)))/2
        if model_index == 0:
            dat=plt.errorbar(x, dataYs, yerr=dataY_err, color='k', linestyle='', barsabove=True, marker = 'o', markersize = 3, label="Data" )
        else:
            dat=plt.errorbar(x, dataYs, yerr=dataY_err, color='k', linestyle='', barsabove=True, marker = 'o', markersize = 3 )
        if ModesFound == 0:
            Mode = OUTPUT.OverallAnalysis
        else:
            Mode = OUTPUT.ModeList[0]
        y=(Mode.Ref.Median-(1*(len(Tslice.Outputs)-model_index)))/2
        yMin=(Mode.Ref.LowerCI-(1*(len(Tslice.Outputs)-model_index)))/2
        yMax=(Mode.Ref.UpperCI-(1*(len(Tslice.Outputs)-model_index)))/2
        plt.plot(x,y, color=colors[model_index], linewidth=2, label='Model ' +str(model_index+1) +' - \u03C7$^2$: '+str(int(Mode.Chi.Median_CI_err)), alpha = 0.8)
        plt.fill_between(x, yMin, yMax, color=colors[model_index], alpha = 0.4)

                    
        
    TitleText= 'Reflection plots with 68.2% confidence intervals of the best mode \nidentified in the analysis of time slice '+str(Tseg)+' for all models.\nModel '+str(maxIndex+1)+' is  selected as the most probable model for the time slice\nwith a '+OUTPUT.ModalityLabel+' clustering outcome.'
               
    plt.xlabel('Q / \u00C5$^{-1}$', fontsize= 14)
    plt.ylabel('log(R)', fontsize = 14)
    plt.tick_params(axis='both', labelsize=12)
    plt.title(TitleText, fontsize=10)
    plt.yticks([])
    plt.xticks(np.arange(0.01, 0.08, 0.02))

    plt.legend(fancybox=False, labelcolor='k', frameon=False, markerscale=0, fontsize=10)
    OutDir=OutDirName+'/Graphs/TimeSegments/TimeSeg_'+str(Tseg)+'/'
    if not os.path.exists(OutDir):
        os.makedirs(OutDir)
    plt.savefig(OutDir+"TimeSeg_"+str(Tseg)+"_AllModelsBestModeREF_Plots.png",dpi=dpi)
    plt.close(fig)
    del fig

def Time_Seg_Models_Best_Mode_REF_differnce_Plt(Tseg, RunCode, RunNum, Tslice, OutDirName, dpi):
    maxIndex=Tslice.Idx
    cmap = mpl.colormaps["YlOrRd_r"]
    cmap = truncate_colormap(cmap,minval=0, maxval=.75, n=len(Tslice.Res))
    colors = [cmap(i / (len(Tslice.Res) - 1)) for i in range(len(Tslice.Res))]
    x = Tslice.ObjectiveT[0].data.x
    fig = plt.figure(figsize=[8.3, 11.7])
    plt.plot(x,np.zeros(len(x)), color='k', alpha = 0.5, linewidth=0.5, linestyle='--')            
    MODEL=Tslice.ObjectiveT[0].model(Tslice.ObjectiveT[0].data.x, x_err=Tslice.ObjectiveT[0].data.x_err)
    dataY, dataY_err, MODEL = Tslice.ObjectiveT[0]._data_transform(MODEL)
    for model_index, OUTPUT in enumerate(Tslice.Outputs):
        ModesFound=OUTPUT.NumberOfModes 
        # y1=OUTPUT.ModeList[0].Ref.Median
        if ModesFound == 0:
            Mode = OUTPUT.OverallAnalysis
        else:
            Mode = OUTPUT.ModeList[0]

        y=Mode.Ref.Median
        yMin=Mode.Ref.LowerCI
        yMax=Mode.Ref.UpperCI
        # plt.plot(x,y-y1, color=colors[model_index], linewidth=2, label='Model ' +str(model_index+1) +' - \u03C7$^2$: '+str(int(Mode.Chi.Median_CI_err)))
        plt.plot(x,y-dataY, color=colors[model_index], linewidth=2, label='Model ' +str(model_index+1) +' - \u03C7$^2$: '+str(int(Mode.Chi.Median_CI_err)), alpha = 0.8)
        plt.plot(x,y-dataY+((yMin-y)-(dataY_err))/2, color=colors[model_index], linewidth=1, alpha = 0.7)
        plt.plot(x,y-dataY+((yMax-y)+(dataY_err))/2, color=colors[model_index], linewidth=1, alpha = 0.7)
        plt.fill_between(x, y-dataY+((yMin-y)-(dataY_err))/2, y-dataY+((yMax-y)+(dataY_err))/2, color=colors[model_index], alpha = 0.4)

    TitleText= r'Differnece in reflection plots with 68.2% confidence intervals of the best mode\nfor each model $\it{vs.}$ the data for the analysis of time slice '+str(Tseg)+'.\nModel is selected as the highest evidence model for the time slice\nwith a '+OUTPUT.ModalityLabel+' clustering outcome.'

    plt.xlabel('Q / \u00C5$^{-1}$', fontsize= 14)
    plt.ylabel(r'log($R_{Mode\,x}$) - log($R_{Data}$)', fontsize = 14)
    plt.tick_params(axis='both', labelsize=12)
    plt.title(TitleText, fontsize=10)
    plt.xticks(np.arange(0.01, 0.08, 0.02))

    plt.legend(fancybox=False, labelcolor='k', frameon=False, markerscale=0, fontsize=10)
    
    OutDir=OutDirName+'/Graphs/TimeSegments/TimeSeg_'+str(Tseg)+'/'
    if not os.path.exists(OutDir):
        os.makedirs(OutDir)
    plt.savefig(OutDir+"TimeSeg_"+str(Tseg)+"_AllModelsBestModeREFDifferencePlots.png",dpi=dpi)
    plt.close(fig)
    del fig

def Run_Logz_Chi_Overview(RunObject, Echem_Exp_Name):
    zed=RunObject.zed
    OutDirName=RunObject.OutDirName
    RunNum= RunObject.RunNum
    StartTime=RunObject.EchemStart
    ChargeStart=RunObject.ChargeStart
    ChargeStop=RunObject.ChargeStop
    RunCode=RunObject.RunCode
    Time_List = []
    chosenLogz_List=[]
    chosenLogzerr_List=[]
    chosenChi2_List=[]
    logz_List=[[] for i in range(len(RunObject.Tslice_LS[0].Outputs))]
    logzerr_List=[[] for i in range(len(RunObject.Tslice_LS[0].Outputs))]
    Chi2_List=[[] for i in range(len(RunObject.Tslice_LS[0].Outputs))]
    for tseg, Tslice in enumerate(RunObject.Tslice_LS):
        Time_List.append(Tslice.Time)
        chosenIdx = Tslice.Idx
        chosenLogz_List.append(Tslice.Outputs[chosenIdx].Logz[0])
        chosenLogzerr_List.append(Tslice.Outputs[chosenIdx].Logz[1])
        chosenChi2_List.append(Tslice.Outputs[chosenIdx].ModeList[0].Chi.Median_CI_err)
        for idx, output in enumerate(Tslice.Outputs):
            logz_List[idx].append(output.Logz[0])
            logzerr_List[idx].append(output.Logz[1])
            Chi2_List[idx].append(output.ModeList[0].Chi.Median_CI_err)
    Time_ARR= (np.array(Time_List)-ChargeStart-StartTime)/60**2
    Tslice_LS_Len=len(RunObject.Tslice_LS)
    layerLen=len(RunObject.Tslice_LS[0].ObjectiveT)
    cmap2 = plt.cm.get_cmap("autumn")
    cmap2 = truncate_colormap(cmap2,minval=0.25, maxval=Tslice_LS_Len/layerLen, n=-1)
    colors2=[cmap2(i / (Tslice_LS_Len - 1)) for i in range(Tslice_LS_Len)]

    fig = plt.figure(figsize=[8.3, 11.7])
    TitleText= Echem_Exp_Name+'\nSummary of Logz and \u03C7$^2$ for each reflectivity curve from analysis run '+str(RunNum)+r' $\it{vs}$ time acquired during experiment'
    fig.suptitle(TitleText, fontsize=16, wrap=True, y=0.95)

    gs = gridspec.GridSpec(3, 1, height_ratios=[1., .5, 0.5], hspace=0)

    ax0 = fig.add_subplot(gs[0])
    ax1 = fig.add_subplot(gs[1], sharex=ax0)
    ax2 = fig.add_subplot(gs[2], sharex=ax0)
    ax0.tick_params(axis='x', bottom=False, labelbottom=False)
    ax1.tick_params(axis='x', bottom=False, labelbottom=False)


    ax0.plot(Time_ARR, chosenLogz_List, color='darkturquoise', label='Log(Evidence) of selected model')
    ax0.set_ylabel('Log(Evidence)', color='darkturquoise', fontsize=16)
    ax0.tick_params('y', colors='darkturquoise', labelsize=14)
    ax0.set_xlim(np.min(Time_ARR)-0.2,np.max(Time_ARR)+2)
    ax0.set_ylim(min(chosenLogz_List)-(0.15*(max(chosenLogz_List)-min(chosenLogz_List))),max(chosenLogz_List)+(0.15*(max(chosenLogz_List)-min(chosenLogz_List))))

    # Create the second y-axis
    ax0_1 = ax0.twinx()

    # Plot the second line
    ax0_1.plot(Time_ARR, chosenChi2_List, color='blueviolet', label='\u03C7$^2$ of selected model')
    ax0_1.set_ylabel('\u03C7$^2$', color='blueviolet', fontsize=16)
    ax0_1.tick_params('y', colors='blueviolet', labelsize=14)
    ax0_1.set_ylim(min(chosenChi2_List)-(0.15*(max(chosenChi2_List)-min(chosenChi2_List))),max(chosenChi2_List)+(0.15*(max(chosenChi2_List)-min(chosenChi2_List))))

    # Add legends and title
    ax0.legend(loc='upper right', fancybox=False,  frameon=False, fontsize=12)
    ax0_1.legend(loc='lower right', fancybox=False,  frameon=False, fontsize=12)
#     plt.title('Logz and \u03C7$^2$ for each time slice modelled')

    # Logz Plot
    for idx in range(len(logz_List)):
        ax1.plot(Time_ARR, logz_List[idx], color=colors2[idx], label='Model '+str(idx+1))

    ax1.set_ylabel('Log(Evidence)', color='k', fontsize=14)
    ax1.tick_params('y', colors='k', labelsize=14)
    ax1.set_ylim(min(min(sublist) for sublist in logz_List)-(.1*(max(max(sublist) for sublist in logz_List)-min(min(sublist) for sublist in logz_List))),max(max(sublist) for sublist in logz_List)+(.1*(max(max(sublist) for sublist in logz_List)-min(min(sublist) for sublist in logz_List))))
    # ChiSqur Plot

    for idx in range(len(Chi2_List)):
        ax2.plot(Time_ARR, Chi2_List[idx], color=colors2[idx], label='Model '+str(idx+1))
    ax2.set_xlabel('Time / h', fontsize=16)
    ax2.set_ylabel('\u03C7$^2$', color='k', fontsize=16)
    ax2.tick_params('y', colors='k', labelsize=14)
    ax2.set_ylim(min(min(sublist) for sublist in Chi2_List)-(.1*(max(max(sublist) for sublist in Chi2_List)-min(min(sublist) for sublist in Chi2_List))),max(max(sublist) for sublist in Chi2_List)+(.1*(max(max(sublist) for sublist in Chi2_List)-min(min(sublist) for sublist in Chi2_List))))
    ax2.tick_params('x', colors='k', labelsize=14)

    ax1.legend(loc='center right', fancybox=False,  frameon=False, fontsize=12)
    ax2.legend(loc='center right', fancybox=False,  frameon=False,fontsize=12)
    plt.savefig(OutDirName+'Graphs/'+RunCode+"_Run"+str(RunNum)+"_All_Logz_ChiSqr.png",dpi=300, transparent=True)
    plt.close(fig)
    del fig


'''
Clean Graphing Scripts

'''
def Get_Selected_SLDpickel(CleanModelObj, ROOT_DIR):
    lowCI_SLD=CleanModelObj.OverallAnalysis.SLDs[-1].LowerCI[350:]
    Median_SLD=CleanModelObj.OverallAnalysis.SLDs[-1].Median[350:]
    hiCI_SLD=CleanModelObj.OverallAnalysis.SLDs[-1].UpperCI[350:]
    SLDsLS=[lowCI_SLD,Median_SLD,hiCI_SLD]
    RunCode=CleanModelObj.RunCode
    filename=ROOT_DIR+'Initial_SLDs/'+RunCode+'_initSLD.p'
    pickle.dump(SLDsLS, open(filename,'wb'))
    print(filename)


def Clean_SLD_Plts_Best(PickleOBJs, dpi, Return_Graphs, OutDirName,best_idx):
    cmap = mpl.colormaps["YlOrRd_r"]
    cmap = truncate_colormap(cmap,minval=0, maxval=.75, n=len(PickleOBJs))
    colors = [cmap(i / (len(PickleOBJs) - 1)) for i in range(len(PickleOBJs))]
    Contrasts=PickleOBJs[0].Contrast_Names
    # Tslice needs to be updated with zed 
    # x=T_slice.zed
    x = PickleOBJs[0].Zed
    fig, axs = plt.subplots(
        len(PickleOBJs[0].Contrast_Names), 1, 
        sharex=True,
        figsize=(8, 16), 
        gridspec_kw={'hspace': 0.05} # Set vertical spacing (height space) to zero
    )
    Model_Object=PickleOBJs[best_idx]
    Mode = Model_Object.OverallAnalysis
    for i in range(len(Model_Object.Contrast_Names)):
        y=Mode.SLDs[i].Median
        yMin=Mode.SLDs[i].LowerCI
        yMax=Mode.SLDs[i].UpperCI
        axs[i].plot(x,y, color=colors[best_idx], linewidth=2.5, alpha = 0.8, label='Model ' +Model_Object.Model_name +' - Selected Model' )
        axs[i].plot(x,yMin, color=colors[best_idx], linewidth=.6, alpha = 0.7)
        axs[i].plot(x,yMax, color=colors[best_idx], linewidth=.6, alpha = 0.7)
        axs[i].fill_between(x, yMin, yMax, color=colors[best_idx], alpha = 0.4)

    for i, ax in enumerate(axs):
        ax.set_ylabel(r'SLD / $10^{-6} \AA^{-2}$', fontsize = 14)
        ax.tick_params(axis='y', labelsize=12)
        ax.text(
            x=0.95,
            y=0.05,
            s=Contrasts[i], # The text string
            fontsize=10,
            color='k',
            ha='right',          # Horizontal Alignment: right-justifies the text at x=0.95
            va='bottom',         # Vertical Alignment: bottom-justifies the text at y=0.05
            transform=ax.transAxes # Key: use normalized subplot coordinates
        )
        if ax==axs[0]:
            ax.legend(fancybox=False, labelcolor='k', frameon=False, markerscale=0, fontsize=6, labelspacing=.2,loc='upper right')
        if ax == axs[-1]:
            ax.set_xlabel(r'Distance from Substrate / $\AA$', fontsize= 14)
            ax.tick_params(axis='x', labelsize=12)

    TitleText= 'SLD profiles with 68.2% confidence intervals of \nthe best model for each contrast of the clean surface.'
    axs[0].set_title(TitleText, fontsize=12)
    if Return_Graphs == 'Show':
        plt.show()
    elif Return_Graphs == 'Save':
        OutDir=OutDirName+'/Graphs/'
        if not os.path.exists(OutDir):
            os.makedirs(OutDir)
        plt.savefig(OutDir+'Clean_Best_SLDs_Model.png', dpi=dpi)
    plt.close(fig)
    del fig
    

def csv_export_BFs(PickleOBJs, OutDirName):
    best_idx, LnBFs, LnBFerrs = GetBFs_Clean(PickleOBJs)
    names=[a.Model_name for a in PickleOBJs]
    Outcomes = []
    for i, (BF, BFerr) in enumerate(zip(LnBFs,LnBFerrs)):
        Outcomes.append(Get_log_Bayes_Factor_Outcome_String_Table(i, best_idx, BF, BFerr))
    OutArr=np.array(list(zip(names,LnBFs,LnBFerrs,Outcomes)))
    column_names= ['Model Names', 'Ln BF', 'Ln BF error', 'Outcome']
    OutDf=  pd.DataFrame(
            OutArr, 
            columns=column_names 
        )
    OutDf.to_csv(OutDirName+'/Graphs/BF_Comparison.csv', index=False)
    return best_idx
    
def get_sort_key(filepath):
    """
    Extracts the numerical index from the file path for sorting.
    Example: '...F_Test_CleanClustering7_10.p' -> 10
    """
    # 1. Get the filename from the full path (e.g., 'F_Test_CleanClustering7_10.p')
    filename = os.path.basename(filepath)
    
    # 2. Remove the '.p' extension (e.g., 'F_Test_CleanClustering7_10')
    name_without_ext = filename.rsplit('.', 1)[0]
    
    # 3. Split by the underscore '_' and get the last element (the number string)
    #    e.g., ['F', 'Test', 'CleanClustering7', '10'] -> '10'
    number_string = name_without_ext.split('_')[-1]
    
    # 4. Convert to an integer for numerical comparison
    return int(number_string)


# GetBFs for all models in Dir (Corrected for numerical stability) using ln (natural log BF to avoid inf issues)
def GetBFs_Clean(Pickle_LS):
    """
    Calculate log-Bayes Factors for model comparison in clean surface analysis.
    
    Computes ln(BF) = ln(Z_max) - ln(Z_i) for all models relative to the
    highest evidence model. Propagates errors correctly and selects the
    simplest acceptable model using Occam's razor.
    
    Parameters
    ----------
    Pickle_LS : list of Clean_Model_Object_
        List of analyzed models, each containing:
        - Logz : [logz, logzerr] - log evidence and its error
        - Clean_Res : dynesty results with 'samples' attribute
    
    Returns
    -------
    tuple of (int, ndarray, ndarray)
        highest_evidence_idx : Index of selected best model (simplest acceptable)
        log_bayes_factors : ln(BF) values for all models (0 for best model)
        log_bf_errors : Errors in ln(BF) from error propagation
    
    Notes
    -----
    Mathematical formulation:
    - ln(BF_i) = ln(Z_max) - ln(Z_i)
    - σ_ln(BF) = √(σ²_ln(Z_max) + σ²_ln(Z_i))
    
    Selection criteria:
    1. Find highest evidence model
    2. Identify models with ln(BF) - σ_ln(BF) < ln(3) ≈ 1.1
    3. Among acceptable models, choose simplest (fewest parameters)
    
    The ln(3) threshold corresponds to "weak evidence" (Kass & Raftery, 1995).
    Models with BF < 3 are considered statistically equivalent.
    
    Prints diagnostic information:
    - Log evidence values and errors
    - Highest evidence model
    - Log Bayes Factors and their errors
    - List of acceptable models
    """
    if not Pickle_LS:
        print("Error: Input list is empty.")
        return -1

    logz = []
    logzerr = []
    
    # 1. Extract log Z and log Z errors
    for i, Obj in enumerate(Pickle_LS):
        # Ensure Logz attribute exists and is a list/tuple of length 2
        try:
            # Assuming Obj.Logz is [logZ, logZerr]
            logz.append(Obj.Logz[0])
            logzerr.append(Obj.Logz[1])
        except (AttributeError, IndexError):
            print(f"Error: Object at index {i} does not have a valid Logz attribute.")
            return -1 # Exit on error
            
    # Convert to numpy arrays for vectorized math
    logz = np.array(logz)
    logzerr = np.array(logzerr)

    # 2. Find highest evidence model
    highest_evidence_idx = np.argmax(logz)
    highest_evidence = logz[highest_evidence_idx]
    
    # 3. Calculate Log-Bayes Factors (ln BF)
    # ln BF = ln(Z_max) - ln(Z_i)
    # The best model has ln BF = 0. Worse models have positive ln BF.
    log_bayes_factors = highest_evidence - logz

    # 4. Calculate Log-Bayes Factor Errors (Error Propagation)
    # Error propagation: delta(ln BF)^2 = delta(ln Z_max)^2 + delta(ln Z_i)^2
    log_bf_errors = np.sqrt(
        logzerr[highest_evidence_idx]**2 + logzerr**2
    )
    
    # Output for debugging and inspection
    print(f"Log Z: {logz}")
    print(f"Log Z Errors: {logzerr}")
    print(f"Highest Evidence Index: {highest_evidence_idx} (ln Z = {highest_evidence:.3f})")
    print("-" * 40)
    print(f"Log Bayes Factors (ln BF): {log_bayes_factors}")
    print(f"Log BF Errors (d_ln BF): {log_bf_errors}")
    
    # --- 5. Determine the simplest acceptable model ---
    
    # The threshold for acceptance (ln(BF) < ln(3))
    # ln(3) is a common threshold for 'weak evidence' (Kass & Raftery, 1995).
    # bf < 3 is equivalent to ln(bf) < ln(3) approx 1.1
    ln_bf_threshold = np.log(3.0) 
    
    # We are looking for models where: ln(BF_i) - d(ln BF_i) < ln(3)
    # This is slightly conservative, asking if the evidence is likely below 3.
    acceptable_model_indices = []
    
    for idx, (ln_bf, d_ln_bf) in enumerate(zip(log_bayes_factors, log_bf_errors)):
        # Calculate the lower bound of the ln BF
        lower_bound_ln_bf = ln_bf - d_ln_bf
        
        # We only care about models that are not the highest evidence model
        # The highest evidence model always passes (ln_bf = 0).
        if idx == highest_evidence_idx:
            acceptable_model_indices.append(idx)
            continue
        
        # If the lower bound is less than ln(3), the model is potentially acceptable.
        if lower_bound_ln_bf < ln_bf_threshold:
            acceptable_model_indices.append(idx)
            
    print(f"\nModels that are not significantly worse (ln BF < {ln_bf_threshold:.2f}): {acceptable_model_indices}")

    Obj_ndims=[]
    for idx, OBJ in enumerate(Pickle_LS):
        if idx in acceptable_model_indices:
            Obj_ndims.append(len(OBJ.Clean_Res['samples'][0]))
        else:
            Obj_ndims.append(1e10)

            
    highest_evidence_idx = Obj_ndims.index(min(Obj_ndims))

    return highest_evidence_idx, log_bayes_factors, log_bf_errors
    
def GetChis_Clean(Pickle_LS):
    """
    Gets Chi2 list for list of analysed models.
    """
    ChiLS_LS=[]
    for PICKLE in Pickle_LS:
        ChiLS=[]
        for Chi in PICKLE.OverallAnalysis.Chis:
            ChiLS.append(Chi.Median_CI_err)
        ChiLS_LS.append(ChiLS)
    return(ChiLS_LS) 
    
def Get_Model_Names(Pickle_LS):
    Names=[]
    for PICKLE in Pickle_LS:
        Names.append(PICKLE.Model_name)
    return Names

def format_axis(ax, label, data, color, title):
    ax.plot(categories, data, color=color, marker='o', linestyle='-')
    ax.set_ylabel(label)
    ax.set_title(title, loc='left', fontsize=12, pad=5)
    ax.grid(axis='y', linestyle=':', alpha=0.6)
    
    # AGGRESSIVE FIX: Force scientific notation on all Y-axes
    # This keeps the labels as short as possible.
    ax.ticklabel_format(axis='y', style='sci', scilimits=(0, 0))


def Get_log_Bayes_Factor_Outcome_String(BF, BFerr):
    if BF - BFerr < 1.1:
        return 'Anecdotal Evidence'
    elif BF - BFerr < 2.3:
        return  'Substantial Evidence'
    elif BF - BFerr < 3.4:
        return  'Strong Evidence'
    elif BF - BFerr < 4.6:
        return  'Very Strong Evidence'
    else:
        return  'Decisive Evidence'
        

def Plot_LogBF_Chi_Clean(PickleOBJs, dpi, Return_Graphs, OutDirName):
    highest_evidence_idx, log_bayes_factors, log_bf_errors = GetBFs_Clean(PickleOBJs)
    ChiLS_LS=GetChis_Clean(PickleOBJs)
    ChiLS_LS_Transposed = [list(row) for row in zip(*ChiLS_LS)]
    print(ChiLS_LS_Transposed)
    ModelNames= Get_Model_Names(PickleOBJs)
    Contrast_Names = PickleOBJs[0].Contrast_Names
    barWidth = .75/len(Contrast_Names)
    fig, (ax1, ax2) = plt.subplots(
        2, 1, 
        sharex=True,
        figsize=(8, 6), 
        gridspec_kw={'hspace': 0.05} # Set vertical spacing (height space) to zero
    )
    # log_bayes_factors = np.delete(log_bayes_factors, highest_evidence_idx, axis=None)
    # log_bf_errors = np.delete(log_bf_errors, highest_evidence_idx, axis=None)
    log_bayes_factors[highest_evidence_idx]=None
    log_bayes_factors[highest_evidence_idx]=None
    ax1.errorbar([r + len(Contrast_Names)*barWidth/2-barWidth/2 for r in range(len(ModelNames))], log_bayes_factors, yerr=log_bf_errors, fmt='o', linewidth=2, capsize=6, color='grey')
    # plt.setp(ax1.get_xticklabels(), visible=False)
    # ax1.set_xticks([]) 
    # ax1.set_xticklabels([])
    ax1.tick_params(
        axis='x',          # Target the X-axis
        which='both',      # Apply to both major and minor ticks
        length=0,          # Set the length of the tick marks to zero (hides them)
        labelbottom=False  # Hide the tick labels (text) at the bottom
    )
    ax1.set_ylabel('Ln(Bayes Factor)', fontweight ='bold', fontsize = 15) 
    ax1.set_ylim([0, None])
    locationLS_LS=[]
    for i, val in enumerate(Contrast_Names):
        if i ==0:
            locationLS_LS.append(np.arange(len(ChiLS_LS_Transposed[0])))
        else:
            locationLS_LS.append([x + barWidth for x in locationLS_LS[-1]])
    
    
    for i, locationLS in enumerate(locationLS_LS):
        ax2.bar(locationLS, ChiLS_LS_Transposed[i], width = barWidth, edgecolor ='grey', label =Contrast_Names[i] )
    
    ax2.set_xlabel('Model Name', fontweight ='bold', fontsize = 15) 
    ax2.set_ylabel('\u03C7$^2$', fontweight ='bold', fontsize = 15) 
    ax2.set_xticks([r + len(Contrast_Names)*barWidth/2-barWidth/2 for r in range(len(ModelNames))],ModelNames)
    ax2.legend(frameon=False)
    
    ax1.text(
        x=highest_evidence_idx + len(Contrast_Names)*barWidth/2-barWidth/2,  # The data X-coordinate where the text should appear
        y=.1*max(log_bayes_factors),                  # Y-position (0.5 means center of the Y-axis)
        s="Selected Model",   # The text content
        rotation=90,            # Rotate 90 degrees (vertical)
        fontsize=14,
        color='k',
        fontweight='bold',
        alpha=0.7
    )
    
    TitleText= 'Ln(Bayes Factor) and \u03C7$^2$ for all models and all contrasts for the clean surface.'
    ax1.set_title(TitleText, fontsize=12)
    if Return_Graphs == 'Show':
        plt.show()
    elif Return_Graphs == 'Save':
        OutDir=OutDirName+'Graphs/'
        if not os.path.exists(OutDir):
            os.makedirs(OutDir)
        plt.savefig(OutDir+'Clean_Chi_BFs.png', dpi=dpi)
    plt.close(fig)
    del fig
    
def Clean_SLD_Plts_Overall(PickleOBJs, dpi, Return_Graphs, OutDirName):
    maxIndex, log_bayes_factors, log_bf_errors = GetBFs_Clean(PickleOBJs)
    Best_logz, Best_logzerr = PickleOBJs[maxIndex].Logz
    cmap = mpl.colormaps["YlOrRd_r"]
    cmap = truncate_colormap(cmap,minval=0, maxval=.75, n=len(PickleOBJs))
    colors = [cmap(i / (len(PickleOBJs) - 1)) for i in range(len(PickleOBJs))]
    Contrasts=PickleOBJs[0].Contrast_Names
    x = PickleOBJs[0].Zed
    fig, axs = plt.subplots(
        len(PickleOBJs[0].Contrast_Names), 1, 
        sharex=True,
        figsize=(8, 16), 
        gridspec_kw={'hspace': 0.05} # Set vertical spacing (height space) to zero
    )
    for model_index, Model_Object in enumerate(PickleOBJs):
        ModesFound=Model_Object.NumberOfModes 
        logz, logzerr = Model_Object.Logz
        logBF, logBFerr= log_bayes_factors[model_index], log_bf_errors[model_index]
        BFoutcome = Get_log_Bayes_Factor_Outcome_String(logBF, logBFerr)
        Mode = Model_Object.OverallAnalysis
        for i in range(len(Model_Object.Contrast_Names)):
            y=Mode.SLDs[i].Median
            yMin=Mode.SLDs[i].LowerCI
            yMax=Mode.SLDs[i].UpperCI
            if model_index==maxIndex:
                axs[i].plot(x,y, color=colors[model_index], linewidth=2.5, alpha = 0.8, label='Model ' +Model_Object.Model_name +' - Selected Model' )
            else:
                axs[i].plot(x,y, color=colors[model_index], linewidth=2.5, alpha = 0.8, label='Model ' +Model_Object.Model_name +' - Ln Bayes Factor: '+ Get_Formatted_BF_value_string(logBF))
    
            axs[i].plot(x,yMin, color=colors[model_index], linewidth=.6, alpha = 0.7)
            axs[i].plot(x,yMax, color=colors[model_index], linewidth=.6, alpha = 0.7)
            axs[i].fill_between(x, yMin, yMax, color=colors[model_index], alpha = 0.4)

    for i, ax in enumerate(axs):
        ax.set_ylabel(r'SLD / $10^{-6} \AA^{-2}$', fontsize = 14)
        ax.tick_params(axis='y', labelsize=12)
        ax.text(
            x=0.95,
            y=0.05,
            s=Contrasts[i], # The text string
            fontsize=10,
            color='k',
            ha='right',          # Horizontal Alignment: right-justifies the text at x=0.95
            va='bottom',         # Vertical Alignment: bottom-justifies the text at y=0.05
            transform=ax.transAxes # Key: use normalized subplot coordinates
        )
        if ax==axs[0]:
            ax.legend(fancybox=False, labelcolor='k', frameon=False, markerscale=0, fontsize=6, labelspacing=.2,loc='upper right')
        if ax == axs[-1]:
            ax.set_xlabel(r'Distance from Substrate / $\AA$', fontsize= 14)
            ax.tick_params(axis='x', labelsize=12)

    TitleText= 'SLD profiles with 68.2% confidence intervals of best mode selected\nfor all models and all contrasts for the clean surface.'
    axs[0].set_title(TitleText, fontsize=12)
    if Return_Graphs == 'Show':
        plt.show()
    elif Return_Graphs == 'Save':
        OutDir=OutDirName+'/Graphs/'
        if not os.path.exists(OutDir):
            os.makedirs(OutDir)
        plt.savefig(OutDir+'Clean_SLDs_Model.png', dpi=dpi)
    plt.close(fig)
    del fig
    
def Clean_Ref_Plts_Overall(PickleOBJs, dpi, Return_Graphs, OutDirName):
    maxIndex, log_bayes_factors, log_bf_errors = GetBFs_Clean(PickleOBJs)
    Best_logz, Best_logzerr = PickleOBJs[maxIndex].Logz
    cmap = mpl.colormaps["YlOrRd_r"]
    cmap = truncate_colormap(cmap,minval=0, maxval=.75, n=len(PickleOBJs))
    colors = [cmap(i / (len(PickleOBJs) - 1)) for i in range(len(PickleOBJs))]
    Contrasts=PickleOBJs[0].Contrast_Names
    offset_per_curve=1
    fig, axs = plt.subplots(
        len(PickleOBJs[0].Contrast_Names), 1, 
        sharex=True,
        figsize=(8, 16), 
        gridspec_kw={'hspace': 0.05} # Set vertical spacing (height space) to zero
    )
    for model_index, Model_Object in enumerate(PickleOBJs):
        current_offset = model_index * offset_per_curve
        ModesFound=Model_Object.NumberOfModes 
        logz, logzerr = Model_Object.Logz
        logBF, logBFerr= log_bayes_factors[model_index], log_bf_errors[model_index]
        BFoutcome = Get_log_Bayes_Factor_Outcome_String(logBF, logBFerr)
        Mode = Model_Object.OverallAnalysis
        for i in range(len(Model_Object.Contrast_Names)):
            x = Mode.Refs[i].xVals
            obj=Model_Object.G_Objective.objectives[i]
            model=obj.model(obj.data.x, x_err=obj.data.x_err)
            dataY, dataY_err, model = obj._data_transform(model)
            dataY=dataY-current_offset
            axs[i].errorbar(x, dataY, yerr=dataY_err, color='k', linestyle='', barsabove=True, marker = 'o', markersize = 2)
            y=Mode.Refs[i].Median-current_offset
            yMin=Mode.Refs[i].LowerCI-current_offset
            yMax=Mode.Refs[i].UpperCI-current_offset
            if model_index==maxIndex:
                axs[i].plot(x,y, color=colors[model_index], linewidth=2.5, alpha = 0.8, label='Model ' +Model_Object.Model_name +' - \u03C7$^2$: '+str(int(Mode.Chis[i].Median))+' - Selected Model' )
            else:
                axs[i].plot(x,y, color=colors[model_index], linewidth=2.5, alpha = 0.8, label='Model ' +Model_Object.Model_name +' - \u03C7$^2$: '+str(int(Mode.Chis[i].Median)))

            axs[i].plot(x,yMin, color=colors[model_index], linewidth=.6, alpha = 0.7)
            axs[i].plot(x,yMax, color=colors[model_index], linewidth=.6, alpha = 0.7)
            axs[i].fill_between(x, yMin, yMax, color=colors[model_index], alpha = 0.4)

    for i, ax in enumerate(axs):
        ax.set_ylabel(r'log(R)', fontsize = 14)
        axs[i].set_yticks([])
        ax.text(
            x=0.1,
            y=0.10,
            s=Contrasts[i], # The text string
            fontsize=10,
            color='k',
            ha='left',          # Horizontal Alignment: right-justifies the text at x=0.95
            va='bottom',         # Vertical Alignment: bottom-justifies the text at y=0.05
            transform=ax.transAxes # Key: use normalized subplot coordinates
        )
        ax.legend(fancybox=False, labelcolor='k', frameon=False, markerscale=0, fontsize=6, labelspacing=0.2,ncol=2,loc='upper right')
        if ax == axs[-1]:
            ax.set_xlabel('Q /  \u00C5$^{-1}$', fontsize= 14)
            ax.tick_params(axis='x', labelsize=12)

    TitleText= 'Reflection profiles with 68.2% confidence intervals\nfor all models and all contrasts for the clean surface.'
    axs[0].set_title(TitleText, fontsize=12)
    if Return_Graphs == 'Show':
        plt.show()
    elif Return_Graphs == 'Save':
        OutDir=OutDirName+'/Graphs/'
        if not os.path.exists(OutDir):
            os.makedirs(OutDir)
        plt.savefig(OutDir+'Clean_Refs_Model.png', dpi=dpi)
    plt.close(fig)
    del fig
    
# make Excel of Model Parameters
def Get_Formatted_Par_Name(Formatted_Names, Parameters, Contrasts):
    scale_count=0
    bkg_count=0
    for Parameter in Parameters:
        if 'shared' in Parameter:
            Formatted_Names.append('Surface RMS Roughness / Å')
        elif 'rough' in Parameter:
            Formatted_Names.append(Parameter.split()[0]+' RMS Roughness / Å')
        elif 'thick' in Parameter:
            Formatted_Names.append(Parameter.split()[0]+' Thickness / Å')
        elif 'sld' in Parameter:
            if 'isld' in Parameter:
                Formatted_Names.append(Parameter.split()[0]+' iSLD / 10⁻⁶ Å⁻²')
            else:
                Formatted_Names.append(Parameter.split()[0]+' SLD / 10⁻⁶ Å⁻²')
        elif 'scale' in Parameter:
            Formatted_Names.append(Contrasts[scale_count]+' Scale Factor')
            scale_count+=1
        elif 'bkg' in Parameter:
            Formatted_Names.append(Contrasts[bkg_count]+' Background / R')
            bkg_count+=1
        else:
            Formatted_Names.append(Parameter)
    return (Formatted_Names)

def Get_Pars_Df(Clean_Model_Obj):
    G_OBJ=Clean_Model_Obj.G_Objective
    Var_P_Out=Clean_Model_Obj.OverallAnalysis.Par
    Contrast_Names=Clean_Model_Obj.Contrast_Names
    Formatted_Names=[]
    UniquePNames=[]
    for p in G_OBJ.parameters.flattened(unique=True):
        UniquePNames.append(p.name)
    Get_Formatted_Par_Name(Formatted_Names, UniquePNames, Contrast_Names)
    Names=[]
    Varied=[]
    Set_Value=[]
    Lower_Bound=[]
    Upper_Bound=[]
    Median_Value=[]
    Lower_CI=[]
    Upper_CI=[]
    Best_Value=[]
    Mean_Value=[]
    SD_Value=[]
    var_Idx=0
    for i, p in enumerate(G_OBJ.parameters.flattened(unique=True)):
        if p.vary==True:
            Names.append(Formatted_Names[i])
            Varied.append(str(p.vary))
            Set_Value.append('-')
            Lower_Bound.append(f"{p.bounds._lb:.4g}")
            Upper_Bound.append(f"{p.bounds._ub:.4g}")
            Median_Value.append(f"{float(Var_P_Out.Median[var_Idx]):.4g}")
            Lower_CI.append(f"{float(Var_P_Out.LowerCI[var_Idx]):.4g}")
            Upper_CI.append(f"{float(Var_P_Out.UpperCI[var_Idx]):.4g}")
            Best_Value.append(f"{float(Var_P_Out.Best[var_Idx]):.4g}")
            Mean_Value.append(f"{float(Var_P_Out.Wt_Mean[var_Idx]):.4g}")
            SD_Value.append(f"{float(Var_P_Out.Wt_StdDev[var_Idx]):.4g}")
            var_Idx+=1
        elif p.vary==False:
            if 'dq' not in p.name and 'offset' not in p.name:
                Names.append(Formatted_Names[i])
                Varied.append(str(p.vary))
                Set_Value.append(f"{float(p.value):.4g}")
                Lower_Bound.append('-')
                Upper_Bound.append('-')
                Median_Value.append('-')
                Lower_CI.append('-')
                Upper_CI.append('-')
                Best_Value.append('-')
                Mean_Value.append('-')
                SD_Value.append('-')
    column_data_map = {
    'Parameter':Names,
    'Varied':Varied,
    'Fixed Value':Set_Value,
    'Lower Bound':Lower_Bound,
    'Upper Bound':Upper_Bound,
    'Median Value':Median_Value,
    'Lower Confidence Interval':Lower_CI,
    'Upper Confidence Interval':Upper_CI,
    'Best Value':Best_Value,
    'Mean Value':Mean_Value,
    'Standard Deviation':SD_Value
    }
    df = pd.DataFrame(column_data_map)
    return(df)

def make_Par_Excel_Tables(PickleOBJs, OutDirName):
    excel_file_name=OutDirName+'Graphs/Clean_Models_Parameters_'+PickleOBJs[0].RunCode+'.xlsx'
    df_ls=[]
    for ModelObj in PickleOBJs:
        t_df=Get_Pars_Df(ModelObj)
        df_ls.append((ModelObj.Model_name,t_df))
    sheets_map = {sheet_name: df_object for sheet_name, df_object in df_ls}
    try:
        with pd.ExcelWriter(excel_file_name, engine='openpyxl') as writer:
            
            for sheet_name, df in sheets_map.items():
                # Write each DataFrame to its designated sheet
                # index=False prevents writing the Pandas row index number to Excel
                df.to_excel(writer, sheet_name=sheet_name, index=False)
                print(f"  -> Sheet '{sheet_name}' written successfully.")
                
        print("\nExport Complete! Your Excel file is ready.")
        
    except ImportError:
        print("\nERROR: You need to install the 'openpyxl' engine for Pandas.")
        print("Please run: pip install openpyxl")
    except Exception as e:
        print(f"\nAn error occurred during file writing: {e}")


def Get_log_Bayes_Factor_Outcome_String_Table(idx, best_idx, BF, BFerr):
    if idx == best_idx:
        return 'Selected Model'
    elif BF - BFerr < 1.1:
        return 'Anecdotal Evidence'
    elif BF - BFerr < 2.3:
        return  'Substantial Evidence'
    elif BF - BFerr < 3.4:
        return  'Strong Evidence'
    elif BF - BFerr < 4.6:
        return  'Very Strong Evidence'
    else:
        return  'Decisive Evidence'
        
def _make_subplots(nx, ny, xsize, ysize):
    fig, axes = plt.subplots(nx, ny, figsize=(xsize, ysize))
    axes = np.asarray(axes).reshape(nx, ny)
    return fig, axes

def Clean_Overall_Corner_Plot_PNG(Model_Obj, dpi, Return_Graphs, OutDirName):
    SmoothFactor=0.02
    ALPHA=0.005
    # Extract all weighted samples.
    samples=Model_Obj.OverallAnalysis.SampleArray.T
    Contrasts=Model_Obj.Contrast_Names

    # Determine plotting bounds.
    span=[]
    for parmeterValues in samples:
        span.append((np.min(parmeterValues), np.max(parmeterValues)))
    # Slice samples based on provided `dims`.
    ndim, nsamps = samples.shape

    # get quantiles for best modes
    MODE=Model_Obj.OverallAnalysis
    ParameterQuantileValues = np.array([MODE.Par.LowerCI, MODE.Par.Median, MODE.Par.UpperCI]).T.astype(float)
    sf = ScalarFormatter(useMathText=False)
    Scientific_formatter = ticker.FormatStrFormatter('%.1e')

    
    # Set labels
    Parameters_List =MODE.Par.Names
    Parameter_Labels=[]
    scale_count=0
    bkg_count=0
    for Parameter in Parameters_List:
        if 'shared' in Parameter:
            Parameter_Labels.append(r'Surface RMS Roughness / $\AA$')
        elif 'rough' in Parameter:
            Parameter_Labels.append(Parameter.split()[0]+r' RMS Roughness / $\AA$')
        elif 'thick' in Parameter:
            Parameter_Labels.append(Parameter.split()[0]+r' Thickness / $\AA$')
        elif 'sld' in Parameter:
            Parameter_Labels.append(Parameter.split()[0]+r' SLD / $10^{-6} \AA^{-2}$')
        elif 'scale' in Parameter:
            Parameter_Labels.append(Contrasts[scale_count]+' Scale Factor')
            scale_count+=1
        elif 'bkg' in Parameter:
            Parameter_Labels.append(Contrasts[bkg_count]+' Background / R')
            bkg_count+=1
        else:
            Parameter_Labels.append(Parameter)

    labels = Parameter_Labels
    # Smoothing for density plots
    smooth = [SmoothFactor for i in range(ndim)]
    
    # Setup axis layout (from `corner.py`).
    factor = 2.0  # size of side of one panel
    lbdim = 0.5 * factor  # size of left/bottom margin
    # trdim = 0.5*factor # size of top/right margin
    trdim = 0.5*factor + 0.05 * factor * (ndim-5)  # size of top/right margin
    whspace = 0.05  # size of width/height margin
    plotdim = factor * ndim + factor * (ndim - 1.) * whspace  # plot size
    dim = lbdim + plotdim + trdim  # total size
    
    # Initialize figure.
    fig, axes = _make_subplots(ndim, ndim, dim, dim)
    
    # Format figure.
    lb = lbdim / dim
    tr = (lbdim + plotdim) / dim
    fig.subplots_adjust(left=lb,
                        bottom=lb,
                        right=tr,
                        top=tr,
                        wspace=whspace,
                        hspace=whspace)
    
    Basefontsize=10
    scale_fontsize=Basefontsize*(plotdim/8)
    # Plotting.
    for i in range(ndim):
        ax = axes[i, i]
    
        # Plot the 1-D marginalized posteriors.
    
        # Setup axes
        ax.set_xlim(span[i])
        ax.xaxis.set_major_locator(MaxNLocator(5, prune="lower"))
        ax.yaxis.set_major_locator(NullLocator())
        # Label axes.
        ax.xaxis.set_major_formatter(sf)
        if i < ndim - 1:
            ax.set_xticklabels([])
        else:
            rotate_ticks(ax, 'x')
            ax.set_xlabel(labels[i])
            # ax.set_xlabel(labels[i], **label_kwargs)
            ax.xaxis.set_label_coords(0.5, -0.3)
        # Generate distribution.
        sx = smooth[i]
        # Oversample the data relative to the
        # smoothing filter by a factor of 10, then use a Gaussian
        # filter to smooth the results.
        bins = int(round(10. / sx))
        x=MODE.SampleArray.T[i]
        n, b = np.histogram(x,
                            bins=bins,
                            range=np.sort(span[i]))
        n = norm_kde(n, 10.)
        b0 = 0.5 * (b[1:] + b[:-1])
        n, b, _ = ax.hist(b0,
                          bins=b,
                          weights=n,
                          range=np.sort(span[i]),
                          color='k',
                          alpha=0.25
                         )
        # Plot quantiles.
        ax.set_ylim([0., max(n) * 1.05])
        # Plot quantiles.
        qs = ParameterQuantileValues[i]
        for q in qs:
            ax.axvline(q, lw=2, ls="dashed", color='k')
        # Set titles.
        ql, qm, qh = qs
        q_minus, q_plus = qm - ql, qh - qm
        if qm < 1e-3:
            fmt = "{{0:{0}}}".format('.1e').format
        else:
            fmt = "{{0:{0}}}".format('.2f').format
        title = r"${{{0}}}_{{-{1}}}^{{+{2}}}$"
        title = title.format(fmt(qm), fmt(q_minus), fmt(q_plus))
        title = "{0}\n{1}".format(labels[i], title)
        ax.set_title(title, fontsize=Basefontsize)

        for j in range(ndim):
            if ndim == 1:
                ax = axes
            else:
                ax = axes[i, j]
    
            # Plot the 2-D marginalized posteriors.
    
            # Setup axes.
            if j > i:
                ax.set_frame_on(False)
                ax.set_xticks([])
                ax.set_yticks([])
                continue
            elif j == i:
                continue
    
            ax.xaxis.set_major_locator(
                MaxNLocator(5, prune="lower"))
            ax.yaxis.set_major_locator(
                MaxNLocator(5, prune="lower"))
            # Label axes.
            ax.xaxis.set_major_formatter(sf)
            ax.yaxis.set_major_formatter(sf)
            if i < ndim - 1:
                ax.set_xticklabels([])
            else:
                rotate_ticks(ax, 'x')
                ax.set_xlabel(labels[j])
                if abs(ParameterQuantileValues[j][1]) < 1e-3:
                    ax.xaxis.set_major_formatter(Scientific_formatter)        
                # ax.set_xlabel(labels[j], **label_kwargs)
                ax.xaxis.set_label_coords(0.5, -0.3)
            if j > 0:
                ax.set_yticklabels([])
            else:
                rotate_ticks(ax, 'y')
                ax.set_ylabel(labels[i])
                if abs(ParameterQuantileValues[i][1]) < 1e-3:
                    ax.yaxis.set_major_formatter(Scientific_formatter)        
                # ax.set_ylabel(labels[i], **label_kwargs)
                ax.yaxis.set_label_coords(-0.3, 0.5)
            x=MODE.SampleArray.T[j]
            y=MODE.SampleArray.T[i]
            ax.scatter(x, y, s=1, color='k', alpha=.05)
            SPAN=[span[j], span[i]]
            ax.set_xlim(SPAN[0])
            ax.set_ylim(SPAN[1])
    
    titleText="Corner plot depicting posterior distribution of clean model "+Model_Obj.Model_name+"."
    fig.suptitle(titleText, wrap=True, fontsize=scale_fontsize*.8)

    if Return_Graphs == 'Show':
        plt.show()
    elif Return_Graphs == 'Save':
        OutDir=OutDirName+'/Graphs/'
        if not os.path.exists(OutDir):
            os.makedirs(OutDir)
        plt.savefig(OutDir+'Clean_Corner_Model_'+Model_Obj.Model_name+".png", dpi=dpi)
    plt.close(fig)
    del fig

