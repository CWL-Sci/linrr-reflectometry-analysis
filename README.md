# linrr-reflectometry-analysis
Modelling methodology for the analysis of time resolved nutron reflectance data.

Python scripts developed during my thesis for the semi-automated analysis of time-dependent neutron reflectance data collected from the a working electrode during the lithium-mediated nitrogen reduction reaction. The key features implemented:

Dynesty - dynamic nested sampling - to collect and compare evidence of different models

HDBSCAN/UMAP - sample clustering - to find the highest probability requin in a multi-modal posterior distribution. 

refnx - apply time dependence - through iterative analysis, a bias is applied from the SLD profile calculated (from the previous analysis run) from the time-adjacent datasets


Disclaimer:
The modelling scripts detailed here are not clean, well-constructed, or efficient; however, to the best of my knowledge, they are statistically sound. I would urge anyone who wishes to use ideas from this code to take inspiration from the scripts contained within without attempting to implement them in their entirety. This will likely lead to breaks in the fragile logic. With that being said, I will now explain in brief its functionality. 

The scripts can be run locally; however, the examples provided are how the scripts are implemented on a SLURM-operated cluster. All the necessary dependencies are found in the RequiredModules.txt in the utility folder.

The .txt files in the example scripts are written in bash and act to submit a job to the queue. The Clean_Clustered_Prep.py and Init0.py handle the construction of the refnx object (in the form of pickle files) to model the data with the required models, bounds, methods, datasets etc. The Run*.py and the Clean_Modelling_Multithread.py take care of the sampling and post-processing, including the clustering and collection of outcomes. Storing the info in the pickle objects. Clean_Outcomes.py and Graph*.py convert the outcomes stored in the saved pickle files to graphs or tables for easier observation.

The ArtificialData.ipynb contains the process of creating an artificial time-dependent neutron reflection dataset based on real-world experimental statistics derived from a direct beam measurement (PLP0057541.nx.hdf). 
