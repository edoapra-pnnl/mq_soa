#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue May 25 16:17:58 2021

@author: amity
"""

from CGRtools.files import *
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import Draw
from rdkit.Chem.Draw import DrawingOptions
from rdkit.Chem.Draw.MolDrawing import MolDrawing, DrawingOptions
from rdkit.Chem.Descriptors import ExactMolWt
import mdtraj as md
import os, math, re, sys, io, subprocess, time
from IPython.display import display
import pandas as pd
from rdkit.Chem import PandasTools
# imports for xyz2mol
#from collections import defaultdict
import numpy as np
import networkx as nx
import copy
import itertools

#with XYZRead('hgag-f1959.xyz') as f:
#    xyz = next(f)
#print(xyz)
#smilestr = str(xyz)

#m = Chem.MolFromSmiles('C[C@@H]1[NH+]=C(CN)OC1=O.NCC(=O)O')
#AllChem.Compute2DCoords(m)
#Draw.MolToFile(m, "test.png")
t0= time.time()
fo = open("tdump1.dat", "w")
ferr = open("tdump1-err.dat", "w")
print("Time elapsed to open files: ", "%10.4f"% (time.time() - t0)) 
t0= time.time()

t = md.load_xyz('hgag.xyz',top='hgag.pdb')
print("Time elapsed to load xyz: ", "%10.4f"% (time.time() - t0)) 

tp = t.slice(1)

for i in range(len(t)):
    try:
        #tp = t[-1::] # last frame
        t0= time.time()
        tp = t.slice(i)
        print("Time elapsed0: ", "%10.4f"% (time.time() - t0)) 
        t0= time.time()
        #print(tp)
        #print(t.xyz[-1,:,:])
        #print(tp.xyz[-1,:,:])
        tp.save_xyz('ftemp.xyz')
        cmd = "python3 ./xyz2mol/xyz2mol.py ftemp.xyz --charge 1 --use-huckel"
        print("Time elapsed1: ", "%10.4f"% (time.time() - t0)) 
        t0= time.time()
        smilestr = subprocess.check_output(cmd, shell=True)
        print("Time elapsed subproc: ", "%10.4f"% (time.time() - t0)) 
        t0= time.time()
        print(smilestr)
        smilestr = smilestr.decode('ascii')
        subsmistr = re.split("\n",smilestr)
        spl = re.split('\.', subsmistr[0])
        fo.write("{0} {1} ".format(i,subsmistr[0]))
        print(' frag ',i)
        fragcount = 0
        print("Time elapsed3: ", "%10.4f"% (time.time() - t0)) 
        t0= time.time()
        for j in range(len(spl)):
            if spl[j] != "[H+]":
                fragcount += 1
        fo.write("{0} ".format(fragcount))
        for j in range(len(spl)):
            m = Chem.MolFromSmiles(spl[j])
            #print(ExactMolWt(m))
            mw = ExactMolWt(m)
            fo.write("{0} ".format(mw))
            #AllChem.Compute2DCoords(m)
            #Draw.MolToFile(m, "ftest" + "-" + str(j) + ".png")
        fo.write("\n")
    except:
        ferr.write("Frame {0} has cannot be converted.\n".format(i))
#display('test-1.png')
fo.close()
print("Time elapsed10: ", "%10.4f"% (time.time() - t0)) 
t0= time.time()

