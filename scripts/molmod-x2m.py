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
sys.path.append('./xyz2mol')
# imports for xyz2mol
#from collections import defaultdict
import xyz2mol as x2m

def count_frames(file,n):
    f  = open(file, 'r')
    count = len(f.readlines())
    f.close
    return int(count/(int(n) + 2))

def count_natoms(file):
    t0= time.time()
    f  = open(file, 'r')
    count = 0
    for line in f.readlines()[2:]:
        if len(line.split()) == 1:
            break
        count +=1
    f.close
#    print("Time elapsed to rline1: ", "%10.4f"% (time.time() - t0)) 
    return count

def compute_enn(natoms, xyz_coordinates, atoms):
    cau2ang = 0.529177249
    enn = 0.
    at_i = -1
    while at_i < natoms-1:
        at_i += 1
        at_j = at_i + 1
        while at_j < natoms:
            rij = math.sqrt((xyz_coordinates[at_i][0]-xyz_coordinates[at_j][0])**2 + (xyz_coordinates[at_i][1]-xyz_coordinates[at_j][1])**2 + (xyz_coordinates[at_i][2]-xyz_coordinates[at_j][2])**2 )
            # convert to a.u.
            rij = rij/cau2ang
            enn += atoms[at_i]*atoms[at_j]/rij
            at_j += 1
    return enn

#with XYZRead('hgag-f1959.xyz') as f:
#    xyz = next(f)
#print(xyz)
#smilestr = str(xyz)
#use_mdtraj=True
use_mdtraj=False
#m = Chem.MolFromSmiles('C[C@@H]1[NH+]=C(CN)OC1=O.NCC(=O)O')
#AllChem.Compute2DCoords(m)
#Draw.MolToFile(m, "test.png")
t0= time.time()
fo = open("tdump1.dat", "w")
ferr = open("tdump1-err.dat", "w")
#print("Time elapsed to open files: ", "%10.4f"% (time.time() - t0)) 
t0= time.time()
filexyz = sys.argv[1]
filepdb = 'hgag.pdb'
#t = md.load_xyz('hgag.xyz',top='hgag.pdb')
if use_mdtraj:
    t = md.load_xyz(filexyz,top=filepdb)
    tp = t.slice(1)
    nframes = range(len(t))
    print(' nframes: ',nframes)
else:
    natoms_in=count_natoms(filexyz)
    print(' natoms ',natoms_in)
    int_frames=count_frames(filexyz,natoms_in)
    print( ' int_frames: ',int_frames)
    nframes = range(int_frames)
    r_filexyz = open(filexyz, 'r')
    t0=time.time()
    content = r_filexyz.readlines()
#    print("Time elapsed to rline2: ", "%10.4f"% (time.time() - t0)) 
    r_filexyz.close
print( ' nframes: ',nframes)
#print("Time elapsed to load xyz: ", "%10.4f"% (time.time() - t0)) 
lenxyz=30
nline=0
t_loadxyz=0.
count=0
for i in nframes:
    try:
        #tp = t[-1::] # last frame
        t0= time.time()
#        print(' frame# ',i,' use_mdtraj ',use_mdtraj)
        if use_mdtraj:
            tp = t.slice(i)
            #print(tp)
            #print(t.xyz[-1,:,:])
            #print(tp.xyz[-1,:,:])
            tp.save_xyz('ftemp.xyz')
        else:
#            r_filexyz = open(filexyz, 'r', encoding='utf-8')
            w_filexyz = open('ftemp.xyz', 'w')
            w_filexyz.write(content[count])
            w_filexyz.write(content[count+1])
            count += 2
#            print ( ' lo ',count,' hi ',count+natoms_in)
#            while count < (natoms_in+3):

            for line_count in range(count, (count+natoms_in)):
#                print(' line_count ',line_count)
                fields=content[line_count].split()
                w_filexyz.write(str(fields[0] + " " + fields[1] + " " + fields[2] + " " + fields[3] + "\n"))
#                print(' count: ',line_count, fields[0] + " " + fields[1] + " " + fields[2] + " " + fields[3] + "\n")
            w_filexyz.flush()
            w_filexyz.close
            count += natoms_in
#            r_filexyz.close
#        print( ' saved xyz')
        t_loadxyz += time.time() - t0
#        print("Time elapsed generating ftemp.xyz: ", "%10.4f"% (time.time() - t0)) 
        atoms, charge, xyz_coordinates = x2m.read_xyz_file('ftemp.xyz')
        natoms = len(atoms)
#        print( ' natoms: ',natoms)
#        enn = compute_enn(natoms, xyz_coordinates, atoms)
#        print (' repulsion Energy ',enn, ' a.u. ')   
        t0= time.time()
        lhuckel=True
        mols=x2m.xyz2mol(atoms, xyz_coordinates,
        charge=1,
        use_graph=True,
        allow_charged_fragments=True,
        embed_chiral=True,
        use_huckel=lhuckel)
#        print("Time elapsed xy2mol: ", "%10.4f"% (time.time() - t0)) 
        t0= time.time()
    except:
        ferr.write("Frame {0} cannot be converted with Huckel={1}.\n".format(i,lhuckel ))
#        print(
#            type(e).__name__,          # TypeError
#            __file__,                  # /tmp/example.py
#            e.__traceback__.tb_lineno  # 2
#        )
        print (' trying xyz2mol without huckel ')
        try:
            lhuckel=False
            mols=x2m.xyz2mol(atoms, xyz_coordinates,
                             charge=1,
                             use_graph=True,
                             allow_charged_fragments=True,
                             embed_chiral=True,
                             use_huckel=lhuckel)
        except:
            ferr.write("Frame {0} cannot be converted with Huckel={1}.\n".format(i,lhuckel))
#null the rdkit mol object on failures            
            mols=0
#    print("Time elapsed xy2mol: ", "%10.4f"% (time.time() - t0)) 
    t0= time.time()
    try:
        for mol in mols:
            mol = Chem.RemoveHs(mol)
            smilestr = Chem.MolToSmiles(mol, isomericSmiles=True)
            m = Chem.MolFromSmiles(smilestr)
            smilestr = Chem.MolToSmiles(m, isomericSmiles=True)
#           print(smilestr)
        t0= time.time()
        print(smilestr)
        spl = re.split('\.', smilestr)
        fo.write("{0} {1} ".format(i,smilestr))
        fragcount = 0
#        print("Time elapsed3: ", "%10.4f"% (time.time() - t0)) 
        t0= time.time()
        for j in range(len(spl)):
            if spl[j] != "[H+]":
                fragcount += 1
        fo.write("{0} ".format(fragcount))
        print(' frame # ',i, ' fragcount = ', fragcount)
        for j in range(len(spl)):
            m = Chem.MolFromSmiles(spl[j])
            #print(ExactMolWt(m))
            mw = ExactMolWt(m)
            fo.write("{0} ".format(mw))
            #AllChem.Compute2DCoords(m)
            #Draw.MolToFile(m, "ftest" + "-" + str(j) + ".png")
        fo.write("\n")
    except:
        ferr.write("Frame {0} cannot be converted at all!!\n".format(i))
#display('test-1.png')
fo.close()
print("Time elapsed10: ", "%10.4f"% (time.time() - t0)) 
print("Aggregate Time elapsed generating ftemp.xyz: ", "%10.4f"% (t_loadxyz)) 
#print("Aggregate Time elapsed generating rlines: ", "%10.4f"% (t_rlines)) 


        
