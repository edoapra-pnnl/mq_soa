from https://www.rdkit.org/docs/Install.html

wget https://repo.anaconda.com/miniconda/Miniconda3-latest-MacOSX-x86_64.sh

eval "$(~/miniconda3/bin/conda shell.bash hook)"

conda create -c conda-forge -n my-rdkit-env rdkit

conda activate my-rdkit-env

cd scripts

git clone  https://github.com/jensengroup/xyz2mol

cd ../trajectories

python3 -m pip install CGRtools mdtraj  IPython pandas networkx --user


PYTHONPATH=`pwd`/../scripts/xyz2mol python3 ../scripts/molmod-x2m.py  hgag.xyz 
