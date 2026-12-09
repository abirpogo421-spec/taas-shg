#!/bin/zsh
# QE 7.6 + Wannier90 3.1 (conda env qe). Each step logs to its .out file.
set -e
E=$HOME/mamba/envs/qe/bin
export OMP_NUM_THREADS=1
MPI="$E/mpirun -np 8"
date > timing.txt
${=MPI} $E/pw.x -nk 4 -in scf.in > scf.out;           echo "scf  $(date)" >> timing.txt
EF=$(grep "the Fermi energy is" scf.out | tail -1 | awk '{print $5}')
python3 - "$EF" <<'PY'
import sys; ef=float(sys.argv[1]); t=open("taas.win.template").read()
for k,v in {"FERMI_MINUS_8":ef-8,"FERMI_PLUS_8":ef+8,"FERMI_PLUS_1.5":ef+1.5}.items(): t=t.replace(k,f"{v:.4f}")
open("taas.win","w").write(t)
PY
${=MPI} $E/pw.x -nk 8 -in nscf.in > nscf.out;         echo "nscf $(date)" >> timing.txt
$E/wannier90.x -pp taas;                           echo "pp   $(date)" >> timing.txt
${=MPI} $E/pw2wannier90.x -in pw2wan.in > pw2wan.out; echo "p2w  $(date)" >> timing.txt
$E/wannier90.x taas;                               echo "w90  $(date)" >> timing.txt
rm -f tmp/taas.save/wfc*.hdf5
