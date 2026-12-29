"""Frozen pilot design. No updates from the trial."""
import sys,os
sys.dont_write_bytecode=True
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
# Frozen pooled k4 of the four existing 100k-150k windows. No per-slot feedback.
CP=(3.4215623928143537,0.5849849021308499,1.0201344462762552,.001,64000.)
LAM=(-32.,-16.,0.,16.)
TARGET=LAM.index(0.)
ATTEMPTS=4*112640
