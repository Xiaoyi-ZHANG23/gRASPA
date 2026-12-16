import os
homedir=os.getcwd()
repodir=os.path.dirname(homedir)
# Binary to run. Defaults to the nvc++ (CUDA) build; override with
# GRASPA_BIN to validate another build, e.g. the HIP build on AMD GPUs:
#   GRASPA_BIN=.../src_clean/hip_main.x python run_designated_folders.py
bin = os.environ.get("GRASPA_BIN", f"{repodir}/src_clean/nvc_main.x")
basics = ['CO2-MFI', 'Methane-TMMC', 'Bae-Mixture', 'NU2000-pX-LinkerRotations', 'Tail-Correction']
ref_calc = ['Reference_NIST_SPCE/Box-1/', 'Reference_NIST_SPCE/Box-2/', 'Reference_NIST_SPCE/Box-3/', 'Reference_NIST_SPCE/Box-4/']
sims = []
sims.extend(basics); sims.extend(ref_calc)
#basics = ['NU2000-pX-LinkerRotations', 'Tail-Correction', 'CO2-MFI', 'Methane-TMMC', 'Bae-Mixture']
# Optional subset (used by tools/sweep_compare.sh for the surgical-OFF byte-identity gate):
#   GRASPA_FOLDERS="CO2-MFI Tail-Correction" python run_designated_folders.py
_subset = os.environ.get("GRASPA_FOLDERS")
if _subset: sims = _subset.split()
for direct in sims:
  os.chdir(f"{direct}")
  os.system(f"{bin} > output.txt")
  os.system("rm -r AllData FirstBead Lambda Movies Restart TMMC")
  os.chdir(f"{homedir}")
  print(f"Simulation {direct} has finished.\n")
