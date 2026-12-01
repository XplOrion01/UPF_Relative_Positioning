"""Runs everything in order: A, B, C, then the comparison.   Usage:  python run_all.py     (about 1-2 minutes)"""
import os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
for script in ("A_all_256_particles/run_A.py", "B_weight_elimination/run_B.py", "C_fim_elimination/run_C.py", "D_comparison/compare_ABC.py"):
    print("\n>>>", script)
    subprocess.run([sys.executable, os.path.join(HERE, script)], check=True)
