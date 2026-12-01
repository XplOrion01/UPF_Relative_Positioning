"""
Run experiment B on all 20 fixed scenarios.   Usage:  python run_B.py
Writes the per-step data, the summary tables, summary.txt and all pictures into the folder  results/  next to this file.
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "common"))
import experiment

if __name__ == "__main__":
    experiment.run_experiment("B", HERE)
