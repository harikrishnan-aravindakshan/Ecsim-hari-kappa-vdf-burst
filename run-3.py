    #!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Mar 18 19:38:06 2025

@author: harikrishnanaravindakshan
"""

import os
import subprocess
import time
import datetime
import json
import signal
import sys
import re

# Configuration
kappa_values = [5,8, 20, 200]
base_path = "/Users/harikrishnanaravindakshan/Documents/Post-Doc-Work-Bochum/Low-Resolution-Simulation_Ecsim/OutputFiles-Kevin"
original_file = "DH6-newmaster-2-kappa.inp"
mpirun_path = "/Users/harikrishnanaravindakshan/local/mpich/bin/mpirun"
progress_file = os.path.join(base_path, "simulation_progress.json")  # Store in base_path
log_file = os.path.join(base_path, "simulation_log.txt")  # Store in base_path
cleanup_progress_file = True  # Set to True to delete progress file when all simulations complete


# Function to extract parameters from input file
def extract_parameters(file_content):
    params = {}
    
    # Extract dt
    dt_match = re.search(r'dt\s*=\s*([\d.e+-]+)', file_content, re.IGNORECASE)
    if dt_match:
        params['dt'] = dt_match.group(1)
    
    # Extract delta
    delta_match = re.search(r'delta\s*=\s*([\d.e+-]+)', file_content, re.IGNORECASE)
    if delta_match:
        params['delta'] = delta_match.group(1)
    
    # Extract nxc, nyc
    nxc_match = re.search(r'nxc\s*=\s*(\d+)', file_content, re.IGNORECASE)
    if nxc_match:
        params['nxc'] = nxc_match.group(1)
    
    nyc_match = re.search(r'nyc\s*=\s*(\d+)', file_content, re.IGNORECASE)
    if nyc_match:
        params['nyc'] = nyc_match.group(1)
    
    return params

# Function to log messages
def log_message(message):
    timestamp = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    log_entry = f"[{timestamp}] {message}"
    print(log_entry)
    with open(log_file, "a") as f:
        f.write(log_entry + "\n")

# Function to save progress
def save_progress(completed_kappas):
    with open(progress_file, "w") as f:
        json.dump({"completed": completed_kappas}, f)

# Function to load progress
def load_progress():
    # First try to load from JSON file
    if os.path.exists(progress_file):
        try:
            with open(progress_file, "r") as f:
                return json.load(f)["completed"]
        except (json.JSONDecodeError, KeyError) as e:
            log_message(f"Error reading progress file: {str(e)}. Attempting to reconstruct from log.")
    
    # Fallback: Parse the log file to find completed simulations
    completed = []
    if os.path.exists(log_file):
        with open(log_file, "r") as f:
            for line in f:
                # Look for successful completion messages
                if "Simulation for kappa =" in line and "completed successfully" in line:
                    # Extract kappa value using regex
                    match = re.search(r"kappa = (\d+)", line)
                    if match:
                        try:
                            kappa = int(match.group(1))
                            if kappa not in completed:
                                completed.append(kappa)
                        except ValueError:
                            pass
    
    log_message(f"Reconstructed progress: completed kappa values: {completed}")
    return completed

# Handle interruption gracefully
def signal_handler(sig, frame):
    log_message("Script interrupted by user. Progress saved.")
    sys.exit(0)

signal.signal(signal.SIGINT, signal_handler)

# Main execution
def main():
    # Create log file if it doesn't exist
    if not os.path.exists(log_file):
        with open(log_file, "w") as f:
            f.write("")
    
    # Load progress from previous runs
    completed_kappas = load_progress()
    log_message(f"Resuming from previous progress. Completed kappa values: {completed_kappas}")
    
    for kappa in kappa_values:
        # Skip if already completed
        if kappa in completed_kappas:
            log_message(f"Skipping kappa = {kappa} (already completed)")
            continue
        
        # Create directory for this kappa value
        output_dir = f"{base_path}/newmaster-2-kappa_{kappa}/run-1"
        os.makedirs(output_dir, exist_ok=True)
        
        # Create new input file name - SAVE IN OUTPUT DIRECTORY
        new_file_name = f"DH6-kappa_{kappa}.inp"
        new_file_path = os.path.join(output_dir, new_file_name)
        
        # Read the original file
        with open(original_file, 'r') as f:
            content = f.read()
        
        # Replace kappa values using regex
        content = re.sub(r'K_Kappa\s*=\s*\d+\s+\d+\s+\d+\s+\d+', 
                         f'K_Kappa         = {kappa}     {kappa}       {kappa}       {kappa}',
                         content)
        
        # Replace directory paths - THIS IS IMPORTANT
        # Replace references to OLD directory pattern with NEW directory pattern
        content = content.replace("/newmaster-2-kappa/run-1", 
                                 f"/newmaster-2-kappa_{kappa}/run-1")
        
        # Write the new input file TO THE OUTPUT DIRECTORY
        with open(new_file_path, 'w') as f:
            f.write(content)
        
        # Extract parameters
        params = extract_parameters(content)
        params['kappa'] = kappa  # Add kappa to parameters
        
        # Create simulation log file IN THE OUTPUT DIRECTORY
        sim_log_file = os.path.join(output_dir, f"simulation_kappa_{kappa}.log")
        
        # Log parameters
        param_log = f"Simulation parameters for kappa = {kappa}:\n"
        for key, value in params.items():
            param_log += f"  {key} = {value}\n"
        log_message(param_log)
        
        log_message(f"Created input file {new_file_path} with kappa = {kappa}")
        log_message(f"Created directory {output_dir}")
        
        # Run simulation for this kappa value
        start_time = datetime.datetime.now()
        log_message(f"Starting simulation for kappa = {kappa} at {start_time.strftime('%Y-%m-%d %H:%M:%S')}")
        
        try:
            # Write parameters to the simulation log file IN THE OUTPUT DIRECTORY
            with open(sim_log_file, "w") as sim_log:
                sim_log.write(f"Simulation for kappa = {kappa}\n")
                sim_log.write("Parameters:\n")
                for key, value in params.items():
                    sim_log.write(f"{key} = {value}\n")
                sim_log.write("\n--- Simulation Output ---\n\n")
            
            # Run the simulation FROM THE OUTPUT DIRECTORY
            current_dir = os.getcwd()
            os.chdir(output_dir)  # Change to output directory
            
            # Execute ECsim from output directory
            with open(sim_log_file, "a") as sim_log:
                # Use the correct path to ECsim executable - we need to go back to original directory
                ecsim_path = os.path.join(current_dir, "ECsim")
                process = subprocess.Popen(
                    [mpirun_path, "-n", "4", ecsim_path, new_file_name],
                    stdout=sim_log,
                    stderr=subprocess.STDOUT,
                    text=True
                )
                
                # Wait for the process to complete
                process.wait()
                
                # Return to original directory
                os.chdir(current_dir)
                
                # Check return code
                if process.returncode == 0:
                    end_time = datetime.datetime.now()
                    duration = end_time - start_time
                    log_message(f"Simulation for kappa = {kappa} completed successfully")
                    log_message(f"Duration: {duration}")
                    completed_kappas.append(kappa)
                    save_progress(completed_kappas)
                else:
                    log_message(f"Simulation for kappa = {kappa} failed with return code {process.returncode}")
                    log_message(f"Check {sim_log_file} for details")
                    
                    # Ask user what to do
                    user_input = input(f"Simulation for kappa = {kappa} failed. Continue with next? (y/n): ")
                    if user_input.lower() != 'y':
                        log_message("Stopping simulation sequence by user request")
                        return
                
        except Exception as e:
            log_message(f"Error running simulation for kappa = {kappa}: {str(e)}")
            continue_choice = input("Continue with next simulation? (y/n): ")
            if continue_choice.lower() != 'y':
                log_message("Stopping simulation sequence")
                return
    if cleanup_progress_file and os.path.exists(progress_file):
    os.remove(progress_file)
    log_message("Removed progress file as all simulations are complete")

    log_message("All simulations completed successfully!")

if __name__ == "__main__":
    main()
