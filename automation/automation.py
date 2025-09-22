import subprocess, os, sys, pathlib, json, time
sys.path.append('lib')
from write_data import *
from read_data import *
from generateInputFiles import *
from generateMaterial import *


# Load inputs from the JSON file
json_file_path = 'InputsCoGrowth.json'  # Adjust path if necessary
try:
    with open(json_file_path, 'r') as f:
        input_params = json.load(f)
except FileNotFoundError:
    print(f"JSON input file '{json_file_path}' not found.")
    sys.exit(1)
except json.JSONDecodeError:
    print(f"Error decoding JSON from the file '{json_file_path}'.")
    sys.exit(1)
    

# Extract folder names and folder to run in
out_dir_names = input_params.get('output_folder_names', [])
folder_to_run_in = input_params.get('folder_to_run_in')
files_to_modify = input_params.get('files_to_modify', {})
# Current working directory and output directory setup
current_dir = str(pathlib.Path().resolve())
output_directory = os.path.join(current_dir, "output")
os.makedirs(output_directory, exist_ok=True)
out_dir_paths = [os.path.join(output_directory, folder) for folder in out_dir_names]
# Define the path to the files
folder_directory = os.path.join(current_dir, "../tutorials/DislocationDynamics/periodicDomains", folder_to_run_in)
input_directory = os.path.join(folder_directory, "inputFiles")
mat_directory = os.path.join(current_dir, "../tutorials/DislocationDynamics/MaterialsLibrary/")
microstructure_directory = os.path.join(current_dir, "../tutorials/DislocationDynamics/MicrostructureLibrary/")
# Define the path to the executables
tools_directory= os.path.join(current_dir,"../build/tools/")
MicrostructureGenerator = os.path.join(tools_directory,"MicrostructureGenerator/")
DDomp = os.path.join(tools_directory,"DDomp/")


num_runs = len(out_dir_names)
print("You are running ",num_runs," simulations")
for k in range(num_runs):
    try:
        print(f"\n--- Preparing Simulation Run {k + 1} ---")
        print(f"Modifications being made for {out_dir_names[k]}")
        
        # Loop through each file in the files_to_modify
        for file_name, modifications in files_to_modify.items():
            # Check if changes are needed
            if not modifications:
                print(f"Nothing to Modify in {file_name}... ")
            else:
                for key, values in modifications.items():
                    datatochange = values[k]
                    if "polycrystal.txt" in file_name or "DD.txt" in file_name or "elasticDeformation.txt" in file_name:
                        writeInputFiles(os.path.join(input_directory, file_name), key, datatochange)
                        pass
                    elif "initialMicrostructure.txt" in file_name:
                        print("Automation can only be run for consistent microstructure types: Changes will not be made.")
                        pass
                    elif "Zr3.txt" in file_name:
                        writeMaterial(os.path.join(mat_directory, file_name), key, datatochange)
                    elif "aLoopsDensity.txt" or "aßLoopsIndividual.txt" in file_name:
                        writeInputFiles(os.path.join(microstructure_directory, file_name), key, datatochange)
                    else:
                        print(f"No function to handle {file_name}, skipping.")
    

        time.sleep(1)
        #Run the executables
        os.chdir(folder_directory)
        print(f"Removing evl and F files")
        os.system('/Users/matthewmaron/bashScripts/allrmEvlF.sh')
        
        time.sleep(1)
        os.chdir(MicrostructureGenerator)
        print(f"Generating Microstructure...")
        os.system(f'./microstructureGenerator {folder_directory}')
        
        time.sleep(1)
        os.chdir(DDomp)
        print(f"Running Dynamics...")
        os.system(f'./DDomp {folder_directory}')

        time.sleep(1)    
        os.chdir(folder_directory)
        evl_path = generate_folder(out_dir_paths[k], "evl")
        F_path = generate_folder(out_dir_paths[k], "F")
        input_path = generate_folder(out_dir_paths[k], "inputFiles")
        copy_folder_contents('F', F_path)
        copy_folder_contents('evl', evl_path)
        copy_folder_contents('inputFiles', input_path)
        os.system('cp ../../MaterialsLibrary/Zr3.txt '+out_dir_paths[k])
        os.system('cp ../../MicrostructureLibrary/aLoopsDensity.txt '+out_dir_paths[k])
        print("Copying output files to "+out_dir_paths[k])

        print("Simulation run ", k+1, " completed.")
    except Exception as e:
        print(f"An error occurred: {e}")
