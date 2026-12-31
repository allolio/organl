OUT_DIR = "output"
__title__ = "PostProcessorOrganL_v6.1.5"  # (earlier: `vtuAnalyser`)
__author__ = "JK"
__lastupdated__ = "03 Apr 2025"
__docs__ = """

    Parses organL output files and generates graphs density 
        graphs relating various quantities. 
  
STANDARD Useage Explanation:
- `average(a)`: Generates a graph that is average of [no_of_files_to_average_over:int]
    .vtu files.
- `mesh_average(ma)`: Generates a mesh skeleton average using Iterative Closest Point
    Averaging. Furthur averages the Face properties inputed in `X` and `Y`.
- `ener_export(e)`: Parses ALL .vtu and .log file and exports full energy data as .csv.
- `bin_average(ba)`:(BETA) Generates a graph that is binned-average of 
    [no_of_files_to_average_over:int] .vtu files. Edit the main code.
- `slice(s)`: Generates a graph of a localised region. Selection using a
    plane and a non-coplanar point.

Other Details:
- set env var `NUM_CORES=[no_of_cores/threads:int]` environment variable to 
    control the core useage
- set env var `NON_INTERACTIVE_MODE=true` to run without user interaction (all default values 
    will be used).
   
- Run this script directly to process VTU files in a specified directory and 
    save exports to 'analysis' directory.
- Generates 4 subplots in a canvas, the axis values of which can be tweaked in the
    main code.
- `GaussEnergy` / `CurvEnergy` calculation from values in .vtu file.
- Export .vtu as .obj and props.txt file.
- using SlicedAnalyser require specifying the edge coordinates.
- quite flexible with commandline arguments, need NOT be in order specified.
- `writeOutvtuSnippets` can be used to directly replace a .vtu file's DataArray with 
    some averaged values, check out `writeOutvtuSnippets` method docs for useage.
- `MeshAverage_Analyser::parallel_icp` has a clean multiprocessing workflow implementation

Classes:
- MeshData: Stores data from .vtu file.
- FileHandler: Handles file parsing and metadata removal for .vtu, .log files.
- GraphGenerator: Generates and saves histograms from the mesh data.
- MeshAverage_Analyser: Average Mesh Skeleton.
- PrintMeanStd_Analyser: Parses .vtu and .log file and exports full energy data as .csv.
- VTUMultiFile_Analyser: Generates graph that is some average of all .vtu files.
- VTUMultiFileSliced_Analyser: Generates Graphs of localised regions. 
      Selection using a plane and a non-coplanar point.

For more details refer: 
https://youfoundjk.gitlab.io/organelle-modeller-jk/organl-docs/misc/attachments/useful-tools.html
"""
__useage__ = f"""
Basic Usage:
1. STANDARD usecase:
  | `python {__title__}.py [slice(s)/average(a)/bin_average(ba)/mesh_average(ma)
  |          /ener_export(e):string] [no_of_files_to_average_over:int]`
2. Plot report.log file as graph for ease of visualization:
  | `python {__title__}.py [log file (.log extension):string] [plot_until(+int)/plot_from(-int):int]`
3. Export single .vtu as .obj and props.txt:
  | `python {__title__}.py [vtu file (.vtu extension):string]`
  
Advanced Usage:
You may set environment variables if required as
  | `env [var1]=[value1] [var2]=[value2] [Basic usage from above]`  - if in Unix system
  | `set [var1]=[value1] [var2]=[value2] && [Basic usage from above]`  - if in Windows system 
to interact with the following variables:
- NON_INTERACTIVE_MODE - values: (true/false:default) to run in handsfree mode (eg. in Cluster nodes)
\n
"""

import time  # TODO: Move this for lazy loading
import numpy as np
import os, re, glob, sys
from datetime import datetime  # to tag metadata in output
from typing import Dict, Callable, Any  # for type hinting

# Multiprocessing Libraries   # TODO: Move these for lazy loading
import multiprocessing
from multiprocessing.shared_memory import SharedMemory
from multiprocessing import Manager
import queue

# Detect NON_INTERACTIVE_MODE (use env var NON_INTERACTIVE_MODE=true to set this)
NON_INTERACTIVE_MODE = os.getenv("NON_INTERACTIVE_MODE", "false").lower() == "true"
def get_input(prompt:str, default_type:str, default:Any):
  """Returns user input or default if running in non interactive mode"""
  if NON_INTERACTIVE_MODE:
    print(f"NO_INTERACTION_MODE: {prompt}: ({default_type}:{default}(default))-" + \
        " USING default value | set env var `NON_INTERACTIVE_MODE=false` to disable it!")
    return default
  else:
    user_input = input(f"{prompt}: ({default_type}:{default}(default)):")
    return user_input if user_input else default
if NON_INTERACTIVE_MODE:
  print("NON_INTERACTIVE_MODE detected. set env var NON_INTERACTIVE_MODE=false to disable it!")
  # Make matplotlib use non GUI backend
  import matplotlib
  matplotlib.use("Agg")

class MeshData:
  """
  Stores .vtu file data.

  This class is designed to hold data extracted from VTU (Unstructured Grid) files.
  It includes attributes such as points, face vertex indices, point data, and cell data.
  Future enhancements may include storing data from `report.log` files for better flexibility.
  TODO: Store report.log file data - for better flexibility down the line

  Attributes:
    points (list): A list of vertex coordinates from the VTU file.
    cells (dict): A dictionary holding cell-related data.
    point_data (dict): A dictionary containing data associated with points (e.g., 'normal').
    cell_data (dict): A dictionary holding data associated with cells.
    face_vertex_indices (list): A list of vertex indices contained in each face.
    vertex_num (int): The number of vertices in the mesh. (Only available in jk version.)
    face_num (int): The number of faces in the mesh.
    point_num (int): The number of points in the VTU file. This may include vertices and
            interpolated midpoints if `quad` is true in organl.
    filename (str): The file path of the VTU file being parsed.
  """
  def __init__(self, input_file):
    self.points: list[list[int]] = []
    self.cells: dict = {}
    self.point_data: dict = {}
    self.cell_data: dict = {}
    self.face_vertex_indices: list[list[int]] = []
    self.vertex_num: int = (-1)   # Number of vertices || only jk_organl output has this info (as of now)
    self.face_num: int = -1     # Number of faces
    self.point_num: int = (-1)    # Number of points in vtu file (possibly vertices + edges!)
    self.filename: str = input_file
  def any(self):
    """
    Used as a checkpoint in multiprocessed output.

    This method mimics the `any` attribute of a NumPy array. It checks if the `vertex_num`
    attribute has been set (i.e., is not -1).

    Returns:
      bool: True if `vertex_num` is not -1, otherwise False.
    """
    if self.vertex_num != -1:
      return True
    return False
class FileHandler:
  """
  Manipulates files with extensions `.vtu` and `.log`. Ignores extra normals and vertices
  (from interpolants) from `.vtu`. This class is designed to handle file parsing,
  data extraction, and file writing operations.

  Attributes:
    metadata_vtu_out (str): A string added to the MetaData of the output `.vtu` file.
    output_file (str): The name of the output file.
    output_dir (str): The directory where output files are saved.

  Notes:
    - If `vertex_num` is not set, Euler's formula is used to calculate it (only works for closed meshes).
  """
  def __init__(self, output_file="", output_dir="analysis"):
    """
    Initializes the FileHandler object.

    Args:
      output_file (str, optional): The name of the output file. Defaults to ''.
      output_dir (str, optional): The directory where output files are saved. Defaults to 'analysis'.
    """
    self.output_file = output_file
    self.metadata_vtu_out = ""  # Adds Metadata in outputted vtu files
    self.output_dir = output_dir
  def parse_file(self, input_file):
    """
    Parses a file based on its extension.

    Args:
      input_file (str): The path to the input file.

    Returns:
      MeshData: A MeshData object if the file is a `.vtu` file.
      tuple: A tuple of transposed data and headers if the file is a `.log` file.

    Notes:
      - Supports `.vtu` and `.log` file extensions.
    """
    if input_file[-3:] == "vtu":
      return self.load_vtu(input_file)
    elif input_file[-3:] == "log":
      return self.load_report_log(input_file)
  def load_report_log(self, input_file, plot_until=0, desired_length=16000, chooseColumnUpto=-1):
    """
    Parses a log file, filters data, and prepares it for plotting or analysis.

    Args:
      input_file (str): The path to the input `.log` file.
      plot_until (int, optional): Filters rows based on the `StepNo` value.
        - If > 0: Keep rows where StepNo <= plot_until.
        - If < 0: Keep rows where StepNo >= -plot_until.
        - If = 0: Keep all rows. Defaults to 0.
      desired_length (int, optional): Target number of rows in the output.
        - If > 0 and current length exceeds this, downsamples to this length.
        - If <= 0 or -1, no downsampling occurs. Defaults to 16000.
      chooseColumnUpto (int, optional): The number of columns to process. Defaults to -1.

    Returns:
      tuple: A tuple containing:
        - numpy.ndarray: Transposed data where each row is a column from the file.
        - list: Header terms (column names) for the selected columns.

    Notes:
      - Assumes the `.log` file has a header starting with '#' followed by space-separated column names.
      - Prints intermediate information for user feedback.
    """

    def remove_non_numeric_columns(arr):
      """
      Removes colums that can't be converted to float.
      - Assuming result_array is your initial numpy array
      """
      # Convert to object dtype to handle mixed types
      arr = arr.astype(object)
      rows, cols = arr.shape
      valid_columns = []

      # Remove 'V0=' prefix if present for backwards compatibility with Allolio version
      for row in arr:
        row[6] = row[6].replace("V0=", "")

      # Check each column
      for col in range(cols):
        try:
          # Attempt to convert entire column to float
          arr[:, col].astype(float)
          valid_columns.append(col)
        except (ValueError, TypeError):
          # Skip columns that can't be converted
          continue

      cleaned_array = arr[:, valid_columns].astype(float)
      return cleaned_array

    with open(input_file, "r") as file:
      file_contents = file.read()
      lines = file_contents.strip().split("\n")

    if lines[0].startswith("#"):  # Ensure it's a header line
      header_terms = lines[0][1:].split()  # Remove '#' and split by whitespace

    print()
    if not any("JKmodified" in term for term in header_terms):
      header_terms = [item.strip() for item in lines[0][1:].split("\t")]
      header_terms = [item for item in header_terms if item]

    for index, title in enumerate(header_terms):
      print(f"{index+1}: {title}")

    if not any("JKmodified" in term for term in header_terms):
      print(
        """
  Please review the list above carefully. If you notice any jumbled labels, edit the .log file by:
  1) Replacing spaces with underscores for words you want to group together
  2) Adding headings to any columns missing them in the first line.
  Then re-run this script.
  | NOTE: You can try entering the number of columns upto which you want to process, but this might 
  |  not work as reduntant columns like `StepNo` may not be identified and removed.
      
    """
      )
    if chooseColumnUpto == -1:
      while True:
        try:
          user_input = int(get_input("Until which column to consider?", "int", 9))
          if user_input >= 0 and user_input < len(header_terms):
            break
          raise ValueError
        except ValueError:
          print("Invalid input. Please enter an integer from the above list.")
    else:
      user_input = chooseColumnUpto
    header_terms = header_terms[:user_input]

    filtered_lines = [
      line for line in lines if line.strip() and not line.startswith("#")
    ]
    result_array = [line.split() for line in filtered_lines]
    result_array = remove_non_numeric_columns(
      np.array(result_array)
    )  # for Allolio version

    # columns with header below will be removed
    keywords_to_remove = [
      "Edges",  # For JK version
      "Entities",  # For Allolio version - if used fix the Warning printout below
    ]
    indices_to_remove = []
    for i, term in enumerate(header_terms):
      if term in keywords_to_remove:
        if term == "Entities":
          print(
            f"NOTE: Entities useage from {self.input_file} NOT implemented! Will ignore this column."
          )
        indices_to_remove.append(i)
    # Remove elements from both arrays
    header_terms = [
      term for i, term in enumerate(header_terms) if i not in indices_to_remove
    ]
    result_array = np.delete(result_array, indices_to_remove, axis=1)

    steps_column = result_array[:, 0].astype(int)
    print("\n", lines[0])  # Print header
    if plot_until > 0:
      result_array = result_array[steps_column <= plot_until]

      mask = steps_column > plot_until
      false_index = np.argmax(mask) if np.any(mask) else None
      print("First Line:\n", lines[1][:-2])
      print("Last Line:\n", lines[false_index])
    elif plot_until < 0:
      result_array = result_array[steps_column >= -plot_until]

      mask = steps_column < -plot_until
      false_index = np.argmin(mask) if np.any(mask) else None
      print("First Line:\n", lines[false_index][:-2])
      print("Last Line:\n", lines[-1])
    else:
      print("First Line:\n", lines[1][:-2])
      print("Last Line:\n", lines[-1])

    current_length = len(result_array)
    if (current_length > desired_length) and (desired_length != -1):
      # Create an array of evenly spaced indices based on the desired length
      indices = np.linspace(0, current_length - 1, desired_length, dtype=int)

      # Use these indices to select elements from the result_array
      result_array = result_array[indices]

    print("Lenght of array:", len(result_array), "\n")
    # Convert result_array into a 2D list of floats (if it's not already numeric)
    data = [[float(item) for item in row] for row in result_array]

    # Transpose data to get columns for plotting, ignoring non-numeric columns
    transposed_data = list(zip(*data))
    return (np.array(transposed_data), header_terms)
  @staticmethod
  def compile_csv_files(serial= '', files_to_select = -500) -> None:
    '''
    Compiles (by averaging files_to_select) all .csv, generated using `ener_export`,
    in subdir of cwd that has a specific name format.
    - Standalong function, not integrated into FileHadler class.
    '''
    import pandas as pd

    def calculate_statistical_inefficiency(filename, column_name='Total_E'):
      """
      Calculates the true standard error of the mean for correlated 
      time-series data generated by Monte Carlo (MC).

      Standard error calculations (sigma / sqrt(N)) assume independent samples. 
      However, MC data is often highly correlated, leading to a significant 
      underestimation of the error bars. This script corrects for these correlations 
      by computing the Statistical Inefficiency (s).

      Methodology
      -----------
      1. Autocorrelation Function (ACF): 
        Calculates the normalized ACF, C(k), of the energy (or other observable) 
        using the Fast Fourier Transform (FFT) for O(N log N) performance.
        
            C(k) = <delta_E(i) * delta_E(i+k)> / <delta_E^2>

      2. Integration Windowing: 
        To calculate 's', we integrate C(k). To avoid summing noise at long lag 
        times, we employ the "Automatic Windowing" method, truncating the sum 
        at the first lag k where C(k) <= 0.

      3. Statistical Inefficiency (s):
        The correlation time 's' is computed as:
        
            s = 1 + 2 * Sum(C(k))  for k=1 to cutoff

        This factor 's' represents the number of MC steps required to generate 
        one effectively independent sample.

      4. Corrected Error:
        The true standard error is derived by rescaling the naive error:
        
            Error_true = Error_naive * sqrt(s)
                      = (sigma / sqrt(N)) * sqrt(s)

      Reference
      --------------------
          Tuckerman, Mark E. "Statistical Mechanics: Theory and Molecular Simulation."
          Oxford University Press, 2010. (Chapter 13 / Section 4-5 in 1st Ed.)
      """
      from scipy.signal import correlate
      print(f"--- Processing {filename} ---")

      # 1. PARSING THE LOG FILE
      # Read just the 3rd whitespace-separated column (Total_E), skip # header lines
      df = pd.read_csv(
          filename,
          sep=r'\s+',
          engine='python',
          comment='#',
          usecols=[2],          # zero-based index: 0=#Edges, 1=Step, 2=Total_E
          names=[column_name],  # set a clean column name
          header=None,
      )

      data = pd.to_numeric(df[column_name], errors='coerce').dropna().to_numpy()
      N = len(data)
      print(f"Loaded {N} data points for '{column_name}'.")


      # 2. CALCULATE AUTOCORRELATION FUNCTION (ACF)
      # We use FFT (via numpy) for efficiency, which is O(N log N) vs O(N^2)
      
      # Subtract mean
      mean_val = np.mean(data)
      variance = np.var(data)
      delta = data - mean_val
      
      # Compute Autocorrelation using FFT
      # Correlate delta with itself
      # mode='full' gives result of length 2*N-1. We only need the positive half.
      correlation = correlate(delta, delta, mode='full', method='fft')
      
      # Extract the second half (positive lags)
      correlation = correlation[correlation.size // 2:]
      
      # Normalize by N-k (number of pairs at lag k) and variance
      lags = np.arange(len(correlation))
      C_k = correlation / (variance * (N - lags))
      
      # C_k[0] should be exactly 1.0
      C_k = C_k / C_k[0]

      # 3. CALCULATE STATISTICAL INEFFICIENCY (s)
      # s = 1 + 2 * Sum(C_k) from k=1 to cutoff
      # Stop summing at "First Zero Crossing": stop when C_k < 0.
      
      # Find the first index where autocorrelation drops below zero
      zero_crossings = np.where(C_k <= 0)[0]
      
      if len(zero_crossings) > 0:
          cutoff = zero_crossings[0]
      else:
          cutoff = len(C_k) - 1 # Fallback if it never crosses zero
          
      print(f"Autocorrelation decays to zero at lag k = {cutoff}")
      
      # Integrate (Sum) the ACF up to the cutoff
      # Formula: s = 1 + 2 * sum_{k=1}^{cutoff} C(k)
      s = 1 + 2 * np.sum(C_k[1:cutoff])
      
      # 4. CALCULATE ERROR BAR
      # Standard Error = sigma / sqrt(N_independent)
      # N_independent = N / s
      # So: Error = sigma * sqrt(s / N)
      
      std_dev = np.std(data)
      naive_error = std_dev / np.sqrt(N)
      corrected_error = std_dev * np.sqrt(s / N)
      
      print("-" * 30)
      print(f"Mean Energy:       {mean_val:.6e}")
      print(f"Standard Dev:      {std_dev:.6e}")
      print(f"Stat. Inefficiency (s): {s:.4f}")
      print(f"Naive Error (Incorrect): {naive_error:.6e}")
      print(f"Corrected Error (True):  {corrected_error:.6e}")
      print("-" * 30)
      
      return s, C_k
    
    # Get the current working directory
    cwd = os.getcwd()
    dataframes = [["Directory", "Area", "Area_std", "Volume", "Volume_std", 
          "Ebind", "Ebind_std", "Entropy", "Entropy_std", "EnergyHF", 
          "EnergyHF_std", "ConstraintEnergy", "ConstraintEnergy_std", 
          "InteratnE", "InteratnE_std", "TotalEnergy", "TotalEnergy_std", 
          "V0", "V0_std", "Files"]]

    file_counter = 0
    # List all immediate subdirectories in the current working directory
    for dir_name in os.listdir(cwd):
      subdir_path = os.path.join(cwd, dir_name)
      
      # Check if the path is a directory
      if os.path.isdir(subdir_path):
        # List files in the immediate subdirectory
        for file in os.listdir(subdir_path):
          match = re.search(rf'output{serial}-.+\.csv$', file)
          if file.endswith('.csv') and match:
            # Process curresponding log file to get statistical inefficiency
            for file_log in os.listdir(subdir_path):
              match = re.search(rf'troubleshoot{serial}.log$', file_log)
              if match:
                file_path = os.path.join(subdir_path, file_log)
                stat_ineff, _ = calculate_statistical_inefficiency(file_path, column_name='Total_E')


            # Process only CSV files that match the pattern and have the specified batch size
            file_counter += 1
            # Get the full path of the file
            file_path = os.path.join(subdir_path, file)
            print(f"Found: {file_path}")
            
            # Read the CSV file into a DataFrame
            df = pd.read_csv(file_path)
            # print(df)
            # Add a new column for the directory name
            # df.insert(0, 'Directory', float(dir_name.split('_')[1]))  # Convert subdir name to float
            df = df.drop("FileNo", axis=1)

            if files_to_select < 0:
              files_to_select = abs(files_to_select)
              last_n_rows = df.tail(files_to_select)
            elif files_to_select > 0:
              last_n_rows = df.head(files_to_select)
            else:     # fallback to default
              last_n_rows = df.head(500)
            # Calculate mean and standard deviation for each column
            _files_parsed = min(files_to_select, len(df))
            means = last_n_rows.mean()
            Z = 1.96        #confidence Interval
            std_err = Z * last_n_rows.std()/np.sqrt(_files_parsed/stat_ineff)

            # Combine results in the specified format
            _temp = [float(dir_name.split('_')[1])]

            _temp.extend([val for pair in zip(means, std_err) for val in pair])
            _temp.append(_files_parsed)
            dataframes.append(_temp)
    
    if file_counter < 2:
      print("USEAGE: Run this in the superdirectory to compile all .csv files in subdirs")

    import csv
    with open(f'INV_R9-out{serial}-NEW.csv', 'w', newline='') as csvfile:
      csvwriter = csv.writer(csvfile)
      # Writing the data
      csvwriter.writerows(dataframes)

    print(f"All CSV files have been compiled.")
  @staticmethod
  def load_vtu(input_file: str) -> MeshData:
    """
    Parses a `.vtu` file and extracts mesh data.

    Args:
      input_file (str): The path to the input `.vtu` file.

    Returns:
      MeshData: A MeshData object containing the parsed data.

    Notes:
      - Extracts points, cells, point data, and cell data from the `.vtu` file.
      - Handles both structured and unstructured grid data.
    """
    mesh: MeshData = MeshData(input_file)
    control = -1
    counter = 0
    face_vertex_indices = []
    with open(input_file, "r") as file:
      file_contents = file.readlines()

    for line in file_contents:
      line = line.strip()

      # Primary Controller
      if control == -1:
        if line.startswith("<Points>"):
          control = 1
          continue
        if line.startswith("<Piece"):
          # Extract FaceNo and VertexNo from here
          match = re.search(r'NumberOfPoints="([^"]+)"', line)
          if match:
            data = match.group(1)
            mesh.point_num = int(data)
          match = re.search(r'NumberOfCells="([^"]+)"', line)
          if match:
            data = match.group(1)
            mesh.face_num = int(data)
          continue
        elif line.startswith("<Cells>"):
          control = 2
          continue
        elif line.startswith("<PointData>"):
          control = 3
          continue
        elif line.startswith("<CellData>"):
          control = 4
          continue
        elif line.startswith("</UnstructuredGrid>"):
          break

      # Secondary Controller
      if control < 10:
        if control == 1:
          match = re.search(r'VertexNo="(\d+)"', line)
          if match:
            mesh.vertex_num = int(match.group(1))
          control = 11
          continue
        elif control == 2:
          if line.startswith("</Cells>"):
            control = -1

          match = re.search(r'Name="([^"]+)"', line)
          if match:
            data_name = match.group(1)
            mesh.cells[data_name] = []
            control = 12
          # match = re.search(r'FaceNo="(\d+)"', line)
          # if match:
          #   mesh.face_no = int(match.group(1))

          continue
        elif control == 3:
          if line.startswith("</PointData>"):
            control = -1
          match = re.search(r'Name="([^"]+)"', line)
          if match:
            data_name = match.group(1)
            mesh.point_data[data_name] = []
            control = 13
          continue
        elif control == 4:
          if line.startswith("</CellData>"):
            control = -1
          match = re.search(r'Name="([^"]+)"', line)
          if match:
            data_name = match.group(1)
            mesh.cell_data[data_name] = []
            control = 14
          match = re.search(r'NumberOfComponents="(\d+)"', line)
          if match:
            dataNo = int(match.group(1))
          continue

      else:
        if control == 11:  # Points
          if line.startswith("</DataArray>"):
            # mesh.points = mesh.points[:mesh.vertex_num]
            control = -1
            continue
          counter += 1
          mesh.points.append([float(x) for x in line.split()])
          # if (counter == mesh.vertex_num):
          #   # ignores the quad points in .vtu file
          #   control = -1
          #   counter = 0
          #   continue
        elif control == 12:  # Cells
          if line.startswith("</DataArray>"):
            if data_name == "connectivity":
              face_vertex_indices = np.array(face_vertex_indices)
            else:
              mesh.cells[data_name] = np.array(mesh.cells[data_name])[0]
            control = 2
            continue
          if data_name == "connectivity":
            face_vertex_indices.append([int(x) for x in line.split()])
          else:
            mesh.cells[data_name].append([int(x) for x in line.split()])
        elif control == 13:  # PointData
          if line.startswith("</DataArray>"):
            # if data_name == "normal":
            #   mesh.point_data[data_name] = np.array(mesh.point_data[data_name])[:mesh.vertex_num]
            # else:
            mesh.point_data[data_name] = np.array(
              mesh.point_data[data_name]
            )
            control = 3
            continue
          mesh.point_data[data_name].append([float(x) for x in line.split()])
        elif control == 14:  # CellData
          if line.startswith("</DataArray>"):
            mesh.cell_data[data_name] = np.array(mesh.cell_data[data_name])
            control = 4
            dataNo = 1
            continue
          if dataNo != 1:
            mesh.cell_data[data_name].append(
              [float(x) for x in line.split()]
            )
          else:
            mesh.cell_data[data_name].append(float(line))

    # Fix connectivity data to match OrganL 1.2 output
    if mesh.face_num != -1:
      if len(face_vertex_indices) / 3 != mesh.face_num:
        mesh.face_vertex_indices = face_vertex_indices.reshape(-1, 3)[::2]
    else:
      mesh.face_vertex_indices = face_vertex_indices.reshape(-1, 3)
      mesh.face_num = len(mesh.face_vertex_indices)
      print(
        "\n-----------------\n"
        "WARNING: No face information found.\n"
        f"\t- Continuing with {mesh.face_num} faces.\n"
        "-----------------\n"
      )
    return mesh
  def extractVTU(
    self, mesh: MeshData, extract_props_txt=True, obj_metadata="", props_metadata=""
  ) -> None:
    """
    Exports `.vtu` data to `.obj` and optionally generates a `props.txt` file.

    Args:
      mesh (MeshData): The MeshData object containing the parsed `.vtu` data.
      extract_props_txt (bool, optional): Whether to generate a `props.txt` file. Defaults to True.
      obj_metadata (str, optional): Metadata to include in the `.obj` file. Defaults to ''.
      props_metadata (str, optional): Metadata to include in the `props.txt` file. Defaults to ''.

    Notes:
      - If `vertex_num` is not set, it defaults to `point_num`.
      - Supports user input for metadata.
    """
    os.makedirs(self.output_dir, exist_ok=True)
    if (mesh.vertex_num == -1) and (mesh.point_num > mesh.face_num):
      print(
        "\n-----------------\n"
        "WARNING: `points > faces` fall back requested!\n"
        "Will use Euler planar graph formula for 'CLOSED MESH (each edge have two adj faces)' to calculate vertex number\n"
        "- Use jk_version of organl if you have Open Meshs or update the main code HERE\n"
        "-----------------\n"
      )
      mesh.vertex_num = int(mesh.point_num - 3 / 2 * mesh.face_num)
    elif mesh.vertex_num == -1:
      print(
        "\n-----------------\n"
        "WARNING: `vertex_num` not set!\n"
        "Defaulting to point_no\n"
        "-----------------\n"
      )
      mesh.vertex_num = mesh.point_num

    # Add user input metadata - add 'ASK_USER' at the end of input metadata strings to trigger this.
    if ("ASK_USER" in obj_metadata) or ("ASK_USER" in props_metadata):
      _add_metadata = get_input("Input Comment to add as metadata for ease of tracability\n: ", "str", "")
      obj_metadata = obj_metadata[:-8] + _add_metadata
      props_metadata = props_metadata[:-8] + _add_metadata

    fileContent = (
      f"####\n# Obj File Generated by {__title__} | {__lastupdated__}\n#\n###\n"
      + f'# On {(datetime.now()).strftime("%Y-%m-%d %H:%M:%S")}\n'
      + f"# Comment: {obj_metadata}\n#\n"
      + f"# Faces: {mesh.face_num}\n# Vertices: {mesh.vertex_num}\n####\n"
    )
    print(mesh.vertex_num)
    v_lines = [
      "v " + " ".join(map(str, row)) for row in mesh.points[: mesh.vertex_num]
    ]
    vn_lines = [
      "vn " + " ".join(map(str, row)) for row in mesh.point_data["normal"]
    ][: mesh.vertex_num]
    fileContent += "\n".join(v_lines) + "\n"
    fileContent += "\n".join(vn_lines) + "\n"
    fileContent += "\n".join(
      ["f " + " ".join(map(str, row + 1)) for row in mesh.face_vertex_indices]
    )

    # Output .obj file
    with open(f"{self.output_dir}/{self.output_file}.obj", "w") as f:
      f.write(fileContent)

    # Generate props.txt
    if extract_props_txt:
      fileContent = (
        f"## Extracted from {mesh.filename} using {__title__} | {__lastupdated__}\n"
        f'# On {(datetime.now()).strftime("%Y-%m-%d %H:%M:%S")}\n#\n'
        + f"# Comment: {props_metadata}\n"
        + f"# Vertex Num: {mesh.vertex_num}; Face Num: {mesh.face_num}\n#\n"
      )
      for key in mesh.cell_data.keys():
        if not key in {
          "Try_Volume",
          "Try_Area",
          "Try_Energy",
          # Following are hardcoded into organl - will cause double output in vtu!
          "Enorm",
          "Energy_Dens",
          "gaussCurvature",
          "meanCurvature",
          "Ebind",
        }:
          for face_index, value in enumerate(mesh.cell_data[key]):
            fileContent += f"{face_index} {key} {value}\n"

      # Output props.txt file
      with open(f"{self.output_dir}/props.txt", "w") as f:
        f.write(fileContent)
    print(
      f"| OUTPUT: Files exported to `{self.output_dir}/` directory successfully!"
    )
  @staticmethod
  def wrapperParseVTU(mesh: MeshData, input_labels: list, compileData=True):
    """
    Parses a `.vtu` file and filters data based on input labels.

    Args:
      mesh (MeshData): The MeshData object containing the parsed `.vtu` data.
      input_labels (list): A list of labels to filter the data.
      compileData (bool, optional): Whether to compile data for energy calculations. Defaults to True.

    Returns:
      numpy.ndarray: A 2D array containing the filtered data.

    Notes:
      - Supports energy calculations for specific labels like `GaussEnergy` and `CurvEnergy`.
    """
    outputData = np.array([]).reshape(0, mesh.face_num)
    if compileData:
      if ("GaussEnergy" in input_labels) or ("CurvEnergy" in input_labels):
        temp = [
          "kappa",
          "meanCurvature",
          "c0",
          "kappag",
          "gaussCurvature",
          "Area",
          "Energy",
        ]
        if all(element in mesh.cell_data for element in temp):
          # calculatedHE = (0.5 * mesh.cell_data['kappa'] * (2 * mesh.cell_data['meanCurvature'] - mesh.cell_data['c0'])**2 +
          #         mesh.cell_data['kappag'] * mesh.cell_data['gaussCurvature']) * mesh.cell_data['Area']
          # rms_error = np.sqrt(np.mean((calculatedHE -  mesh.cell_data['Energy']) ** 2))

          mesh.cell_data["CurvEnergy"] = (
            0.5
            * mesh.cell_data["kappa"]
            * (2 * mesh.cell_data["meanCurvature"] - mesh.cell_data["c0"])
            ** 2
          )  # * mesh.cell_data['Area']
          mesh.cell_data["GaussEnergy"] = (
            mesh.cell_data["kappag"] * mesh.cell_data["gaussCurvature"]
          )  # * mesh.cell_data['Area']
        else:
          print(
            "\n----------------------\n"
            f"INPUT ERROR: keys required for Energy Calculation doesn't exist in cell_data dict.\n"
            f"\t- One or more among- {temp} doesn't exist!\n"
            "----------------------\n"
          )
          exit(-1)

      if len(input_labels) != 0:
        for name in input_labels:
          if name in mesh.cell_data:
            outputData = np.vstack((outputData, mesh.cell_data[name]))
          elif name == "faces":
            outputData = np.vstack((outputData, np.ones(mesh.face_num)))
          else:
            outputData = np.vstack((outputData, np.zeros(mesh.face_num)))

      # outputData = np.vstack((outputData, (mesh.cell_data['_R9_BMP'][0])[:,0]))

    # # Print lipid / Protein no
    # print('No of _BMP: ', np.sum(mesh.cell_data['_BMP'][0]))
    # print('No of _R9_BMP: ', np.sum(mesh.cell_data['_R9_BMP'][0]))

    return outputData
  @staticmethod
  def advanced_load_vtu(input_file: str, input_labels: list):
    """
    Parses a `.vtu` file and filters data based on input labels, else outputs the MeshData object.
     - Combines `load_vtu` and `wrapperParseVTU` methods.  Latter is depreciated since v6.0.0.

    Args:
      input_file (str): File name of `.vtu` file to parse.
      input_labels (list): A list of labels to filter the data.

    Returns:
      1) numpy.ndarray: A 2D array containing the filtered data. OR
      2) MeshData: A MeshData object if no labels are provided.

    Notes:
      - Supports energy calculations for specific labels like `GaussEnergy` and `CurvEnergy`.
    """
    mesh: MeshData = FileHandler.load_vtu(input_file)
    outputData = np.array([]).reshape(0, mesh.face_num)
    if len(input_labels) != 0:
      if ("GaussEnergy" in input_labels) or ("CurvEnergy" in input_labels):
        temp = [
          "kappa",
          "meanCurvature",
          "c0",
          "kappag",
          "gaussCurvature",
          "Area",
          "Energy",
        ]
        if all(element in mesh.cell_data for element in temp):
          # calculatedHE = (0.5 * mesh.cell_data['kappa'] * (2 * mesh.cell_data['meanCurvature'] - mesh.cell_data['c0'])**2 +
          #         mesh.cell_data['kappag'] * mesh.cell_data['gaussCurvature']) * mesh.cell_data['Area']
          # rms_error = np.sqrt(np.mean((calculatedHE -  mesh.cell_data['Energy']) ** 2))

          mesh.cell_data["CurvEnergy"] = (
            0.5
            * mesh.cell_data["kappa"]
            * (2 * mesh.cell_data["meanCurvature"] - mesh.cell_data["c0"])
            ** 2
          )  # * mesh.cell_data['Area']
          mesh.cell_data["GaussEnergy"] = (
            mesh.cell_data["kappag"] * mesh.cell_data["gaussCurvature"]
          )  # * mesh.cell_data['Area']
        else:
          print(
            "\n----------------------\n"
            f"INPUT ERROR: keys required for Energy Calculation doesn't exist in cell_data dict.\n"
            f"\t- One or more among- {temp} doesn't exist!\n"
            "----------------------\n"
          )
          exit(-1)

      for name in input_labels:
        if name in mesh.cell_data:
          outputData = np.vstack((outputData, mesh.cell_data[name]))
        elif name == "faces":
          outputData = np.vstack((outputData, np.ones(mesh.face_num)))
        else:
          outputData = np.vstack((outputData, np.zeros(mesh.face_num)))
      # outputData = np.vstack((outputData, (mesh.cell_data['_R9_BMP'][0])[:,0]))

      # # Print lipid / Protein no
      # print('No of _BMP: ', np.sum(mesh.cell_data['_BMP'][0]))
      # print('No of _R9_BMP: ', np.sum(mesh.cell_data['_R9_BMP'][0]))

      return outputData
    else:
      return mesh
  def writeOutvtuSnippets(
    self,
    mesh: MeshData,
    data,
    input_labels,
    avgFileCount=0,
    replace_point_data=False,
  )-> None:
    """
    Replaces specific data in a `.vtu` file and writes the modified file.
    Eg: Useful to replace a specific DataArray in say last .vtu with some averaged
      values. Use like below in say `VTUMultiFile_Analyser->moduler`:
          outputData, results = super().moduler()
          mesh = MeshVTU(self.files_to_process[-1])
          mesh.writeOutvtuSnippets(outputData, self.x_names + self.y_names, results.shape[0])

    Args:
      mesh (MeshData): The MeshData object containing the parsed `.vtu` data.
      data (numpy.ndarray): The data to replace in the `.vtu` file.
      input_labels (list): A list of labels corresponding to the data.
      avgFileCount (int, optional): The number of files averaged for the data. Defaults to 0.
      replace_point_data (bool, optional): Whether to replace vertex and normal data. Defaults to False.

    Notes:
      - Adds metadata to the output `.vtu` file.
      - Prints warnings if the replaced data count does not match the expected count.
    """
    os.makedirs(self.output_dir, exist_ok=True)
    print("Starting writeOutvtuSnippets. Renamed properties:")
    with open(mesh.filename, "r") as file:
      file_contents = file.readlines()

    _metadata_tag_encountered = False
    self.metadata_vtu_out = (
      "\t" * 2
      + f'Processing {mesh.filename} using {__title__} | {__lastupdated__} on {(datetime.now()).strftime("%Y-%m-%d %H:%M:%S")}\n'
    )
    if input_labels != []:
      self.metadata_vtu_out += (
        "\t" * 2
        + "Changed Properties values:\n"
        + "\t" * 5
        + " " * 20
        + "\tTotal sum\n"
      )
    outputstring = ""
    sum_replaced_values = 0.0
    control = 0
    entity_counter = 0
    for eachline in file_contents:
      line = eachline.strip()

      # Replace face properties
      match1 = re.search(r'Name="([^"]+)"', line)
      if match1:
        captured_value = match1.group(1)
        if captured_value in input_labels:
          self.metadata_vtu_out += "\t" * 3 + f"{captured_value:>20s}\t"
          index_inputList = input_labels.index(captured_value)
          outputstring += eachline
          control = 1
          continue
      elif line.startswith("<Metadata>"):
        _metadata_tag_encountered = True
        outputstring += eachline
        control = 2
      elif line.startswith("<Points>") and replace_point_data:
        outputstring += eachline
        control = 3
        continue
      elif line.startswith("<PointData>") and replace_point_data:
        outputstring += eachline
        control = 4
        continue
      elif line.startswith("</VTKFile>") and not _metadata_tag_encountered:
        # Need to add metadata tag here
        control = 2

      if control == 0:  # No replacement
        outputstring += eachline
      elif control == 1:  # replace contents of `DataArray`
        if line.startswith("</DataArray>"):
          print("Name=", captured_value, "\tFaceNo=", entity_counter)
          if mesh.face_num != entity_counter:
            print(
              "WARN: Replaced values count doesn't match `face_no` of input .vtu!"
            )

          outputstring += eachline
          self.metadata_vtu_out += f"{sum_replaced_values}\n"
          entity_counter = 0
          control = 0
          sum_replaced_values = 0.0
          continue
        else:
          outputstring += (
            "\t" * 5 + f"{data[index_inputList, entity_counter]}\n"
          )
          sum_replaced_values += data[index_inputList, entity_counter]
          entity_counter += 1
      elif control == 2:  # Adds metadata
        if not _metadata_tag_encountered:
          outputstring += "\t<Metadata>\n"
        # ---- Add metadata here

        if (avgFileCount != 0) and (input_labels != []):
          self.metadata_vtu_out += (
            "\t" * 2
            + f'Average over {avgFileCount} files on {(datetime.now()).strftime("%Y-%m-%d %H:%M:%S")}\n'
          )
        if replace_point_data:
          self.metadata_vtu_out += (
            "\t" * 2
            + f'Vertices and Normals were replaced on {(datetime.now()).strftime("%Y-%m-%d %H:%M:%S")}.\n'
          )

        # --------------

        outputstring += self.metadata_vtu_out
        if not _metadata_tag_encountered:
          outputstring += "\t<Metadata>\n"
          outputstring += eachline
        control = 0
      elif control == 3:  # replace point data
        if line.startswith("</DataArray>"):
          print("Vertices Replaced count", entity_counter)

          outputstring += eachline
          control = 0
          entity_counter = 0
        elif line.startswith("<DataArray"):
          outputstring += eachline
        else:
          if entity_counter == mesh.point_num:
            # takes care of quad elements in .vtu
            continue
          outputstring += (
            "\t" * 5
            + " ".join(str(coord) for coord in mesh.points[entity_counter])
            + "\n"
          )
          entity_counter += 1
      elif control == 4:  # replace normal data
        if line.startswith("</DataArray>"):
          print("Normals Replaced count", entity_counter)
          if mesh.point_num != entity_counter:
            print(
              "WARN: Replaced normal count doesn't match `point_num` of input .vtu!"
            )

          outputstring += eachline
          control = 0
          entity_counter = 0
        elif line.startswith("<DataArray"):
          outputstring += eachline
        else:
          if entity_counter == mesh.point_num:
            # takes care of quad elements in .vtu
            continue
          outputstring += (
            "\t" * 5
            + " ".join(
              str(coord)
              for coord in mesh.point_data["normal"][entity_counter]
            )
            + "\n"
          )
          entity_counter += 1

    with open(f"{self.output_dir}/{self.output_file}.vtu", "w") as f:
      f.write(outputstring)
    if input_labels != []:
      print(
        f"| OUTPUT: Check metadata of `{self.output_file}.vtu` in `{self.output_dir}/`",
        "for sum of properties that was replaced.",
      )
class DynamicWorkerManager:
  """
  Use @staticmethod to avoid pickling issues in Windows,
  for worker functions that require pickling
  """
  def __init__(
    self,
    task_handlers: Dict[str, Callable[[Any], Any]],
    num_workers: int = int(os.getenv("NUM_CORES", multiprocessing.cpu_count())),
    method_buffer_size: int = 50,
  ):
    manager = Manager()  # Create shared manager
    self.num_workers = max(
      2, num_workers - 1
    )  # Force fewer processes than cores to reduce overhead

    self.task_queue = manager.Queue(maxsize=50)
    self.result_queue = manager.Queue()

    # # Task tracking with thread-safe counters
    # self.tasks_total = multiprocessing.Value('i', 0)
    # self.tasks_completed = multiprocessing.Value('i', 0)

    # Current method handling
    self.method_buffer_size = method_buffer_size
    self.current_method = multiprocessing.Array("c", method_buffer_size)
    self.method_lock = multiprocessing.Lock()
    self.task_handlers: Dict[str, Callable[[Any], Any]] = manager.dict(
      task_handlers or {}
    )
    self.worker_barrier = multiprocessing.Barrier(
      self.num_workers
    )  # Barrier for method switch synchronization

    # Initialize with first available method
    initial_method = next(iter(task_handlers.keys()))
    self._update_current_method(initial_method)

    self.workers: list[multiprocessing.Process] = []
  def _update_current_method(self, method_name: str) -> bool:
    """
    Safely update the current method in shared memory
    """
    encoded = method_name.encode("utf-8") + b"\0"
    if len(encoded) > self.method_buffer_size:
      raise ValueError(
        f"Method name exceeds buffer size ({self.method_buffer_size} bytes)"
      )

    with self.method_lock:
      # print(f"DEBUG: Updating method to '{method_name}' (Encoded: {encoded})")
      self.current_method[:] = b"\0" * self.method_buffer_size  # Clear buffer
      self.current_method[: len(encoded)] = encoded  # Write new method

    for index in range(self.num_workers):
      self.task_queue.put("SWITCH")
    # # Verify the update
    # with self.method_lock:
    #   print(f"DEBUG: After update, current method buffer: {self.current_method}")
    return True
  @staticmethod
  def worker_loop(
    task_queue: multiprocessing.Queue,
    result_queue: multiprocessing.Queue,
    current_method: multiprocessing.Array,
    method_lock: multiprocessing.Lock,
    handlers: Dict[str, Callable],
    buffer_size: int,
    worker_barrier: multiprocessing.Barrier,
  ):
    """
    Worker process main loop
    """
    while True:
      try:
        task = task_queue.get(timeout=0.5)

        if task == "SWITCH":
          with method_lock:
            method_bytes = bytes(
              current_method[:buffer_size]
            )  # Read raw bytes
            null_pos = method_bytes.find(b"\0")  # Find null terminator
            current_method_name = (
              method_bytes[:null_pos].decode("utf-8")
              if null_pos != -1
              else method_bytes.decode("utf-8")
            )
          # print(f"DEBUG: Read method name: '{current_method_name}' (Raw: {method_bytes})")
          handler = handlers.get(current_method_name)
          if not handler:
            # print(f"DEBUG: Read method name: '{current_method_name}' (Raw: {method_bytes})")
            print(f"Invalid handler: {current_method_name}")
            result_queue.put(
              f"ERROR: Invalid handler {current_method_name}"
            )
            continue
          # print(multiprocessing.current_process().name, "Waiting")
          worker_barrier.wait()  # Ensure synchronization so that all workers get the switch message
          # print(multiprocessing.current_process().name, "Continuing")
          continue
        elif task == "DIE":  # Kill switch
          break

        try:
          result = handler(task)
          result_queue.put(result)

        except Exception as e:
          print(f"Task failed: {task} - {str(e)}")
          result_queue.put(f"ERROR: {task} - {str(e)}")

      except queue.Empty:
        continue
      except Exception as e:
        print(f"Worker crash: {str(e)}")
        break
  @staticmethod
  def check_worker(input_data, debug_key) -> bool:
    """
    Check if worker output is valid.
    """
    if (input_data is not None and input_data.any()):  
      # Use .any() to check if any element in the array is True
      return True
    else:
      print(
        "\n--------------\n"
        f"ERROR: Worker Failure at {debug_key}\n"
        "--------------\n"
      )
      return False
  def start_workers(self) -> bool:
    """
    Launch worker processes
    """
    print(f"Spawning {self.num_workers} child workers.")
    for i in range(self.num_workers):
      worker = multiprocessing.Process(
        target=self.worker_loop,
        args=(
          self.task_queue,
          self.result_queue,
          self.current_method,
          self.method_lock,
          self.task_handlers,
          self.method_buffer_size,
          self.worker_barrier,
        ),
        name=f"Worker-{i+1}",
        daemon=True,
      )
      worker.start()
      self.workers.append(worker)
    return True
  def switch_handler(self, new_method: str):
    """
    Switch all workers to use new handler method
    """
    if new_method not in self.task_handlers:
      raise ValueError(f"Handler '{new_method}' not registered")

    self._update_current_method(new_method)
    # print(f"Successfully switched to handler: {new_method}")
  def add_task(self, task: Any) -> None:
    """
    Add task to processing queue
    """
    # with self.tasks_total.get_lock():
    #   self.tasks_total.value += 1
    self.task_queue.put(task)
  def get_results(self, total_job_number: int) -> list:
    """
    Collect results from completed tasks
    """
    results = [None] * total_job_number
    received = 0
    while received < total_job_number:
      while not self.result_queue.empty():
        job_id, result = self.result_queue.get()
        results[job_id] = result
        received += 1
      else:
        print(f"Progress: {received}/{total_job_number}", end="\r")
      time.sleep(0.5)
    print(f"Collected {len(results)} results.")
    return results
  def shutdown(self, timeout: float = 0.2):
    """
    Gracefully shutdown all workers
    """
    if not self.result_queue.empty():
      print("\n-------------------\nDEVELOPER ERROR: Reminents found in worker `results_queue`\nTOO BAD\n-------------------\n")
    print("Poisoning all child workers...")
    if sys.stdout.encoding.lower() == "utf-8":
      print("⚠️ DO NOT CLOSE!", end="\r")
    else:
      print("DO NOT CLOSE!", end="\r")
    # Distribute poison pill
    for index in range(self.num_workers):
      self.task_queue.put("DIE")
    time.sleep(0.5)
    for worker in self.workers:
      worker.join(timeout)
      if worker.is_alive():
        print(f"Terminating worker {worker.name}")
        worker.terminate()
    self.workers.clear()

class GraphGenerator:
  """
  Class to generate and save histograms from mesh data.

  Inputs:
    - `title` (string)    : Title of Graph
    - `output_dir` (string) : Directory Name to save graphs into
  """
  _module_plt = None  # Class level attributes for lazy module imports
  _module_gridspec = None
  def __init__(self, title="Scatter Plots", output_dir="analysis", save_graph=True):
    """
    Initialize the GraphGenerator class.

    Args:
      title (str, optional)    : Title of the graph. Defaults to 'Scatter Plots'.
      output_dir (str, optional) : Directory to save graphs. Defaults to 'analysis'.
      save_graph (bool, optional): Whether to save the graph. Defaults to True.
    """
    self.title = title
    self.output_dir = output_dir

    self.__class__.get_modules()

    if save_graph:
      os.makedirs(self.output_dir, exist_ok=True)
  @classmethod
  def get_modules(cls):
    """
    Lazily import required modules (matplotlib.pyplot and matplotlib.gridspec) if not
    already imported.
    """
    if cls._module_plt is None:
      import matplotlib.pyplot as plt

      cls._module_plt = plt
    if cls._module_gridspec is None:
      import matplotlib.gridspec as gridspec

      cls._module_gridspec = gridspec
  def generateHistograms(self, x_names, y_names, mesh, savefilename, show=False):
    """
    Generate histograms based on mesh data.

    Args:
      x_names (list)     : List of x-axis labels.
      y_names (list)     : List of y-axis labels.
      mesh (numpy.ndarray) : Mesh data for plotting.
      savefilename (str)   : Filename to save the graph.
      show (bool, optional): Whether to display the graph. Defaults to False.
    """
    if mesh is None:
      print(f"Mesh is None for {savefilename}, skipping graph generation.")
      return
    plt = self.__class__._module_plt
    gridspec = self.__class__._module_gridspec

    fig = plt.figure(figsize=(20, 10))
    gs = gridspec.GridSpec(2, 2, figure=fig)

    for index in range(4):
      # Create histograms
      scatter_ax = fig.add_subplot(gs[index])

      if (x_names[index] != "faces") and (y_names[index] != "faces"):
        hist_x = fig.add_subplot(gs[index], sharex=scatter_ax, frameon=False)
        hist_y = fig.add_subplot(gs[index], sharey=scatter_ax, frameon=False)
        scatter_ax.scatter(mesh[index], mesh[index + 4, :])
        hist_x.hist(
          mesh[index],
          bins=30,
          weights=mesh[index + 4, :],
          alpha=0.5,
          orientation="vertical",
        )
        hist_y.hist(
          mesh[index + 4, :],
          bins=30,
          weights=mesh[index, :],
          alpha=0.5,
          color="grey",
          orientation="horizontal",
        )
        hist_x.axis("off")
        hist_y.axis("off")
        scatter_ax.set_xlabel(x_names[index])
        scatter_ax.set_ylabel(y_names[index])
        scatter_ax.grid(True)
      elif x_names[index] == "faces":
        hist_x = fig.add_subplot(gs[index], sharex=scatter_ax, frameon=False)
        hist_y = fig.add_subplot(gs[index], sharey=scatter_ax, frameon=True)
        hist_y.hist(
          mesh[index + 4, :],
          bins=30,
          alpha=0.7,
          orientation="horizontal",
          edgecolor="black",
        )
        scatter_ax.axis("off")
        hist_x.axis("off")
        hist_y.set_title(f"{x_names[index]} vs {y_names[index]}")
        hist_y.set_xlabel(x_names[index])
        hist_y.set_ylabel(y_names[index])
        hist_y.grid(True)
      elif y_names[index] == "faces":
        hist_x = fig.add_subplot(gs[index], sharey=scatter_ax, frameon=True)
        hist_y = fig.add_subplot(gs[index], sharey=scatter_ax, frameon=False)
        hist_x.hist(
          mesh[index + 4, :],
          bins=30,
          alpha=0.7,
          orientation="vertical",
          edgecolor="black",
        )
        scatter_ax.axis("off")
        hist_y.axis("off")
        hist_x.set_title(f"{x_names[index]} vs {y_names[index]}")
        hist_x.set_xlabel(x_names[index])
        hist_x.set_ylabel(y_names[index])
        hist_x.grid(True)
    fig.text(
      0.99,
      0.98,
      f' {__title__} | {(datetime.now()).strftime("%Y-%m-%d %H:%M:%S")}',
      fontsize=9,
      ha="right",
    )
    fig.suptitle(self.title)
    plt.tight_layout()
    if show:
      if NON_INTERACTIVE_MODE:
        print(
          "\n--------------\n"
          "PLOT ERROR: NON_INTERACTIVE_MODE detected/\n"
          " Cannot show plot - can only save plots.\n"
          "\t- use 'export NON_INTERACTIVE_MODE=false' to use Interactive Mode.\n"
          "--------------\n"
        )
      else:
        plt.show()
    else:
      plt.savefig(f"{self.output_dir}/{savefilename}.png")
    plt.close(fig)
  def generateScatteredColorMap(
    self, x_names, y_names, mesh, savefilename, show=False
  ):
    """
    Generate scatter plots with color mapping based on mesh data.

    Args:
      x_names (list)     : List of x-axis labels.
      y_names (list)     : List of y-axis labels.
      mesh (numpy.ndarray) : Mesh data for plotting.
      savefilename (str)   : Filename to save the graph.
      show (bool, optional): Whether to display the graph. Defaults to False.
    """
    from mpl_toolkits.axes_grid1.inset_locator import inset_axes

    if mesh is None:
      print(f"Mesh is None for {savefilename}, skipping graph generation.")
      return
    plt = self.__class__._module_plt
    gridspec = self.__class__._module_gridspec

    fig = plt.figure(figsize=(20, 10))
    gs = gridspec.GridSpec(2, 2, figure=fig)

    for index in range(4):
      # Create Density Plots
      densityPlot = fig.add_subplot(gs[index])

      if (x_names[index] != "faces") and (y_names[index] != "faces"):

        x = mesh[index, :]
        y = mesh[index + 4, :]
        density, xedges, yedges = np.histogram2d(x, y, bins=50, density=True)

        # Normalize density 0 - 100
        density = (
          (density - density.min()) / (density.max() - density.min()) * 100
        )

        xcenters = (xedges[:-1] + xedges[1:]) / 2
        ycenters = (yedges[:-1] + yedges[1:]) / 2

        denPlot = densityPlot.contourf(
          xcenters, ycenters, density.T, cmap="terrain", levels=20
        )

        densityPlot.set_xlabel(x_names[index])
        densityPlot.set_ylabel(y_names[index])
        densityPlot.grid(True)

        # Add miniature colorbar and legends
        axins = inset_axes(
          densityPlot,
          width="1%",
          height="30%",
          loc=3,
          bbox_to_anchor=[0.9, 0.6, 1, 1],
          bbox_transform=densityPlot.transAxes,
        )
        # Create colorbar for the current subplot's contour plot
        cbar = plt.colorbar(denPlot, cax=axins, ticks=np.linspace(0, 100, 5))
        cbar.set_label("Density", color="white")
        cbar.ax.tick_params(colors="white")

      elif x_names[index] == "faces":
        hist_x = fig.add_subplot(gs[index], sharex=densityPlot, frameon=False)
        hist_y = fig.add_subplot(gs[index], sharey=densityPlot, frameon=True)
        hist_y.hist(
          mesh[index + 4, :],
          bins=30,
          alpha=0.7,
          orientation="horizontal",
          edgecolor="black",
        )
        densityPlot.axis("off")
        hist_x.axis("off")
        hist_y.set_title(f"{x_names[index]} vs {y_names[index]}")
        hist_y.set_xlabel(x_names[index])
        hist_y.set_ylabel(y_names[index])
        hist_y.grid(True)
      elif y_names[index] == "faces":
        hist_x = fig.add_subplot(gs[index], sharey=densityPlot, frameon=True)
        hist_y = fig.add_subplot(gs[index], sharey=densityPlot, frameon=False)
        hist_x.hist(
          mesh[index + 4, :],
          bins=30,
          alpha=0.7,
          orientation="vertical",
          edgecolor="black",
        )
        densityPlot.axis("off")
        hist_y.axis("off")
        hist_x.set_title(f"{x_names[index]} vs {y_names[index]}")
        hist_x.set_xlabel(x_names[index])
        hist_x.set_ylabel(y_names[index])
        hist_x.grid(True)
    fig.text(
      0.99,
      0.98,
      f' {__title__} | {(datetime.now()).strftime("%Y-%m-%d %H:%M:%S")}',
      fontsize=9,
      ha="right",
    )
    fig.suptitle(self.title)
    plt.tight_layout()
    if show:
      if NON_INTERACTIVE_MODE:
        print(
          "\n--------------\n"
          "PLOT ERROR: NON_INTERACTIVE_MODE detected/\n"
          " Cannot show plot - can only save plots.\n"
          "\t- use 'export NON_INTERACTIVE_MODE=false' to use Interactive Mode.\n"
          "--------------\n"
        )
      else:
        plt.show()
    else:
      plt.savefig(f"{self.output_dir}/{savefilename}.png")
    plt.close(fig)
  def generateBinAvgHeatmap(
    self, x_names, y_names, results, savefilename, show=False
  ):
    """
    Generate Scattered Plots but with Color Mapping based on mesh data.
    Useage: requires entire `results` array instead of mesh!
    - Default set for this :
        X = ['gaussCurvature', 'meanCurvature', '_R9', '_DOPS']
        Y = ['_DOPE', 'nothing', 'nothing', 'nothing']

    Args:
      x_names (list)     : List of x-axis labels.
      y_names (list)     : List of y-axis labels.
      results (numpy.ndarray): Results array for plotting.
      savefilename (str)  : Filename to save the graph.
      show (bool, optional): Whether to display the graph. Defaults to False.

    Implementation:
      - Average of `results` used to create 2D bins
      - `result` z-values are sorted into bins to create `z-matrix` per vtu file.
       Values are averaged, if more than 1 z-value per bin.
      - `z-matrix`s is averaged across vtu files which is finally plotted.
    """
    from mpl_toolkits.axes_grid1.inset_locator import inset_axes

    plt = self.__class__._module_plt
    gridspec = self.__class__._module_gridspec

    if len(results.shape) < 3:
      print(
        "\n----------------------------\n"
        "I/O ERROR: Useage input `results` array from super().module\n"
        " in GraphGenerator::generateBinAvgHeatmap."
        "\n----------------------------\n"
      )

    mesh = np.average(results, axis=0)  # used only to create bins
    if mesh is None:
      print(f"Mesh is None for {savefilename}, skipping graph generation.")
      return

    # fig = plt.figure(figsize=(20, 10))
    fig = plt.figure(figsize=(10, 12))
    gs = gridspec.GridSpec(2, 2, figure=fig)

    for index in range(4):
      # Create Density Plots
      densityPlot = fig.add_subplot(gs[index])

      if index == 0:
        x_scaling = 1
        y_scaling = 1
        x_data = mesh[0, :]
        y_data = -mesh[
          1, :
        ]  # Curvature in organl opposite of standard sign convention

        # Define the number of bins for x and y axes
        num_bins_x = 40
        num_bins_y = 40

        # Define the bin edges for x and y
        y_bins = np.linspace(y_data.min(), y_data.max(), num_bins_y + 1)
        y_indices = np.digitize(y_data, y_bins)  # Bin y_data into y_bins
        x_bins = np.linspace(x_data.min(), x_data.max(), num_bins_x + 1)
        x_indices = np.digitize(x_data, x_bins)  # Bin x_data into x_bins

        ## Modify this to clamp x-axis
        # # Define the bin edges for x with boundaries -0.05 to 0.2
        # x_bins = np.linspace(-0.005, 0.02, num_bins_x + 1)
        # x_indices = np.digitize(x_data, x_bins)
        # # Adjust indices for data outside the bin edges
        # x_indices[x_data < x_bins[0]] = 1         # Assign to the first bin
        # x_indices[x_data > x_bins[-1]] = len(x_bins) - 1  # Assign to the last bin

        z_matrix = []
        for file in range(results.shape[0]):
          z_data = results[file, 2, :] / 0.50 - 1.0

          # Initialize an array to store the average z values
          temp_matrix = np.zeros((num_bins_x, num_bins_y))

          # Calculate the average z for each 2D bin
          for i in range(1, num_bins_x + 1):
            for j in range(1, num_bins_y + 1):
              bin_mask = (x_indices == i) & (y_indices == j)
              bin_values = z_data[bin_mask]
              if len(bin_values) > 0:
                temp_matrix[i - 1, j - 1] = bin_values.mean()

          z_matrix.append(temp_matrix)

        z_avg = np.average(z_matrix, axis=0)
        # Plot the 2D histogram with the average z values
        # pcm = densityPlot.pcolormesh(x_bins, y_bins, z_avg.T, cmap='terrain', shading='auto')
        pcm = densityPlot.imshow(
          z_avg.T,
          extent=[
            x_bins[0] * x_scaling,
            x_bins[-1] * x_scaling,
            y_bins[0] * y_scaling,
            y_bins[-1] * y_scaling,
          ],
          origin="lower",
          cmap="seismic",
          interpolation="bilinear",  # Smooth interpolation
          aspect="auto",  # Adjust aspect ratio
          vmin=-1.1,
          vmax=1.1,
        )
        # Add an inset colorbar inside the plot
        cbar_ax = inset_axes(
          densityPlot,
          width="2.5%",
          height="30%",
          loc=1,
          bbox_to_anchor=[-0.15, -0.3, 1, 1],
          bbox_transform=densityPlot.transAxes,
        )
        cbar = plt.colorbar(pcm, cax=cbar_ax)
        cbar.set_label(r"$\Gamma(R_9)$", fontsize=13)  # color='white',
        cbar.ax.tick_params(labelsize=13)

        # # Set labels and title
        # densityPlot.set_xlabel(x_names[0])
        # densityPlot.set_ylabel(x_names[1])
        densityPlot.set_xlabel(r"K$_G$ (nm$^{-2}$)", fontsize=14)
        densityPlot.set_ylabel(r"H (nm$^{-1}$)", fontsize=14)
        densityPlot.tick_params(axis="x", labelsize=14)
        densityPlot.tick_params(axis="y", labelsize=14)
        # Define the x range for the line
        x_line = np.linspace(
          x_bins[0], x_bins[-1], 500
        )  # Generate 500 points within the x_bins range
        y_line = np.sqrt(x_line)  # Calculate y values for y^2 = x

        # Add the line to the densityPlot
        densityPlot.plot(
          x_line * x_scaling,
          y_line * y_scaling,
          color="black",
          linestyle="--",
          linewidth=2,
          label=r"$H^2 = K_G$",
          alpha=0.5,
        )

        # Optionally, add the reflection of y^2 = x for negative x values
        y_line_neg = -np.sqrt(x_line)
        densityPlot.plot(
          x_line * x_scaling,
          y_line_neg * y_scaling,
          color="black",
          linestyle="--",
          linewidth=2,
          alpha=0.5,
        )

        # Add a legend to the plot
        densityPlot.legend(loc="upper right", fontsize=13, facecolor="white")

      elif index == 1:
        x_data = mesh[3, :] / 3.8506 - 1.0  # DOPS
        y_data = mesh[4, :] / 11.5517 - 1.0  # DOPE

        # Define the number of bins for x and y axes
        num_bins_x = 40
        num_bins_y = 40

        # Define the bin edges for x and y
        x_bins = np.linspace(x_data.min(), x_data.max(), num_bins_x + 1)
        x_indices = np.digitize(x_data, x_bins)  # Bin x_data into x_bins
        y_bins = np.linspace(y_data.min(), y_data.max(), num_bins_y + 1)
        y_indices = np.digitize(y_data, y_bins)  # Bin y_data into y_bins

        ## Modify this to clamp y-axis
        # # Define the bin edges for y
        # y_bins = np.linspace(-0.3, y_data.max(), num_bins_y + 1)
        # y_indices = np.digitize(y_data, y_bins)
        # # Adjust indices for data outside the bin edges
        # y_indices[y_data < y_bins[0]] = 1         # Assign to the first bin
        # y_indices[y_data > y_bins[-1]] = len(y_bins) - 1  # Assign to the last bin

        z_matrix = []
        for file in range(results.shape[0]):
          z_data = results[file, 2, :] / 0.55 - 1.0

          # Initialize an array to store the average z values
          temp_matrix = np.zeros((num_bins_x, num_bins_y))

          # Calculate the average z for each 2D bin
          for i in range(1, num_bins_x + 1):
            for j in range(1, num_bins_y + 1):
              bin_mask = (x_indices == i) & (y_indices == j)
              bin_values = z_data[bin_mask]
              if len(bin_values) > 0:
                temp_matrix[i - 1, j - 1] = bin_values.mean()

          z_matrix.append(temp_matrix)

        z_avg = np.average(z_matrix, axis=0)
        # Plot the 2D histogram with the average z values
        # pcm = densityPlot.pcolormesh(x_bins, y_bins, z_avg.T, cmap='terrain', shading='auto')
        pcm = densityPlot.imshow(
          z_avg.T,
          extent=[x_bins[0], x_bins[-1], y_bins[0], y_bins[-1]],
          origin="lower",
          cmap="seismic",
          interpolation="bilinear",  # Smooth interpolation
          aspect="auto",  # Adjust aspect ratio
          vmin=-1.1,
          vmax=1.1,
        )
        # Add an inset colorbar inside the plot
        cbar_ax = inset_axes(
          densityPlot,
          width="2.5%",
          height="30%",
          loc=1,
          bbox_to_anchor=[-0.15, -0.3, 1, 1],
          bbox_transform=densityPlot.transAxes,
        )
        cbar = plt.colorbar(pcm, cax=cbar_ax)
        cbar.set_label(r"$\Gamma(R_9)$", fontsize=13)  # color='white',
        cbar.ax.tick_params(labelsize=13)

        # ## Set labels and title
        # densityPlot.set_xlabel(x_names[3])
        # densityPlot.set_ylabel(y_names[0])
        densityPlot.set_xlabel(r"$\Gamma(DOPS)$", fontsize=14)
        densityPlot.set_ylabel(r"$\Gamma(DOPE)$", fontsize=14)
        # densityPlot.set_xlim(-0.3, 0.3)
        # densityPlot.set_ylim(-0.5, 0.5)
        densityPlot.tick_params(axis="x", labelsize=14)
        densityPlot.tick_params(axis="y", labelsize=14)

        ## Add a legend to the plot
        # densityPlot.legend(loc='upper right', fontsize=13, facecolor='white')

      else:
        if (x_names[index] != "faces") and (y_names[index] != "faces"):
          x = mesh[index, :]
          y = mesh[index + 4, :]
          density, xedges, yedges = np.histogram2d(
            x, y, bins=50, density=True
          )

          # Normalize density 0 - 100
          density = (
            (density - density.min())
            / (density.max() - density.min())
            * 100
          )

          xcenters = (xedges[:-1] + xedges[1:]) / 2
          ycenters = (yedges[:-1] + yedges[1:]) / 2

          denPlot = densityPlot.contourf(
            xcenters, ycenters, density.T, cmap="terrain", levels=20
          )
          densityPlot.set_xlabel(x_names[index])
          densityPlot.set_ylabel(y_names[index])
          densityPlot.grid(True)

          # Add miniature colorbar and legends
          axins = inset_axes(
            densityPlot,
            width="1%",
            height="30%",
            loc=3,
            bbox_to_anchor=[0.9, 0.6, 1, 1],
            bbox_transform=densityPlot.transAxes,
          )
          # Create colorbar for the current subplot's contour plot
          cbar = plt.colorbar(
            denPlot, cax=axins, ticks=np.linspace(0, 100, 5)
          )
          cbar.set_label("Density", color="white")
          cbar.ax.tick_params(colors="white")

        elif x_names[index] == "faces":
          hist_x = fig.add_subplot(
            gs[index], sharex=densityPlot, frameon=False
          )
          hist_y = fig.add_subplot(
            gs[index], sharey=densityPlot, frameon=True
          )
          hist_y.hist(
            mesh[index + 4, :],
            bins=30,
            alpha=0.7,
            orientation="horizontal",
            edgecolor="black",
          )
          densityPlot.axis("off")
          hist_x.axis("off")
          hist_y.set_title(f"{x_names[index]} vs {y_names[index]}")
          hist_y.set_xlabel(x_names[index])
          hist_y.set_ylabel(y_names[index])
          hist_y.grid(True)
        elif y_names[index] == "faces":
          hist_x = fig.add_subplot(
            gs[index], sharey=densityPlot, frameon=True
          )
          hist_y = fig.add_subplot(
            gs[index], sharey=densityPlot, frameon=False
          )
          hist_x.hist(
            mesh[index + 4, :],
            bins=30,
            alpha=0.7,
            orientation="vertical",
            edgecolor="black",
          )
          densityPlot.axis("off")
          hist_y.axis("off")
          hist_x.set_title(f"{x_names[index]} vs {y_names[index]}")
          hist_x.set_xlabel(x_names[index])
          hist_x.set_ylabel(y_names[index])
          hist_x.grid(True)

    fig.text(
      0.99,
      0.98,
      f'{__title__} | {(datetime.now()).strftime("%Y-%m-%d %H:%M:%S")}',
      fontsize=9,
      ha="right",
    )
    # fig.suptitle(f' {__title__} | {(datetime.now()).strftime("%Y-%m-%d %H:%M:%S")}', fontsize=11, ha='right', x=0.95)
    fig.suptitle(self.title)
    plt.tight_layout()
    if show:
      if NON_INTERACTIVE_MODE:
        print(
          "\n--------------\n"
          "PLOT ERROR: NON_INTERACTIVE_MODE detected/\n"
          " Cannot show plot - can only save plots.\n"
          "\t- use 'export NON_INTERACTIVE_MODE=false' to use Interactive Mode.\n"
          "--------------\n"
        )
      else:
        plt.show()
    else:
      plt.savefig(f"{self.output_dir}/{savefilename}.png")
    plt.close(fig)
  def plot_report_log(self, parsed_data):
    """
    Plot a report log with normalized and smoothed data.

    Args:
      parsed_data (tuple)  : Tuple containing transposed data and labels.
    """

    def normalize_to_100(data):
      # Normalize function to scale values between 0 and 100
      min_val = np.min(data)
      extremum_diff = np.max(data) - min_val
      if extremum_diff < 1e-2:
        extremum_diff = 1
      return [(val - min_val) / (extremum_diff) * 100 for val in data]

    plt = self.__class__._module_plt
    from scipy.ndimage import gaussian_filter1d

    transposed_data, labels = parsed_data

    x_data = transposed_data[0]

    # Define the labels for each dataset
    colors = [
      "#d62728",
      "#e377c2",
      "#ff7f0e",
      "#2ca02c",
      "#9467bd",
      "#8c564b",
      "#1f77b4",
      "#7f7f7f",
      "#bcbd22",
      "#17becf",
      "#ffbb78",
    ]
    linestyles = ["-", "-", "-", "-", "-", "-", "-", "-", "-", "-", "--"]

    ## Process Data subplot 1
    normalized_transposed_data = (
      transposed_data.copy()
    )  # [normalize_to_100(arr) for arr in transposed_data[2:]]
    smooth_transposed_data = [
      gaussian_filter1d(arr, 50) for arr in normalized_transposed_data[:]
    ]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8))

    ## Create subplot 1
    # ----------------------
    ax1.set_yscale("log")
    for i in range(1, len(labels)):
      ax1.plot(
        x_data, normalized_transposed_data[i], color=colors[i % 11], alpha=0.3
      )  # Total Energy
      ax1.plot(
        x_data, smooth_transposed_data[i], color=colors[i % 11], label=labels[i]
      )

    # # Calculate min and max of smooth_transposed_data for indices 1 and beyond
    # y_min = min([min(smooth_transposed_data[i]) for i in range(1, len(labels))]) -100
    # y_max = max([max(smooth_transposed_data[i]) for i in range(1, len(labels))]) +100

    # # Set the y-axis limits
    # ax1.set_ylim(y_min, y_max)

    # Set labels and title for the first subplot
    ax1.set_xlabel("Steps")
    ax1.set_ylabel("Actual Value (log)")
    ax1.set_title(f"{self.title} - Energy Data")
    # ax1.set_ylim(bottom=1.0)
    ax1.legend()
    ax1.grid(True)

    # Smooth the data using a Gaussian filter

    ## Create subplot 2
    # ----------------------
    normalized_transposed_data = [normalize_to_100(arr) for arr in transposed_data]
    for i in range(1, len(labels)):
      ax2.plot(
        x_data, normalized_transposed_data[i], color=colors[i % 11], alpha=0.3
      )

    # Moving average
    smooth_transposed_data = [
      gaussian_filter1d(arr, 50) for arr in normalized_transposed_data
    ]
    for i in range(1, len(labels)):
      ax2.plot(
        x_data,
        smooth_transposed_data[i],
        color=colors[i % 11],
        label=labels[i],
        linestyle=linestyles[i % 11],
      )

    # Set labels and title for the second subplot
    ax2.set_xlabel("Steps")
    ax2.set_ylabel("Normalized Value")
    ax2.set_title(f"{self.title} - Normalized Data")
    ax2.legend()
    ax2.grid(True)

    # Adjust layout for better spacing
    plt.tight_layout()

    # Show the plot
    if NON_INTERACTIVE_MODE:
      print(
        "\n--------------\n"
        "PLOT ERROR: NON_INTERACTIVE_MODE detected/\n"
        " Cannot show plot - can only save plots.\n"
        "\t- use 'export NON_INTERACTIVE_MODE=false' to use Interactive Mode.\n"
        "--------------\n"
      )
    else:
      plt.show()

class Analyser:
  """
  Parent class for other analyers.
  Uses Multiprocessing to parallel parse different files.
  - Use graph_title='None' to skip initializing GraphGenerator
  - Can be overloaded with another instance of `Analyser` to copy all attributes.
    doesn't make sense to do this if input files change!

  Attributes:
  - files_to_process (list(str)) - list of path to all .vtu files to be processed
  - input_directory (str) - input directory path wrt cwd containing .vtu files
  - x_names (list(str)) - for plotting in x-axis
  - y_names (list(str)) - for plotting in y-axis
  - avgFilesOverFiles (int) - number of files to choose from in `input_directory`
               - use slicing integer convention
  - output_dir (str) - path wrt to cwd to save analyzed files / graphs, etc
  - otherOptions (str) - open to interpretation at inherited class level
  - graphName (str) - Name of the graph generated, 'None' will result in no graph initialization
  - mesh_array (np.array(MeshData)) - Stores all data from `files_to_process`
  - _print_header_summary (str) - Header summary for for the instance class.

  - control_input_path (int) - user choose between .vtu files in cwd (1) or given `input_path` (2 - default)
  - graph_generator (GraphGenerator) - Instance of GraphGenerator class
  - file_handler (FileHandler) - Instance of FileHandler class

  - worker_manager (DynamicWorkerManager) - Manages all multiprocessing workers
  - shm_mesh_array (SharedMemory) - mesh_array as a shared buffer memory
  - mesh_array_byte_size (int) - byte size of mesh_array for retrival
  """
  def __init__(
    self,
    x_names=None,
    y_names=None,
    input_path="output",
    avgFilesOverFiles=-200,
    graph_title="",
    other_options="",
    output_dir="analysis",
    other_instance=None,
    print_header_summary="",
  ):
    if isinstance(other_instance, Analyser):  # Check if another instance is passed
      # Copy all attributes from the existing instance
      if isinstance(other_instance, PrintMeanStd_Analyser):
        print("\n\nDEVELOPER ERROR: Cannot copy attributes from PrintMeanStd_Analyser - many functions overloaded over `Analyser` class!\n\n")
        exit(1)
      self.__dict__.update(other_instance.__dict__)
      Analyser._ref_count += 1
    else:
      Analyser._ref_count = (
        1  # Classlevel attribute to trigger __del__ when its 0
      )
      self.input_directory = input_path
      self.x_names = x_names or [
        "c0",
        "meanCurvature",
        "gaussCurvature",
        "kappag",
      ]
      self.y_names = y_names or [
        "gaussCurvature",
        "kappag",
        "c0",
        "meanCurvature",
      ]
      self.avgFilesOverFiles = avgFilesOverFiles
      self.control_input_path = -1
      self.otherOptions = other_options
      self._print_header_summary = print_header_summary
      self.file_handler = FileHandler(input_path, output_dir=output_dir)

      # Checkpoint for input_directory
      if not os.path.exists(input_path):
        print(
          "\n-------------------\n"
          f"I/O ERROR: Directory: {input_path} doesn't exist!\n"
          "FIX-\n"
          "\t- Add the right name for `inpDirectory` variable in this sourcecode!\n"
          "\n-------------------\n"
        )
        exit(1)  # Return an empty list or handle as needed
      self.compile_file_names()
      self.print_summary()
      
      ## Initialize multiProcesses and
      self.worker_manager = DynamicWorkerManager(
        task_handlers={
          "parseVTU": self.worker_parse_vtus,
          "MainWorker": self.worker,  # Reserved for moduler
        },
      )
      self.worker_manager.start_workers()

      self.initiate_parsing(control_inp_path=-1)  # Parse VTU files

      # # make self.mesh_array as shm
      # mesh_bytes = pickle.dumps(self.mesh_array)   # Serialize mesh_array
      # self.mesh_array_byte_size = len(mesh_bytes)
      # self.shm_mesh_array = SharedMemory(create=True, size=self.mesh_array_byte_size)   # Create shared memory block
      # self.shm_mesh_array.buf[: len(mesh_bytes)] = mesh_bytes   # Copy serialized data into shared memory

    self.x_names = x_names or self.x_names
    self.y_names = y_names or self.y_names
    self.avgFilesOverFiles = (
      avgFilesOverFiles if avgFilesOverFiles != -200 else self.avgFilesOverFiles
    )
    self.output_dir = output_dir or self.output_dir
    self.otherOptions = other_options or self.otherOptions

    if graph_title.lower() != "none":
      self.graphName = graph_title
      self.graph_generator = GraphGenerator(f"Average Over {avgFilesOverFiles}")

    if (
      ("GaussEnergy" in self.x_names)
      or ("CurvEnergy" in self.y_names)
      or ("GaussEnergy" in self.x_names)
      or ("CurvEnergy" in self.y_names)
    ):
      print(
        "\n--------------\n"
        "Warning: Energies calculated from values in `.vtu` may not be accurate\n"
        "as some of these are averages over the facet.\n"
        "\t- An rms energy error of < 1.0 is typically observed between `Energy`\n"
        "\t  from .vtu and energy calculated from values in .vtu file!\n"
        "--------------\n"
      )
  @staticmethod
  def worker_parse_vtus(inputdata: tuple) -> tuple[int, MeshData]:
    job_id, filename, file_handler = inputdata

    mesh = file_handler.parse_file(filename)
    DynamicWorkerManager.check_worker(mesh, "Analyser.worker_parse_vtus")
    return (job_id, mesh)
  def compile_file_names(self) -> list[str]:
    """
    Compile file names according to `avgFilesOverFiles` from a directory that match a pattern.
    - if `self.avgFilesOverFiles` == 0 - will parse all files!
    """
    pattern = re.compile(r"prog0_(\d+)\.vtu")
    files = []

    for filename in os.listdir(self.input_directory):
      match = pattern.match(filename)
      if match:
        files.append((int(match.group(1)), filename))

    if len(files) == 0:
      print(
        "\n--------------\n"
        "ERROR: Found NO .vtu!\n"
        "No .vtu files found that matches the filename pattern - `prog0_(/d+)/.vtu`\n"
        "--------------\n"
      )
      exit(-1)
    files.sort()
    files = [os.path.join(self.input_directory, filename) for _, filename in files]

    if self.avgFilesOverFiles < 0:
      if -self.avgFilesOverFiles < len(files):
        files = files[self.avgFilesOverFiles :]
    elif self.avgFilesOverFiles > 0:
      files = files[0 : self.avgFilesOverFiles]
    elif self.avgFilesOverFiles == 0:       # Will parse all files
      pass
    else:
      print("\n\nDEVELOPER ERROR - unknown format in 'self.avgFilesOverFiles` in Analyser.compile_file_names.\n\n")  
    
    self.files_to_process = files
    return files
  def parse_all_files(self) -> None:
    """
    Parallel process files in `files_to_process`.
    - Currently only .vtu files supported.
    """
    print(f"\nThis instance will process {len(self.files_to_process)} files.")
    # Put all jobs in queue
    for index, filename in enumerate(self.files_to_process):
      self.worker_manager.add_task((index, filename, self.file_handler))

    # Get all results
    results = self.worker_manager.get_results(len(self.files_to_process))
    self.mesh_array: np.array = np.array(results)
    return None
  def initiate_parsing(self, control_inp_path=-1) -> None:
    """
    Checks for vtu files in current and `self.input_directory`, if both true requires user input.
    """
    file_list = glob.glob("*.vtu")
    if control_inp_path == -1 and self.control_input_path == -1:
      # second condition for Analyser overloading case
      if file_list and os.path.isdir(self.input_directory):
        control_inp_path = int(
          get_input(f"\nChoose \n1. for .vtu files in current directory\n2. for `{self.input_directory}/`\n", "int", 2)
        )
      elif file_list:
        control_inp_path = 1
      else:
        control_inp_path = 2
      self.control_input_path = control_inp_path
    elif control_inp_path != -1:
      self.control_input_path = control_inp_path

    if self.control_input_path == 1:
      self.files_to_process = file_list
      self.parse_all_files()
    elif self.control_input_path == 2:
      self.parse_all_files()
    else:
      print("\nDEVELOPER ERROR- control_input_path problem in `Analyser::head()`")
      exit(-1)
  def print_summary(self)->None:
    _docs_print = ''

    _docs_print += f"---------------------------------" + \
      f'\nSUMMARY:\n-------\nCOMMANDLINE options:\n- Choosen option: "{self.otherOptions}"\n- Average Files/Plot until: "{self.avgFilesOverFiles}"' + \
      "\n-------\nOTHER options:" + \
      f'\nDirectory to process: "{self.input_directory}/"\n\nX\t vs\t Y   plots\n' + \
      "\n".join([f"{x}\t\t{y}" for x, y in zip(self.x_names, self.y_names)]) + \
      "\nChange OTHER option in main code (towards the end) if needed!\n" + \
      f"{self._print_header_summary}" + \
      "\n---------------------------------\n"
    print(_docs_print)
  def head(self):
    pass
  @staticmethod
  def worker(inputdata: tuple) -> tuple:
    """
    Override it with inheritance worker
    """
    pass
  def check_worker(self, input_data, debug_key):
    """
    Process a single file to parse the mesh.
    """
    print(
      "DEPRECIATED in since v8.9 - use DynamicWorkerManager.check_worker instead!"
    )
    if (
      input_data is not None and input_data.any()
    ):  # Use .any() to check if any element in the array is True
      return True
    else:
      print(
        "\n--------------\n"
        f"ERROR: Worker Failure at {debug_key}\n"
        "--------------\n"
      )
      return False
  def moduler(self, input_args: tuple = (), average_output: bool = True):
    """
    Parallel process file and optionally averages the Output over files
    - input_args (tuple) - extra arguments for `worker` as a tuple
      job_id, self.mesh_array[index] - is always based by default
    """
    # Add and switch to new instructions
    self.worker_manager.task_handlers["MainWorker"] = (
      self.worker
    )  # when overloading
    self.worker_manager.switch_handler("MainWorker")

    # Add jobs
    shape = self.mesh_array.shape
    for index in range(shape[0]):
      self.worker_manager.add_task((index, self.mesh_array[index]) + input_args)

    # Get all results
    results = self.worker_manager.get_results(shape[0])

    outputData = None
    if average_output:
      for mesh in results:
        if outputData is None:
          outputData = mesh
        else:
          outputData += mesh
      outputData /= len(self.files_to_process)

    full_data = np.array(results)
    print(
      "| VERIFY THIS (no_of_files, 8 (optional), face_num (optional)): ",
      full_data.shape,
    )
    return outputData, full_data
  def shutdown(self):
    """
    Kill all child processes and release shared memory.

    """
    Analyser._ref_count -= 1
    if (Analyser._ref_count == 0):  # Only the last active instance should access this
      self.worker_manager.shutdown()

      # # Cleanup shared memory
      # self.shm_mesh_array.close()     # Erase the link by Main Process to this buffer
      # self.shm_mesh_array.unlink()    # Main process destroy shared memory segment

      if sys.stdout.encoding.lower() == "utf-8":
        print("✅ Exited Successfully")
      else:
        print("Exited Successfully")
  def __del__(self):
    ''' Redirect to shutdown() method '''
    self.shutdown()
class PrintMeanStd_Analyser(Analyser):
  """
  Parses ALL .vtu and .log file and exports full energy data.
  - Implemention optimised assuming that num of .vtu files < StepNo in .log
  """
  def __init__(
    self,
    x_names=None,
    y_names=None,
    input_path="output",
    avgFilesOverFiles=-200,
    graph_title="None",
    other_options="",
    output_dir="analysis",
    other_instance=None,
  ):
    print_header_summary = "| Overwritting X, Y values in PrintMeanStd_Analyser...\n"
    x_names = ["Ebind", "Entropy", "Energy", "Area"]
    y_names = ["Volume", "nothing", "Ener_gaussCurv", "Ener_meanCurv"]
    super().__init__(x_names, y_names, input_path, avgFilesOverFiles, graph_title, other_options, output_dir, other_instance, print_header_summary)
  @staticmethod
  def worker_parse_vtus(inputdata: tuple) -> tuple[int, MeshData]:
    '''
    Overloaded on Base class Analyser
    '''
    job_id, filename, label = inputdata

    # mesh = file_handler.parse_file(filename)
    outputData = FileHandler.advanced_load_vtu(filename, label)
    DynamicWorkerManager.check_worker(outputData, "Overloaded - PrintMean_Std.worker")
    return (job_id, outputData)
  def parse_all_files(self) -> None:
    """
    Parallel process files in `files_to_process`.
    - Currently only .vtu files supported.
    """
    print(f"\nThis instance will process {len(self.files_to_process)} files.")
    # Put all jobs in queue
    for index, filename in enumerate(self.files_to_process):
      self.worker_manager.add_task((index, filename, self.x_names + self.y_names))

    # Get all results
    results = self.worker_manager.get_results(len(self.files_to_process))
    self.mesh_array: np.array = np.array(results)
    return None
  def compile_file_names(self) -> list[str]:
    
    pattern = re.compile(r"prog0_(\d+)\.vtu")
    files = []

    for filename in os.listdir(self.input_directory):
      match = pattern.match(filename)
      if match:
        files.append((int(match.group(1)), filename))

    self._print_header_summary += "| `avgFilesOverFiles` is overidden - all .vtu files will be parsed."
    files.sort()
    # Remove the first file since prog0_1.vtu is generated as a sample
    self.files_to_process = [
      os.path.join(self.input_directory, filename) for _, filename in files
    ][1:]
    return files[1:]
  def head(
    self, input_dir_name_pattern="output", report_log_name_patter="troubleshoot"
  ):
    """
    Run the file processing in multiple processes.
    - Adds zeros if 'keyword' not present in 'report.log'
    """
    print("\nRunning PrintMeanStd_Analyser...")
    print("DEVEOPER TODO FIX: Index error if only fraction of files are selected")
    self.print_summary()
    file_numbering = self.compile_file_names()

    results = self.mesh_array

    ## Parse .log file and combine outputs
    # ------------------
    filename = f'{report_log_name_patter}{re.sub(rf"^{input_dir_name_pattern}", "", self.input_directory)}.log'
    # filename = f'{report_log_name_patter}{re.sub(r"^output", "", self.input_directory)}.log'

    # Check if the file exists
    if not os.path.exists(filename):
      print(
        "\n-------------------\n"
        "I/O ERROR: File doesn't exist or name format doesn't match!\n"
        "FIX-\n"
        f"\t1.1) .vtu containing folder name should be with `{input_dir_name_pattern}[anything]` (start with '{input_dir_name_pattern}'. Eg: `{input_dir_name_pattern}III`)\n"
        f"\t1.2) .log should be named `{report_log_name_patter}[anything].txt. [anything] should match the 'output' folder!"
        f"     Eg: {report_log_name_patter}III.txt\n"
        "   OR\n"
        "\t2.1) Change `input_dir_name_pattern` and `report_log_name_patter`inputs in `PrintMean_Std_Analyser:head()`\n"
        "\n-------------------\n"
      )
      return []  # Return an empty list or handle as needed

    log_file_data, headers = self.file_handler.load_report_log(filename, 0, -1)

    # 1.0 - Pull data from report.log
    keywords = ["Step", "Constrain_E", "Interatn_E"]
    print(" | checking report.log against headers", keywords)
    membership_indices = [
      next((i for i, header in enumerate(headers) if keyword in header), -1)
      for keyword in keywords
    ]
    selected_data = {}
    for index, key in enumerate(keywords):
      if not membership_indices[index] == -1:
        selected_data[key] = log_file_data[membership_indices[index], :]
      else:         ## Adds zeros if keyword not present
        print("---------------------\n", 
             f"Cannot find '{key}' in report log\n",
              "Defaulting to zeros.\n",
              "---------------------\n")
        selected_data[key] = np.zeros_like(log_file_data[0, :])
    results = np.sum(results, axis=-1)  # Sum over all face of a .vtu file

    # 2.0 - Match stepNo in .log and with FileNo of .vtu file.
    # This is O(n + m) time complexity
    membership_indices = []
    list1 = selected_data["Step"]  # len = n
    list2 = np.array(file_numbering)[:, 0].astype(int)  # len = m
    i, j = 0, 0  # Two pointers
    while i < len(list1) and j < len(list2):
      if list1[i] == list2[j]:
        membership_indices.append([i, j])  # Found a match
        i += 1
        j += 1  # Move both pointers since both lists are strictly increasing
      elif list1[i] < list2[j]:
        i += 1  # Move pointer in list1 (smaller value)
      else:
        j += 1  # Move pointer in list2 (smaller value)

    # import bisect   # This implementation is O(n log m) time complexity
    # list1 = np.array(file_numbering)[:, 0].astype(int)  # len = m
    # list2 = selected_data["Step"]             # len = n
    # list1_set = set(list1)        # O(1) loopup for set
    # membership_indices = [[i, bisect.bisect_left(list1, list2[i])] for i in range(len(list2)) if list2[i] in list1_set]
    # print(membership_indices)

    # 3.0 - Assemble the data for exporting
    sweep_data_storage = []
    sweep_data_storage.append( # Header for .csv file
    [
        "FileNo",
        "Area",
        "Volume",
        "CurvEnergy",
        "GaussEnergy",
        "Ebind",
        "Entropy",
        "Energy_HF",
        "ConstrEnergy",
        "Interatn_E",
        "TotalEnergy",
        "V0",
      ]
    )
    # print("results.shape", results.shape)
    # print(membership_indices)
    for loop_index, membership_data in enumerate(membership_indices):
      step_from_log, fileno_from_vtu = membership_data
      _file_no = selected_data["Step"][step_from_log]
      _area = results[fileno_from_vtu, 3]
      _volume = results[fileno_from_vtu, 4]
      _curv_E = results[fileno_from_vtu, 7]
      _gauss_E = results[fileno_from_vtu, 6]
      _ebind = results[fileno_from_vtu, 0]
      _entropy_E = -results[fileno_from_vtu, 1] # Convert entropy to mixing Energy
      _helfrich_E = results[fileno_from_vtu, 2]
      _constrain_E = selected_data[keywords[1]][step_from_log]
      _interatn_E = selected_data[keywords[2]][step_from_log]
      _total_energy = sum([ _ebind, _entropy_E, _helfrich_E, _constrain_E, _interatn_E])
      _reduced_volume = 6 * _volume * np.sqrt(np.pi)/(_area ** (3 / 2))  # Reduced Volume
      _temp = [ _file_no, _area, _volume, _curv_E, _gauss_E, _ebind, _entropy_E, _helfrich_E, _constrain_E,
        _interatn_E, _total_energy, _reduced_volume ]
      sweep_data_storage.append(_temp)

    import csv

    directory_name = os.path.basename(os.getcwd())
    with open(
      f"{self.input_directory}-{directory_name}_VtuLogFileCompiled.csv",
      "w",
      newline="",
    ) as csvfile:
      csvwriter = csv.writer(csvfile)
      # Writing the data
      csvwriter.writerows(sweep_data_storage)
class MeshAverage_Analyser(Analyser):
  """
  Aligns the mesh skeleton and averages it to get thermal average of mesh structure.
  Currently uses ICP algorithm.
  """
  @staticmethod
  def worker_ICP(inputdata: tuple) -> tuple:
    """
    Aligns a set of target vertices (point cloud) to a reference set of vertices (point cloud)
    using the Iterative Closest Point (ICP) algorithm. The algorithm iteratively finds the optimal
    transformation (rotation and translation) to minimize the distance between the target and reference points.
    REF: K. S. Arun, T. S. Huang and S. D. Blostein, "Least-Squares Fitting of Two 3-D Point Sets," in IEEE
       Transactions on Pattern Analysis and Machine Intelligence, vol. PAMI-9, no. 5, pp. 698-700, Sept.
       1987, doi: 10.1109/TPAMI.1987.4767965.

    Args:
    -  target_vertices (numpy.ndarray): A 2D array of shape (N, 3) representing the target point cloud,
                      where N is the number of target points.
    -  ref_vertices (numpy.ndarray): A 2D array of shape (M, 3) representing the reference point cloud,
                    where M is the number of reference points.
    -  max_iter (int, optional): Maximum number of iterations to run the ICP algorithm. Default is 50.
    -  tolerance (float, optional): Convergence tolerance based on the change in the alignment error
                    between iterations. Default is 1e-6.

    Returns:
    -  numpy.ndarray: The transformed target vertices after alignment.
    -  (optional) `transformation` matrix: compound transformation of rotation and translation.
                      Uncomment relevant parts!

    Notes:
      - The function assumes that `target_vertices` and `ref_vertices` are in 3D space (i.e., with 3 coordinates per point).
      - The function centers both point clouds by subtracting their respective centroids before applying the ICP algorithm.
      - Uses Singular Value Decomposition (SVD) to compute the optimal rotation matrix.
      - For better point cloud registration implementation use open3D library!
    """
    global cKDTree, R  # Cache these for reuse
    if "cKDTree" not in globals():
      from scipy.spatial import cKDTree
      from scipy.spatial.transform import Rotation as R

    # Get jobs
    job_id, ref_vertices, target_vertices = inputdata

    max_iter = 50
    tolerance = 1e-6
    compute_centroid = lambda vertices: np.mean(vertices, axis=0)
    prev_error = float("inf")

    for _ in range(max_iter):
      target_vertices -= np.mean(target_vertices, axis=0)

      # Use KD-tree for efficient closest point search
      tree = cKDTree(ref_vertices)
      distances, closest_indices = tree.query(target_vertices)
      closest_ref = ref_vertices[closest_indices]

      # Compute centroids
      centroid_target = compute_centroid(target_vertices)
      centroid_ref = compute_centroid(closest_ref)

      # Center the point sets
      target_centered = target_vertices - centroid_target
      ref_centered = closest_ref - centroid_ref

      # Compute optimal rotation using SVD
      H = np.dot(target_centered.T, ref_centered)
      U, _, Vt = np.linalg.svd(H)
      rotation_matrix = np.dot(Vt.T, U.T)

      # Ensure proper rotation matrix
      if np.linalg.det(rotation_matrix) < 0:
        Vt[-1, :] *= -1
        rotation_matrix = np.dot(Vt.T, U.T)

      # Apply transformation
      #  IMPORTANT: for OLDER version scipy < 1.4.0 use `from_dcm` else use `from_matrix`
      rotation = R.from_matrix(rotation_matrix)
      transformed_vertices = rotation.apply(target_centered) + centroid_ref

      # # Update transformation matrix
      # current_transformation = np.eye(4)
      # current_transformation[:3, :3] = rotation_matrix
      # current_transformation[:3, 3] = centroid_ref - np.dot(centroid_target, rotation_matrix)
      # transformation = np.dot(current_transformation, transformation)

      # Compute error and check for convergence
      mean_error = np.mean(
        np.linalg.norm(transformed_vertices - closest_ref, axis=1)
      )
      iter_tol = abs(prev_error - mean_error)
      if iter_tol < tolerance:
        break

      prev_error = mean_error
      target_vertices = transformed_vertices

    # print("Alignment Tolerance: ", iter_tol)
    return (job_id, target_vertices)  # , transformation
  def parallel_icp(self, vertices_data) -> np.array:
    """
    Performs ICP alignment on multiple meshes in parallel using multiprocessing.

    Distributes alignment tasks across multiple processes using shared memory
    for efficient data access. The first vertex (index 0) is used as the reference.
    - Low overhead since child processes are created only ones and batch jobs are
      submitted to each.
    - very efficient in Memory Management

    Args:
      vertices_data (numpy.ndarray): Array of vertex data for multiple meshes

    Returns:
      list: Ordered list of alignment results for each input mesh
    """
    # Switch jobs
    self.worker_manager.task_handlers["ICPmesh"] = self.worker_ICP
    self.worker_manager.switch_handler("ICPmesh")

    # Start processes
    total_jobs = len(vertices_data) - 1
    for index in range(total_jobs):
      self.worker_manager.add_task(
        (index, vertices_data[0], vertices_data[index + 1])
      )
      # self.worker_manager.add_task((index + 1, shape, shm.name))

    # Collect results
    results = self.worker_manager.get_results(total_jobs)
    return results
  @staticmethod
  def worker(inputdata: tuple) -> tuple:
    job_id, mesh = inputdata  # mesh_index same as job_id
    # job_id, mesh_bytes_length, shm_mesh_array_name = inputdata  # mesh_index same as job_id

    # # Attach to the existing shared memory
    # existing_shm = SharedMemory(name=shm_mesh_array_name)
    # # Deserialize the data back into a NumPy array
    # mesh_array = pickle.loads(existing_shm.buf[: mesh_bytes_length])

    # mesh:MeshData = mesh_array[job_id]
    result = {
      "Vertices": np.array(mesh.points),
      "Normals": mesh.point_data["normal"],
      "Faces": mesh.face_vertex_indices,
      "FileName": mesh.filename,
    }

    DynamicWorkerManager.check_worker(mesh, "MeshAverage_Analyser.worker")
    return (job_id, result)
  def head(self) -> None:
    """
    Run the file processing in multiple processes.
    """
    print("\nRunning MeshAverage_Analyser...")
    _, results = self.moduler(average_output=False)

    ## 1. Extract values from all dictionaries
    vertices_data = np.array([d["Vertices"] for d in results])
    normals_data = np.array([d["Normals"] for d in results])

    ## 2. Align the mesh
    # Treat vertices_data[0] as reference
    vertices_data[0] -= np.mean(vertices_data[0], axis=0)  # Center reference mesh

    new_results = self.parallel_icp(vertices_data)
    vertices_data[1:] = new_results[:]

    ## 3. Compute the average
    new_vertices_data = np.mean(vertices_data, axis=0)
    new_normals_data = np.mean(normals_data, axis=0)

    mesh: MeshData = self.mesh_array[0]
    mesh.points = new_vertices_data
    mesh.point_data["normal"] = new_normals_data
    self.file_handler.output_file = f"averaged{len(self.files_to_process)}"
    self.file_handler.extractVTU(
      mesh,
      False,  # Extract only .obj file
      obj_metadata=f"ICP averaged over {len(self.files_to_process)}files.",
    )

    self.file_handler.writeOutvtuSnippets(
      mesh,
      data=[],
      input_labels=[],  # write point data to vtu
      avgFileCount=self.avgFilesOverFiles,
      replace_point_data=True,
    )
class VTUMultiFile_Analyser(Analyser):
  """
  Generate graph averaged over multiple vtu files.
  """
  @staticmethod
  def worker(inputdata: tuple) -> tuple:
    """
    Process a single file to parse the mesh and generate graphs.
    """
    job_id, mesh, label = inputdata
    outputData = FileHandler.wrapperParseVTU(mesh, label)

    DynamicWorkerManager.check_worker(mesh, "VTUMultiFile_Analyser.worker")
    return (job_id, outputData)
  def head(self)->None:
    """
    Run the file processing in multiple processes.
    """
    print(f"\nRunning VTUMultiFile_Analyser.{self.otherOptions}...")
    if self.otherOptions == "bin_average":  # Hardcoded for now
      self.x_names = ["gaussCurvature", "meanCurvature", "_R9", "_DOPS"]
      self.y_names = ["_DOPE", "_R9", "_DOPE", "_R9"]

    outputData, results = self.moduler(input_args=(self.x_names + self.y_names,))

    if self.otherOptions == "vtu_snippet":
      ## modifies vtu file in analysis directory
      mesh = self.file_handler.parse_file(
        f"{self.output_dir}/averaged{len(self.files_to_process)}.vtu"
      )
      # mesh = self.file_handler.parse_file(self.files_to_process[-1])
      self.file_handler.output_file = f"averaged{self.avgFilesOverFiles}"
      self.file_handler.writeOutvtuSnippets(
        mesh, outputData, self.x_names + self.y_names, results.shape[0]
      )
    elif self.otherOptions == "bin_average":
      self.graph_generator.generateBinAvgHeatmap(
        self.x_names,
        self.y_names,
        results,
        f"BinAvergedPlot{len(self.files_to_process)}",
      )
    else:
      self.graph_generator.generateScatteredColorMap(
        self.x_names,
        self.y_names,
        outputData,
        f"FullAvergePlot{len(self.files_to_process)}",
      )
class VTUMultiFileSliced_Analyser(Analyser):
  """
  Generates graphs based on face selection

  Attribute:
  - filterFaceCounter (int): Number of faces selected
  """
  @staticmethod
  def createPlaneData(mesh: MeshData, plotTitle, graph_labels)->tuple:
    """
    Find coordinates for Eq of plane: Ax + By + Cz = D.
    Return planeData = [A, B, C, D, sign] where sign is determines the
    side of plane that's of interest.
    """

    def plot_vertices(plotTitle, vertices, planeData=None, region=1):
      """
      3D scatter plot containing the index of edges on Hover.
      """
      # import mplcursors

      # Extract coordinates
      x_coords, y_coords, z_coords = zip(*vertices)

      fig = plt.figure()
      ax = fig.add_subplot(111, projection="3d")

      # Plotting the scatter points
      scatter = ax.scatter(x_coords, y_coords, z_coords, c="b", marker="o")
      ax.scatter(
        x_coords[region],
        y_coords[region],
        z_coords[region],
        c="r",
        marker="x",
        s=100,
      )

      # Labeling the axes
      ax.set_xlabel("X")
      ax.set_ylabel("Y")
      ax.set_zlabel("Z")

      if planeData is not None:
        xx, yy = np.meshgrid(
          np.linspace(min(x_coords), max(x_coords), 100),
          np.linspace(min(y_coords), max(y_coords), 100),
        )
        zz = (planeData[3] - planeData[0] * xx - planeData[1] * yy) / planeData[
          2
        ]

        # Create a mask for zz values within the desired range
        zz_masked = np.ma.masked_outside(zz, min(z_coords), max(z_coords))
        ax.plot_surface(xx, yy, zz_masked, alpha=0.5, rstride=100, cstride=100)

      # # Add interactive cursor for scatter plot with respect to the original index of x_coords
      # cursor = mplcursors.cursor(scatter, hover=True)
      # cursor.connect("add", lambda sel: sel.annotation.set_text(f'Index: {sel.index}'))

      plt.title(plotTitle)
      plt.tight_layout()
      if NON_INTERACTIVE_MODE:
        print(
          "\n--------------\n"
          "PLOT ERROR: NON_INTERACTIVE_MODE detected/\n"
          " Cannot show plot - can only save plots.\n"
          "\t- use 'export NON_INTERACTIVE_MODE=false' to use Interactive Mode.\n"
          "--------------\n"
        )
      else:
        plt.show()  # block=False)

    outputData = FileHandler.wrapperParseVTU(mesh, graph_labels)

    edgesOfPlane = get_input("Enter three vertex indices to generate a plane, separated by spaces\n", "str", "1016 174 959")
    regionOfPlane = int(get_input("Enter a vertex index in the region of interest (int: 1955(default)): ", "int", 1955))

    # Convert input to integer array and append regionOfPlane
    integer_array = list(map(int, edgesOfPlane.split())) + [regionOfPlane]

    # Extract coordinates from mesh points
    coords = np.array([mesh.points[i] for i in integer_array])

    # Calculate normal vector and D
    normal = np.cross(
      coords[0] - coords[1], coords[0] - coords[2]
    )  # A, B and C coeff of eq of plane
    D = np.dot(normal, coords[2])
    planeData = np.append(normal, D)

    # Determine the side of the plane
    val = np.dot(normal, coords[3]) - D
    planeData = np.append(
      planeData, 1 if val < 0 else 0
    )  # Chooses which side of plane is of interest

    if plotTitle is not None:
      plot_vertices(plotTitle, mesh.points, planeData, regionOfPlane)

    return outputData, mesh, planeData
  @staticmethod
  def reduce_ones(filteredData, ones_to_change):
    """
    Exact number of faces in the region of interest might vary,
    which is problematic for an averaged data.
    Fix: add random faces to keep the total number fixed.
    """
    from random import sample

    if ones_to_change > 0:
      ones_indices = [i for i, val in enumerate(filteredData) if val == 1]
      indices_to_change = sample(ones_indices, ones_to_change)
      for idx in indices_to_change:
        filteredData[idx] = 0
    else:
      ones_indices = [i for i, val in enumerate(filteredData) if val == 0]
      indices_to_change = sample(ones_indices, -ones_to_change)
      for idx in indices_to_change:
        filteredData[idx] = 1
    return filteredData
  @staticmethod
  def filteredMeshData(mesh: MeshData, graph_label, filterFaceCounter, plotName=None):
    outputData, mesh, planeData = VTUMultiFileSliced_Analyser.createPlaneData(
      mesh, plotName, graph_label
    )
    filterAgainst = np.zeros(mesh.face_num)
    for index, face in enumerate(mesh.cells["connectivity"]):
      for vertex in face:
        tester = np.dot(planeData[:3], mesh.points[vertex]) - planeData[3]
        if tester * (-1) ** planeData[4] > 0.0:
          filterAgainst[index] = 1
          break
    counter = int(np.sum(filterAgainst))

    # Makes sure the outputData has the same shape for Averaging the data.
    if filterFaceCounter == -1:
      filterFaceCounter = counter
    elif counter != filterFaceCounter:
      filterAgainst = VTUMultiFileSliced_Analyser.reduce_ones(filterAgainst, counter - filterFaceCounter)

    if counter == 0:
      print(
        "\n----------------------\n"
        "ERROR: NO faces selected!\n"
        "\t- Check your input edge index data!\n"
        "----------------------\n"
      )

    filteredData = np.array([]).reshape(0, int(np.sum(filterAgainst)))
    for data in outputData:
      filteredData = np.vstack(
        (filteredData, [d for d, s in zip(data, filterAgainst) if s == 1])
      )

    return filteredData
  @staticmethod
  def worker(inputdata: tuple) -> tuple:
    """
    Process a single file to parse the mesh and generate graphs.
    """

    job_id, mesh, label, filterFaceCounter = inputdata
    outputData = VTUMultiFileSliced_Analyser.filteredMeshData(
      mesh, label, filterFaceCounter
    )

    DynamicWorkerManager.check_worker(mesh, "VTUMultiFileSliced_Analyser.worker")
    return (job_id, outputData)
  def head(self):
    """
    Run the file processing in multiple processes.
    """
    print("\nRunning VTUMultiFileSliced_Analyser...")
    self.filterFaceCounter = (
      -1
    )  ## Won't work anymore - implement multiprocessor.Value in worker_manager
    self.filteredMeshData(self.mesh_array[0], "Initial Mesh")

    outputData, _ = self.moduler(
      input_args=(self.x_names + self.y_names, self.filterFaceCounter)
    )

    self.filteredMeshData(self.mesh_array[-1], "Final Mesh")
    # print("Faces Selected = ", self.filterFaceCounter)
    if self.graphName == "":
      self.graph_generator.generateScatteredColorMap(
        self.x_names,
        self.y_names,
        outputData,
        f"SlicedAvergePlot{len(self.files_to_process)}",
      )
    else:
      self.graph_generator.generateScatteredColorMap(
        self.x_names, self.y_names, outputData, self.graphName
      )

if __name__ == "__main__":
  ### -------- User control BELOW ----------
  ## ---------------------------------------

  inpDirectory = OUT_DIR  # directory containing .vtu files for batch execution.
  averageOver = -200
  graphName = ""
  chooseAnalysis = "bin_average"

  ## 'faces', 'GaussEnergy', 'CurvEnergy' reserved; use 'none' as a blank placeholder
  X = ["_DOPE", "_DOPS", "_DOPC", "_R9"]
  Y = ["Ebind", "c0", "Entropy", "Energy"]

  ## ---------------------------------------
  ### -------- User control ABOVE ----------

  # Gracefully handles various file extensions
  if len(sys.argv) >= 2:
    for arg in sys.argv[1:]:
      try:
        averageOver = int(float(arg))
      except:
        if arg[-4:] == ".log":
          inpDirectory = arg  # stores .log file location, variable name recycled
          chooseAnalysis = "parse_log_file"
          if averageOver == -50:
            averageOver = 0
        elif arg[-4:] == ".vtu":
          inpDirectory = arg
          chooseAnalysis = "extract_vtu"
        elif "csv" in arg:
          chooseAnalysis = "compile_csv_files"
          output_serial = ''
          averageOver
          for arg in sys.argv[2:]:
            try:
              averageOver = int(float(arg))
            except:
              if "csv" not in arg:
                output_serial = arg
          break        
        else:
          chooseAnalysis = arg
  if sys.platform == "win32":
    # Windows-specific process spawn prevention
    # Only necessary if packaging the tool
    multiprocessing.freeze_support()

  # Print Summary
  print(f'{__title__} | {__author__} | {__lastupdated__}',
      '\n---------------------------------')
  if chooseAnalysis.lower() in {"slice", "s"}:
    analyser = VTUMultiFileSliced_Analyser(X, Y, inpDirectory, averageOver, graphName, other_options='slice',
      print_header_summary="| (BETA) - potentially very broken!!")
    analyser.head()
  elif chooseAnalysis.lower() in {"mesh_average", "ma"}:
    analyser = MeshAverage_Analyser(X, Y, inpDirectory, averageOver, "None", other_options='mesh_average')
    analyser.head()
    print("| OUTPUT: Mesh average exported as .obj.\n")

    print("\nOverloading `VTUMultiFile_Analyser:average`...\n------")
    analyser = VTUMultiFile_Analyser(other_options="vtu_snippet", other_instance=analyser)
    analyser.head()
    print("| OUTPUT: .vtu file Exported successfully.")
  elif chooseAnalysis.lower() in {"average", "a"}:
    analyser = VTUMultiFile_Analyser(X, Y, inpDirectory, averageOver, graphName, other_options='average')
    analyser.head()
  elif chooseAnalysis.lower() in {"bin_average", "ba"}:
    analyser = VTUMultiFile_Analyser(X, Y, inpDirectory, averageOver, graphName, other_options="bin_average")
    analyser.head()
  elif chooseAnalysis.lower() in {"ener_export", "e"}:
    analyser = PrintMeanStd_Analyser(X, Y, inpDirectory, averageOver, other_options='ener_export')
    analyser.head()
    print(".csv file successfully generated and exported to CWD!")
  elif chooseAnalysis == "parse_log_file":
    print("Parsing .log file...\n------")
    file_handler = FileHandler()
    graphmaker = GraphGenerator(title=inpDirectory, save_graph=False)
    graphmaker.plot_report_log(
      file_handler.load_report_log(inpDirectory, plot_until=averageOver)
    )
  elif chooseAnalysis == "extract_vtu":
    print("Extracting from .vtu file...\n------")
    file_handle = FileHandler(output_file=inpDirectory[:-4])
    file_handle.extractVTU(file_handle.load_vtu(inpDirectory), obj_metadata="ASK_USER")
  elif chooseAnalysis == "compile_csv_files":
    print('Compiling CSV files across subdirs (currently in BETA!)...\n------')
    FileHandler.compile_csv_files(serial=output_serial, files_to_select=averageOver)  
  elif chooseAnalysis.lower() in {"-h", "help", "-help"}:
    print(__docs__, f"\n{__useage__}")
  elif chooseAnalysis.lower() in {"test", "t"}:
    analyser = MeshAverage_Analyser(X, Y, inpDirectory, averageOver, "None")
  else:
    print(f"Invalid analysis type selected!\n{__useage__}",
      f"If still unclear run `python {__title__}.py -h` for help!")

  # Cleanup of child processes and shared memory if any.
  if 'analyser' in globals() and analyser is not None:
    analyser.shutdown()
## ---------------- END OF CODE -------------------------- ##
