import re
import os
import csv

def extract_parameters_from_file(filepath):
    with open(filepath, 'r', encoding='utf-8') as file:
        content = file.read()

    tau_x_match = re.search(r'<tau>x:\s*([\d.]+)', content)
    tau_f_match = re.search(r'<tau>F:\s*([\d.]+)', content)

    tau_x = float(tau_x_match.group(1)) if tau_x_match else None
    tau_f = float(tau_f_match.group(1)) if tau_f_match else None

    return tau_x, tau_f

def process_folder(folder_path, output_csv='Lifetimes_dissected_FL_1-1_v1.csv'):
    missing_fret_files = []

    with open(output_csv, 'w', newline='') as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(["Filename", "<tau>x", "<tau>F"])

        for root, _, files in os.walk(folder_path):
            for file in files:
                if file.endswith("_info.txt"):
                    full_path = os.path.join(root, file)
                    tau_x, tau_f = extract_parameters_from_file(full_path)
                    writer.writerow([os.path.relpath(full_path, folder_path), tau_x, tau_f])

# Example usage
# Replace this with the path to your folder
process_folder("E:/Users/FoxP_FRET/khm_20231117_FoxP/FL-FoxP1_1-1/Multisegmentation/Fits/")
