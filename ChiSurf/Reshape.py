import numpy as np

# Load the text file — assumes whitespace or tab-delimited
data = np.loadtxt("Data.txt")

# Check shape
assert data.shape[0] % 5 == 0, "Number of rows must be a multiple of 5"

n_blocks = data.shape[0] // 5

# Split into blocks of 5 rows
blocks = np.split(data, n_blocks)

# Create reordered output
output = []
for block in blocks:
    # block: shape (5, 3)
    # We want: col1 values from all 5 rows, then col2 values, then col3 values
    reordered = block[:, 0].tolist() + block[:, 1].tolist() + block[:, 2].tolist()
    output.append(reordered)

# Convert to array and save
output_array = np.array(output)
np.savetxt("reshaped_data.csv", output_array, delimiter=",", fmt="%.6f")

