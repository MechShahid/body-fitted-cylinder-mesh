
#!/usr/bin/env bash

set -e
echo "Script name: $0"
echo "First argument: ${1:-<none>}"
echo "Number of arguments: $#"
input_file="${1:-mesh.cfg}"

if [ ! -f "$input_file" ]; then
    echo "ERROR: Input file '$input_file' not found."
    exit 1
fi

echo "Input file found: $input_file"
echo "Compiling cylinder mesh generator..."

g++ -std=c++17 -Wall -Wextra main.cpp -o cylinder_mesh

echo "Running cylinder mesh generator..."

./cylinder_mesh "$input_file" > mesh_run.log

echo "Mesh generation completed."
echo "Output: cylinder_mesh.csv"
echo "Log: mesh_run.log"
echo "Plotting cylinder mesh..."

./.venv/bin/python plot_mesh.py

echo "Workflow completed."
