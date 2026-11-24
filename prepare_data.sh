#!/bin/bash
for file in outlet_*/*.fasta; do
outlet=$(dirname "$file")
filename=$(basename "$file")
output="working_sequences/${outlet}_${filename}"
sed "s/^>/>${outlet}_/" "$file" > "$output"
done
