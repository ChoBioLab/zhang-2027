#!/bin/bash

input="/mnt/data1/jzhang/tmp/ms-bam/Stromal-2_bam_loc.txt"
output_dir="/mnt/data1/jzhang/tmp/ms-bam"
merged_bam="${output_dir}/ms_Stromal-2.bam"

# Array to store filtered BAM files for merging
filtered_bams=()

while IFS= read -r line
do
    barcodes=$(echo $line | cut -d " " -f 1)
    bam=$(echo $line | cut -d " " -f 2)
    sam_body=$(echo $line | cut -d " " -f 3)
    sam_header=$(echo $line | cut -d " " -f 4)
    filtered_sam=$(echo $line | cut -d " " -f 5)
    filtered_bam=$(echo $line | cut -d " " -f 6)
    
    echo "Processing: $barcodes"
    
    # Check if input files exist
    if [[ ! -f "$barcodes" ]]; then
        echo "Error: Barcode file not found: $barcodes"
        continue
    fi
    
    if [[ ! -f "$bam" ]]; then
        echo "Error: BAM file not found: $bam"
        continue
    fi
    
    # Save the header lines
    samtools view -H $bam > $sam_header
    
    # Filter alignments using barcodes
    samtools view $bam | LC_ALL=C grep -F -f $barcodes > $sam_body
    
    # Combine header and body
    cat $sam_header $sam_body > $filtered_sam
    
    # Convert filtered.sam to BAM format
    samtools view -b $filtered_sam > $filtered_bam
    
    # Clean up temporary files
    rm $sam_body $sam_header $filtered_sam
    
    # Add to array for merging
    filtered_bams+=("$filtered_bam")
    
done < "$input"

# Merge all filtered BAMs
if [ ${#filtered_bams[@]} -gt 0 ]; then
    echo "Merging ${#filtered_bams[@]} BAM files..."
    samtools merge "$merged_bam" "${filtered_bams[@]}"
    
    # Remove individual filtered BAMs after successful merge
    if [ $? -eq 0 ]; then
        echo "Merge successful, cleaning up filtered BAMs..."
        rm "${filtered_bams[@]}"
    else
        echo "Error: Merge failed, keeping filtered BAMs"
    fi
else
    echo "No BAM files to merge"
fi

echo "Done!"
