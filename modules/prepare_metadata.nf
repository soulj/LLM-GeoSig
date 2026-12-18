process PREPARE_METADATA {
    tag "${dataset_name}"

    input:
    tuple val(dataset_name), path(results_dir), val(ground_truth)

    output:
    path "metadata_${dataset_name}_*.tsv", emit: metadata_file

    shell:
    '''
    # Any file gives the model name for the output filename
    SAMPLE_FILE=$(ls !{results_dir}/normalized_*.tsv | head -n 1)
    MODEL_NAME=$(basename $SAMPLE_FILE | cut -d'_' -f3)

    OUTFILE="metadata_!{dataset_name}_${MODEL_NAME}.tsv"

    # Columns come from the files, as earlier steps add their own
    awk 'BEGIN {FS="\t"; OFS="\t"}
        {
            for (i = 1; i <= NF; i++) {
                if ($i == "control") $i = "control_samples"
                if ($i == "case") $i = "case_samples"
            }
            print "sig_id", "accession", $0
            exit
        }' $SAMPLE_FILE > $OUTFILE

    awk '
        BEGIN {FS="\t"; OFS="\t"}

        # Accession and model come from the filename, e.g. normalized_GSE161544_ModelA_keeptitle.tsv
        FNR == 1 {
            split(FILENAME, path_parts, "/")
            fname = path_parts[ARGC > 1 ? length(path_parts) : 1]
            split(fname, name_parts, "_")
            current_acc = name_parts[2]
            current_mod = name_parts[3]
            next # header row
        }

        {
            if (!seen[$0]++) {
                count++;
                print current_acc "_" count "_" current_mod, current_acc, $0
            }
        }
    ' !{results_dir}/normalized_*.tsv >> $OUTFILE
    '''
}