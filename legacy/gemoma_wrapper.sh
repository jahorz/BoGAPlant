#gemoma_wrapper.sh v1.0

#============================================================
#DEPENDENCIES
#============================================================
#GeMoMa
#Docker (BUSCO)
#optimize_filter.py
#    python
#    numpy

#============================================================
#DEFINE VARIABLES
#============================================================

# Each line in input_path_order_mapping.tsv should have:
# full path to target assembly <TAB> plant order
TARGET_ASSEMBLIES="/PATH/TO/TARGET/ASSEMBLY.tsv"

# Log file
RUN_LOG="/PATH/TO/RUN.log"

# Each line in config_order_path_mapping.tsv should contain:
# plant order <TAB> full path to reference basename
# Same basename is used for .gff.gz and .fna.gz
REFERENCE_CONFIG="/PATH/TO/REFERENCE/ORDER/MAPPING.tsv"
REFERENCE_DIR="/PATH/TO/REFERENCES/DIRECTORY"

# Path to GeMoMa.jar
GEMOMA_JAR="/PATH/TO/GeMoMa-1.9.jar"

# BUSCO lineage
BUSCO_DATA="/PATH/TO/BUSCO/LINEAGE/embryophyta_odb12.2"

# BUSCO Docker image
BUSCO_IMAGE="ezlabgva/busco:v6.1.0_cv2"

# Optimizer
OPTIMIZER_PATH="/PATH/TO/optimize_filter.py"

THREADS=28

MIN_HEAP="32G"
MAX_HEAP="220G"

# Percentage of references that need to support a prediction
# for it to be kept as alternative transcript (GAF.atf sumWeight)
perc_sumWeight=30

score=100
aa=20
start="M"
stop="*"

#============================================================
#HELPER FUNCTIONS
#============================================================

log_error() {
    echo "$(date) ERROR: $*" | tee -a "$RUN_LOG"
}

log_info() {
    echo "$(date) $*" | tee -a "$RUN_LOG"
}

#============================================================
#CHECK DEPENDENCIES
#============================================================

check_dependencies() {

    echo "========================================"
    echo "Checking dependencies"
    echo "========================================"

    #--------------------------------------------------------
    # Required commands
    #--------------------------------------------------------

    if ! command -v java >/dev/null 2>&1; then
        echo "ERROR: Java was not found."
        echo "       Please load/install Java before running the pipeline."
        return 1
    fi

    if ! command -v python >/dev/null 2>&1; then
        echo "ERROR: Python was not found."
        echo "       Please load/activate the appropriate Python environment."
        return 1
    fi

    if ! command -v docker >/dev/null 2>&1; then
        echo "ERROR: Docker was not found."
        return 1
    fi

    if ! command -v sudo >/dev/null 2>&1; then
        echo "ERROR: sudo was not found."
        return 1
    fi

    #--------------------------------------------------------
    # Required files
    #--------------------------------------------------------

    if [[ ! -f "$GEMOMA_JAR" ]]; then
        echo "ERROR: GeMoMa JAR was not found:"
        echo "       $GEMOMA_JAR"
        return 1
    fi

    if [[ ! -f "$OPTIMIZER_PATH" ]]; then
        echo "ERROR: optimize_filter_v2.py was not found:"
        echo "       $OPTIMIZER_PATH"
        return 1
    fi

    if [[ ! -f "$TARGET_ASSEMBLIES" ]]; then
        echo "ERROR: Target assembly file was not found:"
        echo "       $TARGET_ASSEMBLIES"
        return 1
    fi

    if [[ ! -f "$REFERENCE_CONFIG" ]]; then
        echo "ERROR: Reference configuration file was not found:"
        echo "       $REFERENCE_CONFIG"
        return 1
    fi

    #--------------------------------------------------------
    # Required directories
    #--------------------------------------------------------

    if [[ ! -d "$BUSCO_DATA" ]]; then
        echo "ERROR: BUSCO lineage directory was not found:"
        echo "       $BUSCO_DATA"
        return 1
    fi

    if [[ ! -d "$REFERENCE_DIR" ]]; then
    echo "ERROR: Reference directory was not found:"
    echo "       $REFERENCE_DIR"
    return 1
fi

    #--------------------------------------------------------
    # NumPy
    #--------------------------------------------------------

    if ! python -c "import numpy" >/dev/null 2>&1; then
        echo "ERROR: Python package 'numpy' was not found."
        echo "       Python being used:"
        echo "       $(command -v python)"
        echo "       Python version:"
        python --version
        return 1
    fi

    #--------------------------------------------------------
    # Docker daemon
    #--------------------------------------------------------

    if ! sudo docker info >/dev/null 2>&1; then
        echo "ERROR: Docker is installed but cannot be accessed."
        echo "       Check that the Docker daemon is running."
        return 1
    fi

    #--------------------------------------------------------
    # BUSCO Docker image
    #--------------------------------------------------------

    if ! sudo docker image inspect "$BUSCO_IMAGE" >/dev/null 2>&1; then
        echo "ERROR: Required BUSCO Docker image was not found:"
        echo "       $BUSCO_IMAGE"
        echo
        echo "       Pull it with:"
        echo "       sudo docker pull $BUSCO_IMAGE"
        return 1
    fi

    echo "All dependencies found."
    echo

    return 0
}

#============================================================
#RUN DEPENDENCY CHECKS
#============================================================

if ! check_dependencies; then
    echo
    echo "Annotation pipeline NOT started."
    echo "Fix the dependency problem(s) above and run the script again."
    return 1 2>/dev/null || exit 1
fi

#============================================================
#LOAD REFERENCE CONFIGURATION
#============================================================


declare -A REFERENCES

while IFS=$'\t' read -r order ref_basename; do

    # Skip empty lines
    [[ -z "$order" || -z "$ref_basename" ]] && continue

    # Construct full path from reference directory + basename
    ref_path="${REFERENCE_DIR}/${ref_basename}"

    REFERENCES["$order"]+="$ref_path"$'\t'

done < "$REFERENCE_CONFIG"

#============================================================
#CHECK REFERENCE FILES
#============================================================

echo "Checking reference files..."

reference_check_failed=false

for order in "${!REFERENCES[@]}"; do

    IFS=$'\t' read -r -a refs <<< "${REFERENCES[$order]}"

    for ref in "${refs[@]}"; do

        if [[ ! -f "${ref}.fna.gz" ]]; then
            echo "ERROR: Missing reference FASTA:"
            echo "       ${ref}.fna.gz"
            echo "       Order: $order"
            reference_check_failed=true
        elif [[ ! -s "${ref}.fna.gz" ]]; then
            echo "ERROR: Empty reference FASTA:"
            echo "       ${ref}.fna.gz"
            echo "       Order: $order"
            reference_check_failed=true
        fi

        if [[ ! -f "${ref}.gff.gz" ]]; then
            echo "ERROR: Missing reference GFF:"
            echo "       ${ref}.gff.gz"
            echo "       Order: $order"
            reference_check_failed=true
        elif [[ ! -s "${ref}.gff.gz" ]]; then
            echo "ERROR: Empty reference GFF:"
            echo "       ${ref}.gff.gz"
            echo "       Order: $order"
            reference_check_failed=true
        fi

    done
done

if [[ "$reference_check_failed" == true ]]; then
    echo
    echo "ERROR: One or more reference files are missing or empty."
    echo "Annotation pipeline NOT started."
    return 1 2>/dev/null || exit 1
fi

echo "All reference files found and are non-empty."
echo

#============================================================
#STARTING ANNOTATION LOOP
#============================================================

echo "STARTING NEW ANNOTATION RUN" | tee -a "$RUN_LOG"
echo "Parameters are:" | tee -a "$RUN_LOG"
echo "BUSCO lineage: $BUSCO_DATA" | tee -a "$RUN_LOG"
echo | tee -a "$RUN_LOG"

while IFS=$'\t' read -r fasta_path order; do

    T_start=$(date)

    #--------------------------------------------------------
    # Check target assembly
    #--------------------------------------------------------

    if [[ ! -s "$fasta_path" ]]; then

        if [[ ! -e "$fasta_path" ]]; then
            log_error "Target assembly does not exist:"
        else
            log_error "Target assembly is empty:"
        fi

        echo "       $fasta_path" | tee -a "$RUN_LOG"
        echo "       Order: $order" | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"

        continue
    fi

    #--------------------------------------------------------
    # Get references for this plant order
    #--------------------------------------------------------

    IFS=$'\t' read -r -a refs <<< "${REFERENCES[$order]}"

    ref_no=${#refs[@]}

    if [[ "$ref_no" -eq 0 ]]; then
        log_error "No references configured for order: $order"
        echo "       Target: $fasta_path" | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"
        continue
    fi

    sumWeight=$(( ref_no * perc_sumWeight / 100 ))

    echo "References used for $order ($ref_no):" | tee -a "$RUN_LOG"

    for i in "${!refs[@]}"; do
        echo "R$i: ${refs[$i]}" | tee -a "$RUN_LOG"
    done

    #--------------------------------------------------------
    # Path names
    #--------------------------------------------------------

    # Each target sequence should be located in its own directory
    # otherwise GeMoMa might overwrite files.

    dir_path="${fasta_path%/*}"
    file_name="${fasta_path##*/}"

    gemoma_dir="${dir_path}/gemoma_tmp"
    busco_dir="${gemoma_dir}/busco"

    accession_pre="${file_name%%_*}"
    accession_rest="${file_name#*_}"
    accession="${accession_pre}_${accession_rest%%_*}"

    species_rest="${accession_rest#*_}"
    species="${species_rest%%.*}"

    genus="${species%%_*}"
    species_name="${species#*_}"

    initials="${genus:0:1}${species_name:0:1}"
    initials="${initials^^}"

    log_info "Processing $species $accession"

    #--------------------------------------------------------
    # Prepare clean GeMoMa directory
    #--------------------------------------------------------
    mkdir -p "$gemoma_dir"
    mkdir -p "$busco_dir"

    # Remove everything from gemoma_tmp except the BUSCO directory.
    # This prevents GeMoMa from finding old output files and creating
    # files with *_1 suffixes.

    if ! find "$gemoma_dir" -mindepth 1 -maxdepth 1 \
        ! -name "busco" \
        -exec sudo rm -rf -- {} +
    then

        log_error "Could not clean GeMoMa directory:"
        echo "       $gemoma_dir" | tee -a "$RUN_LOG"
        echo "       The BUSCO directory was preserved." | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"

        continue
    fi

    log_info "GeMoMa directory cleaned: $gemoma_dir"


    #========================================================
    #INITIAL GeMoMa RUN
    #========================================================

    gemoma_cmd=(
        java
        -Xms"$MIN_HEAP"
        -Xmx"$MAX_HEAP"
        -jar "$GEMOMA_JAR"
        CLI
        GeMoMaPipeline
        "t=$fasta_path"
    )

    for i in "${!refs[@]}"; do

        gemoma_cmd+=(
            "s=own"
            "i=R$i"
            "a=${refs[$i]}.gff.gz"
            "g=${refs[$i]}.fna.gz"
        )

    done

    gemoma_cmd+=(
        "outdir=$gemoma_dir"
        "o=true"
        "p=true"
        "Extractor.r=true"
        "threads=$THREADS"
        "GAF.f=start=='$start' and stop=='$stop' and aa>=$aa"
        "AnnotationFinalizer.r=NO"
    )

    if ! "${gemoma_cmd[@]}" > "$gemoma_dir/GeMoMa.log" 2>&1; then

        log_error "GeMoMaPipeline failed for $species $accession."
        echo "       See: $gemoma_dir/GeMoMa.log" | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"

        continue
    fi

    log_info "Initial GeMoMa CLI GeMoMaPipeline command done."

    #--------------------------------------------------------
    # Check GeMoMa outputs
    #--------------------------------------------------------

    if [[ ! -s "$gemoma_dir/predicted_proteins.fasta" ]]; then

        log_error "GeMoMa did not produce a valid predicted_proteins.fasta."
        echo "       Expected: $gemoma_dir/predicted_proteins.fasta" | tee -a "$RUN_LOG"
        echo "       See: $gemoma_dir/GeMoMa.log" | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"

        continue
    fi

    if [[ ! -s "$gemoma_dir/final_annotation.gff" ]]; then

        log_error "GeMoMa did not produce a valid final_annotation.gff."
        echo "       Expected: $gemoma_dir/final_annotation.gff" | tee -a "$RUN_LOG"
        echo "       See: $gemoma_dir/GeMoMa.log" | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"

        continue
    fi

    # Check all individual reference GFF outputs needed by GAF

    gemoma_output_ok=true

    for i in "${!refs[@]}"; do

        gff="$gemoma_dir/unfiltered_predictions_from_species_$i.gff"

        if [[ ! -s "$gff" ]]; then
            log_error "Missing or empty GeMoMa GFF output:"
            echo "       $gff" | tee -a "$RUN_LOG"
            gemoma_output_ok=false
        fi

    done

    if [[ "$gemoma_output_ok" != true ]]; then

        log_error "GeMoMa output is incomplete for $species $accession."
        echo "       See: $gemoma_dir/GeMoMa.log" | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"

        continue
    fi

    #========================================================
    #RUN BUSCO - PREFILTER
    #========================================================

    echo "######## prefiltered BUSCO #########" >> "$gemoma_dir/GeMoMa.log"

    if ! sudo docker run --rm \
        -v /vol/data/:/vol/data/ \
        "$BUSCO_IMAGE" \
        busco \
        -i "$gemoma_dir/predicted_proteins.fasta" \
        -l "$BUSCO_DATA" \
        -c "$THREADS" \
        --out_path "$busco_dir" \
        -o "$accession" \
        -m protein \
        --offline \
	    --opt-out-run-stats \
        -f >> "$gemoma_dir/GeMoMa.log" 2>&1
    then

        log_error "BUSCO prefilter run failed for $species $accession."
        echo "       See: $gemoma_dir/GeMoMa.log" | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"

        continue
    fi

    #--------------------------------------------------------
    # Check BUSCO output
    #--------------------------------------------------------

    busco_table=$(find "$busco_dir/$accession" \
        -type f \
        -name "full_table.tsv" \
        -size +0c \
        2>/dev/null | head -n 1)

    if [[ -z "$busco_table" ]]; then

        log_error "BUSCO did not produce a valid full_table.tsv."
        echo "       BUSCO directory: $busco_dir/$accession" | tee -a "$RUN_LOG"
        echo "       See: $gemoma_dir/GeMoMa.log" | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"

        continue
    fi

    log_info "Prefilter BUSCO run done."

    #========================================================
    #OPTIMIZE FILTER THRESHOLDS
    #========================================================

    echo "Getting filter parameters..."

    optimizer_output=$(
        python "$OPTIMIZER_PATH" \
            --gff "$gemoma_dir/final_annotation.gff" \
            --busco "$busco_table" \
            --log "$gemoma_dir/filter.log" \
            2>> "$gemoma_dir/filter.log"
    )

    optimizer_status=$?

    #--------------------------------------------------------
    # Check optimizer exit status
    #--------------------------------------------------------

    if [[ "$optimizer_status" -ne 0 ]]; then

        log_error "Optimizer failed for $species $accession."
        echo "       Exit status: $optimizer_status" | tee -a "$RUN_LOG"
        echo "       See: $gemoma_dir/filter.log" | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"

        continue
    fi

    #--------------------------------------------------------
    # Read optimizer parameters
    #--------------------------------------------------------

    read -r spa iaa paa lpm <<< "$optimizer_output"

    if [[ -z "$spa" || -z "$iaa" || -z "$paa" || -z "$lpm" ]]; then

        log_error "Optimizer did not return all four filter parameters."
        echo "       Returned: $optimizer_output" | tee -a "$RUN_LOG"
        echo "       See: $gemoma_dir/filter.log" | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"

        continue
    fi

    echo "optimize_filter_parameter_v2.py run done."
    log_info "optimize_filter_parameter_v2.py run done."
    log_info "score/aa: $spa"
    log_info "iAA: $iaa"
    log_info "pAA: $paa"
    log_info "lpm: $lpm"
    echo | tee -a "$RUN_LOG"

    #========================================================
    #APPLY FILTER THRESHOLDS - GeMoMa GAF
    #========================================================

    gaf_cmd=(
        java
        -Xms"$MIN_HEAP"
        -Xmx"$MAX_HEAP"
        -jar "$GEMOMA_JAR"
        CLI
        GAF
    )

    for i in "${!refs[@]}"; do

        gaf_cmd+=(
            "g=$gemoma_dir/unfiltered_predictions_from_species_$i.gff"
        )

    done

    gaf_cmd+=(
        "f=start=='$start' and stop=='$stop' and aa>=$aa and score/aa>='$spa' and iAA>$iaa and pAA>$paa and score>=$score and lpm>=$lpm"
        "atf=sumWeight>=$sumWeight"
        "outdir=$gemoma_dir/filtered/"
    )

    if ! "${gaf_cmd[@]}" >> "$gemoma_dir/GeMoMa.log" 2>&1; then

        log_error "GeMoMa GAF filtering failed for $species $accession."
        echo "       See: $gemoma_dir/GeMoMa.log" | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"

        continue
    fi

    #--------------------------------------------------------
    # Check GAF output
    #--------------------------------------------------------

    if [[ ! -s "$gemoma_dir/filtered/filtered_predictions.gff" ]]; then

        log_error "GeMoMa GAF did not produce a valid filtered_predictions.gff."
        echo "       Expected: $gemoma_dir/filtered/filtered_predictions.gff" | tee -a "$RUN_LOG"
        echo "       See: $gemoma_dir/GeMoMa.log" | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"

        continue
    fi

    log_info "GeMoMa GAF filtering done."

    #========================================================
    #CLEAN UP GFF GENE NAMES - AnnotationFinalizer
    #========================================================

    annotation_finalizer_cmd=(
        java
        -Xms"$MIN_HEAP"
        -Xmx"$MAX_HEAP"
        -jar "$GEMOMA_JAR"
        CLI
        AnnotationFinalizer
        "g=$fasta_path"
        "a=$gemoma_dir/filtered/filtered_predictions.gff"
        "tf=true"
        "rename=SIMPLE"
        "p=$initials"
        "outdir=$dir_path/"
        "n=false"
    )

    if ! "${annotation_finalizer_cmd[@]}" >> "$gemoma_dir/GeMoMa.log" 2>&1; then

        log_error "GeMoMa AnnotationFinalizer failed for $species $accession."
        echo "       See: $gemoma_dir/GeMoMa.log" | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"

        continue
    fi

    #--------------------------------------------------------
    # Check AnnotationFinalizer output
    #--------------------------------------------------------

    if [[ ! -s "$dir_path/final_annotation.gff" ]]; then

        log_error "AnnotationFinalizer did not produce a valid final_annotation.gff."
        echo "       Expected: $dir_path/final_annotation.gff" | tee -a "$RUN_LOG"
        echo "       See: $gemoma_dir/GeMoMa.log" | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"

        continue
    fi

    log_info "GeMoMa AnnotationFinalizer done."

    #========================================================
    #EXTRACT CDS AND PROTEIN FILES
    #========================================================

    extractor_cmd=(
        java
        -Xms"$MIN_HEAP"
        -Xmx"$MAX_HEAP"
        -jar "$GEMOMA_JAR"
        CLI
        Extractor
        "g=$fasta_path"
        "a=$dir_path/final_annotation.gff"
        "p=true"
        "c=true"
        "outdir=$dir_path/"
    )

    if ! "${extractor_cmd[@]}" >> "$gemoma_dir/GeMoMa.log" 2>&1; then

        log_error "GeMoMa Extractor failed for $species $accession."
        echo "       See: $gemoma_dir/GeMoMa.log" | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"

        continue
    fi

    #--------------------------------------------------------
    # Check Extractor outputs
    #--------------------------------------------------------

    if [[ ! -s "$dir_path/cds.fasta" ]]; then

        log_error "GeMoMa Extractor did not produce a valid cds.fasta."
        echo "       Expected: $dir_path/cds.fasta" | tee -a "$RUN_LOG"
        echo "       See: $gemoma_dir/GeMoMa.log" | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"

        continue
    fi

    if [[ ! -s "$dir_path/proteins.fasta" ]]; then

        log_error "GeMoMa Extractor did not produce a valid proteins.fasta."
        echo "       Expected: $dir_path/proteins.fasta" | tee -a "$RUN_LOG"
        echo "       See: $gemoma_dir/GeMoMa.log" | tee -a "$RUN_LOG"
        echo "       Skipping this assembly." | tee -a "$RUN_LOG"

        continue
    fi

    log_info "GeMoMa Extractor done."

    #========================================================
    #RENAME OUTPUT FILES
    #========================================================

    final_gff="$dir_path/${accession}_$species.genomic.gff"
    final_cds="$dir_path/${accession}_$species.genomic.cds.fasta"
    final_pep="$dir_path/${accession}_$species.genomic.pep.fasta"

    if ! mv "$dir_path/final_annotation.gff" "$final_gff"; then
        log_error "Could not rename final_annotation.gff."
        echo "       Target: $final_gff" | tee -a "$RUN_LOG"
        continue
    fi

    if ! mv "$dir_path/cds.fasta" "$final_cds"; then
        log_error "Could not rename cds.fasta."
        echo "       Target: $final_cds" | tee -a "$RUN_LOG"
        continue
    fi

    if ! mv "$dir_path/proteins.fasta" "$final_pep"; then
        log_error "Could not rename proteins.fasta."
        echo "       Target: $final_pep" | tee -a "$RUN_LOG"
        continue
    fi

    #========================================================
    #FINAL BUSCO
    #========================================================

    {
        echo
        echo "######## final BUSCO ########"
        echo
    } >> "$gemoma_dir/GeMoMa.log"

    if ! sudo docker run --rm \
        -v /vol/data/:/vol/data/ \
        "$BUSCO_IMAGE" \
        busco \
        -i "$final_pep" \
        -l "$BUSCO_DATA" \
        -c "$THREADS" \
        --out_path "$busco_dir" \
        -o "${accession}_final" \
        -m protein \
        --offline \
	    --opt-out-run-stats \
        -f >> "$gemoma_dir/GeMoMa.log" 2>&1
    then

        log_error "Final BUSCO run failed for $species $accession."
        echo "       See: $gemoma_dir/GeMoMa.log" | tee -a "$RUN_LOG"
        echo "       Final protein file: $final_pep" | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"

        continue
    fi

    #--------------------------------------------------------
    # Check final BUSCO output
    #--------------------------------------------------------

    final_busco_summary=$(find "$busco_dir/${accession}_final" \
        -type f \
        -name "short_summary*.txt" \
        -size +0c \
        2>/dev/null | head -n 1)

    if [[ -z "$final_busco_summary" ]]; then

        log_error "Final BUSCO did not produce a valid short summary."
        echo "       BUSCO directory: $busco_dir/${accession}_final" | tee -a "$RUN_LOG"
        echo "       See: $gemoma_dir/GeMoMa.log" | tee -a "$RUN_LOG"
        echo | tee -a "$RUN_LOG"

        continue
    fi

    log_info "Final BUSCO run done."

    #--------------------------------------------------------
    # Report BUSCO results
    #--------------------------------------------------------

    grep "**** Results:" "$final_busco_summary" -A 8 | tee -a "$RUN_LOG"

    #========================================================
    #COUNT GENES AND TRANSCRIPTS
    #========================================================

    GENE_COUNT=$(grep -cP "\tgene\t" "$final_gff")
    log_info "Number of genes: $GENE_COUNT"

    TRANSCRIPT_COUNT=$(grep -cP "\tmRNA\t" "$final_gff")
    log_info "Number of transcripts: $TRANSCRIPT_COUNT"

    #========================================================
    #WRITE DOCUMENTATION FILE
    #========================================================

    LOGFILE="${dir_path}/annotation_documentation.log"
    T_finish=$(date)

    cat > "$LOGFILE" <<EOF
======= GeMoMa pipeline =======
Run started:    $T_start
Run finished:   $T_finish

Target assembly:    $fasta_path
Order:              $order

References used:    $ref_no

EOF

    for i in "${!refs[@]}"; do
        echo "R$i: ${refs[$i]}" >> "$LOGFILE"
    done

    cat >> "$LOGFILE" <<EOF

Output directory:   $dir_path
Threads:             $THREADS

Filter optimizer:   $OPTIMIZER_PATH

GAF thresholds:
score/aa:   $spa
iAA:        $iaa
pAA:        $paa
lpm:        $lpm
score:      $score
aa:         $aa
start:      $start
stop:       $stop

atf GAF:
sumWeight:  $sumWeight

BUSCO lineage:      $BUSCO_DATA
GeMoMa JAR:         $GEMOMA_JAR
Species log-file:   $gemoma_dir/GeMoMa.log
Run log-file:       $RUN_LOG
EOF

    #========================================================
    #CLEAN UP
    #========================================================

    GeMoMa_temp="${PWD}/GeMoMa_temp"

    if [[ -d "$GeMoMa_temp" ]]; then
        rm -rf "$GeMoMa_temp"/*
    fi

    #========================================================
    #FINISHED
    #========================================================

    log_info "Annotation done for $fasta_path"
    echo | tee -a "$RUN_LOG"

done < "$TARGET_ASSEMBLIES"

#============================================================
#ANNOTATION RUN FINISHED
#============================================================

echo "========================================"
log_info "ANNOTATION RUN DONE"
echo "========================================"
