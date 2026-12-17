#!/bin/bash
# Quality check of the T1 -> MNI registration of every session of a C-PAC run.
# Runs inside the C-PAC container (AFNI). From a Mac:
#
#   docker run --rm --platform linux/amd64 \
#     -v /path/to/cpac_output_folder:/data \
#     -v ~/LEiDA_Voxel/Preprocessing:/scripts:ro \
#     --entrypoint bash fcpindi/c-pac:release-v1.8.7 /scripts/qc_registration.sh /data
#
# For each sub/ses it reports:
#   grid     dimensions of the MNI-space T1 (91x109x91 expected at 2 mm)
#   r_tpl    correlation of the subject's MNI-space brain (desc-preproc_T1w)
#            with the MNI152 2 mm brain template, inside the template mask.
#            Good registrations cluster together; clearly lower = suspect.
#   r_pre    (post sessions) correlation between the subject's pre and post
#            MNI-space T1s. Both come from the same T1, so ~1 is expected.
# Writes qc_registration.csv in the output folder and lists the worst cases.
set -u

OUT=${1:?usage: qc_registration.sh <C-PAC output folder>}
OUT=${OUT%/}
PIPE=$(ls -d "$OUT"/output/pipeline_* 2>/dev/null | head -1)
[ -n "$PIPE" ] || { echo "No output/pipeline_* in $OUT"; exit 1; }
TPL="$FSLDIR/data/standard/MNI152_T1_2mm_brain.nii.gz"
MASK="$FSLDIR/data/standard/MNI152_T1_2mm_brain_mask.nii.gz"
SP="space-MNI152NLin6ASym"
CSV="$OUT/qc_registration.csv"

echo "subject,session,grid,r_tpl,r_pre" > "$CSV"
printf '%-8s %-6s %-12s %-7s %-7s\n' subject session grid r_tpl r_pre
for sesdir in "$PIPE"/sub-*/ses-*/; do
    sesdir=${sesdir%/}; ses=${sesdir##*/ses-}; sub=$(basename "$(dirname "$sesdir")"); sub=${sub#sub-}
    t1=$(ls "$sesdir"/anat/*_${SP}_desc-preproc_T1w.nii.gz 2>/dev/null | head -1)
    if [ -z "$t1" ]; then
        printf '%-8s %-6s %s\n' "$sub" "$ses" "no MNI T1 found"
        echo "$sub,$ses,missing,," >> "$CSV"; continue
    fi
    grid=$(3dinfo -ni -nj -nk "$t1" 2>/dev/null | awk '{print $1"x"$2"x"$3}')
    if [ "$grid" = "91x109x91" ]; then
        r=$(3ddot -docor -mask "$MASK" "$TPL" "$t1" 2>/dev/null | awk '{printf "%.3f", $1}')
    else
        r="NA"
    fi
    rp=""
    if [ "$ses" != "pre" ]; then
        pre=$(ls "$PIPE/sub-$sub/ses-pre/anat/"*_${SP}_desc-preproc_T1w.nii.gz 2>/dev/null | head -1)
        [ -n "$pre" ] && [ "$grid" = "91x109x91" ] && \
            rp=$(3ddot -docor -mask "$MASK" "$pre" "$t1" 2>/dev/null | awk '{printf "%.3f", $1}')
    fi
    printf '%-8s %-6s %-12s %-7s %-7s\n' "$sub" "$ses" "$grid" "$r" "$rp"
    echo "$sub,$ses,$grid,$r,$rp" >> "$CSV"
done

echo
echo "====== Lowest correlation with the MNI template (check these first) ======"
awk -F, 'NR>1 && $4!="" && $4!="NA" {print $4, $1, $2}' "$CSV" | sort -n | head -10
n=$(awk -F, 'NR>1 && $4!="" && $4!="NA"' "$CSV" | wc -l)
med=$(awk -F, 'NR>1 && $4!="" && $4!="NA" {print $4}' "$CSV" | sort -n | awk '{a[NR]=$1} END{print (NR%2)? a[(NR+1)/2] : (a[NR/2]+a[NR/2+1])/2}')
echo "Median over $n sessions: $med"
echo
echo "====== Post sessions that differ from their pre session (r_pre < 0.95) ======"
awk -F, 'NR>1 && $5!="" && $5<0.95 {print $5, $1, $2}' "$CSV" | sort -n
awk -F, 'NR>1 && $3!="91x109x91" && $3!="missing" {print "Not on the MNI 2 mm grid:", $1, $2, $3}' "$CSV"
echo
echo "Table saved to $CSV"
