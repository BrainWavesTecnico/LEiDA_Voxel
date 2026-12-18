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
#   dice     overlap of the subject's MNI-space brain mask with the MNI152
#            brain mask (1 = identical). A rotated or shifted brain drops
#            clearly. This is the most sensitive measure: check low values.
#   r_head   correlation of the subject's MNI-space whole-head T1 with the
#            MNI152 head template over the whole image (skull, eyes and
#            background included), sensitive to rotated or tilted heads.
#   r_tpl    correlation with the MNI152 brain template inside its brain
#            mask (the original measure; not sensitive enough on its own).
#   r_pre    (post sessions) correlation between the pre and post MNI-space
#            T1s, which come from the same T1: ~1 expected.
# Writes qc_registration.csv in the output folder and lists the worst cases.
set -u

OUT=${1:?usage: qc_registration.sh <C-PAC output folder>}
OUT=${OUT%/}
PIPE=$(ls -d "$OUT"/output/pipeline_* 2>/dev/null | head -1)
[ -n "$PIPE" ] || { echo "No output/pipeline_* in $OUT"; exit 1; }
TPL="$FSLDIR/data/standard/MNI152_T1_2mm_brain.nii.gz"
TPLHEAD="$FSLDIR/data/standard/MNI152_T1_2mm.nii.gz"
MASK="$FSLDIR/data/standard/MNI152_T1_2mm_brain_mask.nii.gz"
SP="space-MNI152NLin6ASym"
CSV="$OUT/qc_registration.csv"
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

count() { 3dBrickStat -non-zero -count "$1" 2>/dev/null | awk '{print $1}'; }
n_tpl=$(count "$MASK")

echo "subject,session,grid,dice,r_head,r_tpl,r_pre" > "$CSV"
printf '%-8s %-6s %-11s %-6s %-7s %-7s %-7s\n' subject session grid dice r_head r_tpl r_pre
for sesdir in "$PIPE"/sub-*/ses-*/; do
    sesdir=${sesdir%/}; ses=${sesdir##*/ses-}; sub=$(basename "$(dirname "$sesdir")"); sub=${sub#sub-}
    t1=$(ls "$sesdir"/anat/*_${SP}_desc-preproc_T1w.nii.gz 2>/dev/null | head -1)
    bm=$(ls "$sesdir"/anat/*_${SP}_desc-brain_mask.nii.gz 2>/dev/null | head -1)
    if [ -z "$t1" ]; then
        printf '%-8s %-6s %s\n' "$sub" "$ses" "no MNI T1 found"
        echo "$sub,$ses,missing,,,," >> "$CSV"; continue
    fi
    grid=$(3dinfo -ni -nj -nk "$t1" 2>/dev/null | awk '{print $1"x"$2"x"$3}')
    dice=NA; rh=NA; r=NA; rp=""
    if [ "$grid" = "91x109x91" ]; then
        r=$(3ddot -docor -mask "$MASK" "$TPL" "$t1" 2>/dev/null | awk '{printf "%.3f", $1}')
        rh=$(3ddot -docor "$TPLHEAD" "$t1" 2>/dev/null | awk '{printf "%.3f", $1}')
        if [ -n "$bm" ]; then
            3dcalc -a "$bm" -b "$MASK" -expr 'step(a)*step(b)' -prefix "$TMP/ov.nii.gz" >/dev/null 2>&1
            n_ab=$(count "$TMP/ov.nii.gz"); n_s=$(count "$bm"); rm -f "$TMP/ov.nii.gz"
            dice=$(awk -v ab="$n_ab" -v a="$n_s" -v b="$n_tpl" 'BEGIN{ if (a+b>0) printf "%.3f", 2*ab/(a+b); else print "NA"}')
        fi
        if [ "$ses" != "pre" ]; then
            pre=$(ls "$PIPE/sub-$sub/ses-pre/anat/"*_${SP}_desc-preproc_T1w.nii.gz 2>/dev/null | head -1)
            [ -n "$pre" ] && rp=$(3ddot -docor -mask "$MASK" "$pre" "$t1" 2>/dev/null | awk '{printf "%.3f", $1}')
        fi
    fi
    printf '%-8s %-6s %-11s %-6s %-7s %-7s %-7s\n' "$sub" "$ses" "$grid" "$dice" "$rh" "$r" "$rp"
    echo "$sub,$ses,$grid,$dice,$rh,$r,$rp" >> "$CSV"
done

median() { sort -n | awk '{a[NR]=$1} END{ if (NR==0) print "NA"; else print (NR%2)? a[(NR+1)/2] : (a[NR/2]+a[NR/2+1])/2}'; }
echo
for col in 4:dice 5:r_head; do
    c=${col%%:*}; name=${col#*:}
    med=$(awk -F, -v c=$c 'NR>1 && $c!="" && $c!="NA" {print $c}' "$CSV" | median)
    echo "====== Lowest $name (median $med) ======"
    awk -F, -v c=$c 'NR>1 && $c!="" && $c!="NA" {print $c, $1, $2}' "$CSV" | sort -n | head -8
    echo
done
echo "====== Likely failed registrations (dice < 0.90 or r_head < median - 0.10) ======"
medh=$(awk -F, 'NR>1 && $5!="" && $5!="NA" {print $5}' "$CSV" | median)
awk -F, -v m="$medh" 'NR>1 && (($4!="NA" && $4!="" && $4<0.90) || ($5!="NA" && $5!="" && $5<m-0.10)) {print "  " $1, $2, "dice=" $4, "r_head=" $5}' "$CSV"
echo
echo "====== Post sessions that differ from their pre session (r_pre < 0.95) ======"
awk -F, 'NR>1 && $7!="" && $7<0.95 {print "  " $1, $2, "r_pre=" $7}' "$CSV"
awk -F, 'NR>1 && $3!="91x109x91" && $3!="missing" {print "Not on the MNI 2 mm grid:", $1, $2, $3}' "$CSV"
echo
echo "Table saved to $CSV"
