#!/usr/bin/env bash
set -euo pipefail

ROOT="${ROOT:-/N/scratch/xta1/ZambiaElephants}"
DS_RUN="${DS_RUN:-$ROOT/qc/roh/joint_bam_downsample/five_samples_retry_20261203_225902}"
JOINT_BASE="${JOINT_BASE:-$ROOT/qc/roh/imputation_22/20261130_111433/joint_bams}"
FULL_DEPTH_ROH_RUN="${FULL_DEPTH_ROH_RUN:-$ROOT/qc/roh/joint_bam_hardcall/20261203_090748}"
SCRIPT_DIR="${SCRIPT_DIR:-$ROOT/slurm/scripts/joint_bam_downsampled_roh}"
REF="${REF:-$ROOT/rawdata/reference/LoxAfr4/LoxAfr4.fa}"
RUN="${RUN:-$ROOT/qc/roh/joint_bam_downsampled_roh/$(date +%Y%m%d_%H%M%S)}"

PUBLIC=(DS1506 DS1507 KR0027 KR0068 KR0116 KR0138 LO3503 LO3505 NA5205 NA5206 NA5207 NA5208 QE0870 QE2798)
ZAMBIA=(Zambia01 Zambia02 Zambia03 Zambia04 Zambia05 Zambia06 Zambia07 Zambia08)
SELECTED=(DS1506 KR0027 LO3503 NA5205 QE0870)
BRANCHES=(adapterremoval fastp_merge)

for script in joint_bam_downsampled_roh_call.sbatch joint_bam_downsampled_roh_finalize.sbatch; do
  [[ -r "$SCRIPT_DIR/$script" ]] || { echo "Missing script: $SCRIPT_DIR/$script" >&2; exit 2; }
done
[[ -s "$REF" ]] || { echo "Missing reference FASTA: $REF" >&2; exit 2; }
[[ -d "$JOINT_BASE" && -d "$DS_RUN/bams" ]] || { echo "Missing joint or downsample BAM directory" >&2; exit 2; }
[[ -s "$FULL_DEPTH_ROH_RUN/roh/adapterremoval/L1000_S100_H3_M20/roh.hom.indiv" && \
   -s "$FULL_DEPTH_ROH_RUN/roh/fastp_merge/L1000_S100_H3_M20/roh.hom.indiv" ]] || {
  echo "Missing full-depth baseline ROH reports under $FULL_DEPTH_ROH_RUN" >&2; exit 2;
}

mkdir -p "$RUN/lists" "$RUN/metadata" "$RUN/calls" "$RUN/slurm" \
  "$ROOT/slurm/logs/joint_bam_downsampled_roh" "$ROOT/qc/roh/joint_bam_downsampled_roh"
printf '%s\n' "$RUN" > "$ROOT/qc/roh/joint_bam_downsampled_roh/LATEST_RUN"
printf 'branch\tsample\tstatus\tbam\n' > "$RUN/metadata/bam_manifest.tsv"

for branch in "${BRANCHES[@]}"; do
  : > "$RUN/lists/${branch}.bamlist"
  : > "$RUN/metadata/${branch}.samples.txt"
  for sample in "${PUBLIC[@]}" "${ZAMBIA[@]}"; do
    bam=""
    use_downsample=0
    for selected in "${SELECTED[@]}"; do
      [[ "$sample" == "$selected" ]] && use_downsample=1
    done
    if (( use_downsample )); then
      bam="$DS_RUN/bams/$branch/$sample/$sample.joint.downsampled.bam"
    else
      matches=()
      while IFS= read -r path; do matches+=("$path"); done < <(
        find "$JOINT_BASE/$branch" -maxdepth 1 -type f -name "${sample}*.bam" -print | sort
      )
      ((${#matches[@]} == 1)) || { echo "Expected one full-depth BAM for $branch/$sample; found ${#matches[@]}" >&2; exit 2; }
      bam="${matches[0]}"
    fi
    [[ -s "$bam" ]] || { echo "Missing BAM: $bam" >&2; exit 2; }
    [[ -s "$bam.bai" || -s "${bam%.bam}.bai" || -s "$bam.csi" ]] || { echo "Missing BAM index: $bam" >&2; exit 2; }
    printf '%s\n' "$bam" >> "$RUN/lists/${branch}.bamlist"
    printf '%s\n' "$sample" >> "$RUN/metadata/${branch}.samples.txt"
    status=full_depth
    (( use_downsample )) && status=downsampled
    printf '%s\t%s\t%s\t%s\n' "$branch" "$sample" "$status" "$bam" >> "$RUN/metadata/bam_manifest.tsv"
  done
  [[ $(wc -l < "$RUN/lists/${branch}.bamlist") -eq 22 ]] || { echo "Expected 22 BAMs for $branch" >&2; exit 2; }
done

CALL_JOB=$(sbatch --parsable --array=1-54%18 \
  --export=ALL,JOINT_DS_ROH_RUN="$RUN",JOINT_DS_ROH_REF="$REF" \
  "$SCRIPT_DIR/joint_bam_downsampled_roh_call.sbatch")
CALL_JOB=${CALL_JOB%%;*}
FINAL_JOB=$(sbatch --parsable --dependency="afterok:$CALL_JOB" \
  --export=ALL,JOINT_DS_ROH_RUN="$RUN",FULL_DEPTH_ROH_RUN="$FULL_DEPTH_ROH_RUN" \
  "$SCRIPT_DIR/joint_bam_downsampled_roh_finalize.sbatch")
FINAL_JOB=${FINAL_JOB%%;*}
echo "Downsample ROH run: $RUN"
echo "Downsampled samples: ${SELECTED[*]} (both branches; target 9.25x)"
echo "Call array: $CALL_JOB (22-sample joint calls; 2 branches x 27 autosomes)"
echo "ROH finalizer: $FINAL_JOB (after successful calls; baseline L1000/S100/H3/M20)"
