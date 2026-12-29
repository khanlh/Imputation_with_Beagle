#!/usr/bin/env bash
# Impute low-coverage samples from a high-coverage reference panel with Beagle 5.
set -euo pipefail

usage() {
    cat <<'USAGE'
Usage: beagle.sh --ref genome.fa --panel highcov.vcf.gz --lowcov-dir DIR --beagle-jar beagle.jar [options]

Required:
  --ref FILE         Reference genome FASTA
  --panel FILE       High-coverage multi-sample VCF (reference panel)
  --lowcov-dir DIR   Directory of low-coverage *.vcf.gz files
  --beagle-jar FILE  Beagle 5 jar

Options:
  --out DIR          Output directory (default: beagle_out)
  --map FILE         PLINK-format genetic map (recommended if one exists)
  --threads N        Threads (default: 4)
  --mem GB           Java memory in GB (default: 8)
  --min-maf X        Minimum MAF in the panel (default: 0.01)
  --max-missing X    Maximum missing rate per site in the panel (default: 0.05)
  --no-eval          Keep samples that are also in the low-coverage set in the
                     panel, and skip the accuracy evaluation
USAGE
}
die() { echo "ERROR: $*" >&2; exit 1; }

REF="" PANEL="" LOWCOV_DIR="" JAR="" MAP=""
OUT="beagle_out" THREADS=4 MEM=8 MIN_MAF=0.01 MAX_MISSING=0.05 EVAL=1

while [[ $# -gt 0 ]]; do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --no-eval) EVAL=0; shift; continue ;;
    esac
    [[ $# -ge 2 ]] || die "Missing value for $1"
    case "$1" in
        --ref) REF=$2 ;;
        --panel) PANEL=$2 ;;
        --lowcov-dir) LOWCOV_DIR=$2 ;;
        --beagle-jar) JAR=$2 ;;
        --out) OUT=$2 ;;
        --map) MAP=$2 ;;
        --threads) THREADS=$2 ;;
        --mem) MEM=$2 ;;
        --min-maf) MIN_MAF=$2 ;;
        --max-missing) MAX_MISSING=$2 ;;
        *) usage >&2; die "Unknown option: $1" ;;
    esac
    shift 2
done

[[ -n "$REF" && -n "$PANEL" && -n "$LOWCOV_DIR" && -n "$JAR" ]] || { usage >&2; die "Missing required option"; }
for f in "$REF" "$PANEL" "$JAR"; do [[ -f "$f" ]] || die "File not found: $f"; done
[[ -z "$MAP" || -f "$MAP" ]] || die "File not found: $MAP"
for t in bcftools java; do command -v "$t" >/dev/null || die "$t is not on PATH"; done

shopt -s nullglob
LOWCOV=("$LOWCOV_DIR"/*.vcf.gz)
[[ ${#LOWCOV[@]} -gt 0 ]] || die "No *.vcf.gz files in $LOWCOV_DIR"
mkdir -p "$OUT/lowcov"

run_beagle() {
    if [[ -n "$MAP" ]]; then set -- "$@" "map=$MAP"; fi
    java "-Xmx${MEM}g" -jar "$JAR" "nthreads=$THREADS" "$@"
}

# ===== STEP 1: Low-coverage samples =====
echo "[1/4] Preparing low-coverage samples"
NORM=()
for f in "${LOWCOV[@]}"; do
    o="$OUT/lowcov/$(basename "$f" .vcf.gz).bcf"
    bcftools norm -f "$REF" -c e -Ou "$f" | bcftools view -v snps -Ob -o "$o"
    bcftools index -f "$o"
    NORM+=("$o")
done
if [[ ${#NORM[@]} -eq 1 ]]; then
    bcftools view -m2 -M2 -v snps -Oz -o "$OUT/target.vcf.gz" "${NORM[0]}"
else
    # Filter to biallelic after merging: samples can carry different ALT alleles.
    bcftools merge -Ou "${NORM[@]}" | bcftools view -m2 -M2 -v snps -Oz -o "$OUT/target.vcf.gz"
fi
bcftools index -f -t "$OUT/target.vcf.gz"

# ===== STEP 2: Reference panel =====
echo "[2/4] Filtering and phasing the reference panel"
bcftools query -l "$OUT/target.vcf.gz" | sort > "$OUT/target.samples"
bcftools query -l "$PANEL" | sort > "$OUT/panel.samples"
comm -12 "$OUT/target.samples" "$OUT/panel.samples" > "$OUT/eval.samples"

# Samples used to measure accuracy must not be in the panel, or the result is inflated.
if [[ $EVAL -eq 1 && -s "$OUT/eval.samples" ]]; then
    comm -13 "$OUT/target.samples" "$OUT/panel.samples" > "$OUT/keep.samples"
    [[ -s "$OUT/keep.samples" ]] || die "Every panel sample is also a target: nothing left for the panel (see --no-eval)"
    echo "  Holding out $(wc -l < "$OUT/eval.samples" | tr -d ' ') sample(s) from the panel for evaluation"
else
    cp "$OUT/panel.samples" "$OUT/keep.samples"
fi

bcftools norm -f "$REF" -c e -Ou "$PANEL" |
    bcftools view -m2 -M2 -v snps -Ou |
    bcftools view -S "$OUT/keep.samples" -Ou |
    bcftools +fill-tags -Ou -- -t AN,AC,MAF,F_MISSING |
    bcftools view -i "MAF>=$MIN_MAF && F_MISSING<=$MAX_MISSING" -Oz -o "$OUT/panel.qc.vcf.gz"
bcftools index -f -t "$OUT/panel.qc.vcf.gz"
[[ "$(bcftools index -n "$OUT/panel.qc.vcf.gz")" -gt 0 ]] || die "No panel sites left after filtering"

# Statistical phasing. Rewriting 0/1 as 0|1 is not phasing: it invents haplotypes.
run_beagle "gt=$OUT/panel.qc.vcf.gz" "out=$OUT/panel.phased"
bcftools index -f -t "$OUT/panel.phased.vcf.gz"

# ===== STEP 3: Imputation =====
echo "[3/4] Imputing"
# out= is a prefix: Beagle adds .vcf.gz itself.
run_beagle "gt=$OUT/target.vcf.gz" "ref=$OUT/panel.phased.vcf.gz" "out=$OUT/imputed"
bcftools index -f -t "$OUT/imputed.vcf.gz"

# ===== STEP 4: Accuracy =====
if [[ $EVAL -eq 1 && -s "$OUT/eval.samples" ]]; then
    echo "[4/4] Evaluating held-out samples"
    bcftools norm -f "$REF" -c e -Ou "$PANEL" |
        bcftools view -m2 -M2 -v snps -Ou |
        bcftools view -S "$OUT/eval.samples" -Oz -o "$OUT/truth.vcf.gz"
    bcftools index -f -t "$OUT/truth.vcf.gz"
    # GCsS = concordance per sample; GCsAF = by allele frequency.
    bcftools stats -S "$OUT/eval.samples" "$OUT/truth.vcf.gz" "$OUT/imputed.vcf.gz" > "$OUT/accuracy.stats.txt"
    grep -E '^(# )?GCsS' "$OUT/accuracy.stats.txt" > "$OUT/accuracy.per_sample.tsv" || die "No shared sites to evaluate"
    cat "$OUT/accuracy.per_sample.tsv"
else
    echo "[4/4] Evaluation skipped (--no-eval, or no sample is in both sets)"
fi

echo "Done: $OUT/imputed.vcf.gz"
