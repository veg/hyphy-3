#!/usr/bin/env bash
# ==============================================================================
# HyPhy 3: Zero-Shot ESM-2 Poster-Child Validation & Biological Showcase
# Reproduces:
#   1. Influenza A NP (274 x 498): MG94 vs. Zero-Shot ESM2-650M vs. Bloom 2014 DMS
#   2. Mammalian ISG15 (72 x 241) vs. ANP32A (72 x 268): Effector vs. Foil Contrast
#
# By default runs in Mode A (Zero-PyTorch, instant) using bundled --site-priors
# JSON files. Pass --live-esm to invoke PyTorch ESM2-650M extraction directly.
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
HYPHY3_BIN="${HYPHY3_BIN:-${SCRIPT_DIR}/../../build/hyphy3}"
OUT_DIR="${OUT_DIR:-/tmp/hyphy3_esm_showcase_out}"
THREADS="${THREADS:-8}"
LIVE_ESM=false
ESM_DEVICE="${ESM_DEVICE:-auto}"
ESM_MODEL="esm2_t33_650M_UR50D"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --hyphy3)
            HYPHY3_BIN="$2"
            shift 2
            ;;
        --outdir)
            OUT_DIR="$2"
            shift 2
            ;;
        --threads)
            THREADS="$2"
            shift 2
            ;;
        --live-esm)
            LIVE_ESM=true
            shift
            ;;
        --esm-device)
            ESM_DEVICE="$2"
            shift 2
            ;;
        -h|--help)
            sed -n '2,12p' "$0"
            echo "Usage: $0 [--hyphy3 BIN] [--outdir DIR] [--threads N] [--live-esm] [--esm-device auto|cpu|mps|cuda]"
            exit 0
            ;;
        *)
            echo "Unknown argument: $1" >&2
            exit 1
            ;;
    esac
done

if [[ ! -x "${HYPHY3_BIN}" ]]; then
    echo "Error: hyphy3 binary not found at ${HYPHY3_BIN}. Pass --hyphy3 <path> or build hyphy-3 first." >&2
    exit 1
fi

mkdir -p "${OUT_DIR}"
echo "Output directory: ${OUT_DIR}"

if [[ "${LIVE_ESM}" == "true" ]]; then
    NP_ESM_ARGS=(--esm "${ESM_MODEL}" --esm-ref map_root --esm-device "${ESM_DEVICE}" --site-priors "${OUT_DIR}/influenza_np.live.site_priors.json")
    ISG15_ESM_ARGS=(--esm "${ESM_MODEL}" --esm-ref taxon:Homo_sapiens --esm-device "${ESM_DEVICE}" --site-priors "${OUT_DIR}/ISG15.live.site_priors.json")
    ANP32A_ESM_ARGS=(--esm "${ESM_MODEL}" --esm-ref taxon:Homo_sapiens --esm-device "${ESM_DEVICE}" --site-priors "${OUT_DIR}/ANP32A.live.site_priors.json")
else
    NP_ESM_ARGS=(--site-priors "${SCRIPT_DIR}/influenza_np.esm650m.site_priors.json")
    ISG15_ESM_ARGS=(--site-priors "${SCRIPT_DIR}/ISG15.esm650m.site_priors.json")
    ANP32A_ESM_ARGS=(--site-priors "${SCRIPT_DIR}/ANP32A.esm650m.site_priors.json")
fi

# ==============================================================================
# Part 1: Influenza A Nucleoprotein (NP, 274 x 498) 3-Way Validation
# ==============================================================================
echo "=== [1/3] Influenza A NP: ESM2-650M & Bloom 2014 DMS vs. MG94 ==="

"${HYPHY3_BIN}" expcm \
    --alignment "${SCRIPT_DIR}/influenza_np.fasta" \
    --tree "${SCRIPT_DIR}/influenza_np.nwk" \
    "${NP_ESM_ARGS[@]}" \
    --threads "${THREADS}" \
    --output "${OUT_DIR}/np_expcm_esm650m.json" \
    --omegabysite "${OUT_DIR}/np_expcm_esm650m_omegabysite.tsv"

"${HYPHY3_BIN}" expcm \
    --alignment "${SCRIPT_DIR}/influenza_np.fasta" \
    --tree "${SCRIPT_DIR}/influenza_np.nwk" \
    --preferences "${SCRIPT_DIR}/influenza_np_bloom2014_dms_prefs.csv" \
    --threads "${THREADS}" \
    --output "${OUT_DIR}/np_expcm_dms.json" \
    --omegabysite "${OUT_DIR}/np_expcm_dms_omegabysite.tsv"

"${HYPHY3_BIN}" expcm \
    --alignment "${SCRIPT_DIR}/influenza_np.fasta" \
    --tree "${SCRIPT_DIR}/influenza_np.nwk" \
    --preferences "${SCRIPT_DIR}/influenza_np_bloom2014_dms_prefs.csv" \
    --beta 0.0 --fix-beta \
    --threads "${THREADS}" \
    --output "${OUT_DIR}/np_expcm_beta0.json"

"${HYPHY3_BIN}" esm-busted \
    --alignment "${SCRIPT_DIR}/influenza_np.fasta" \
    --tree "${SCRIPT_DIR}/influenza_np.nwk" \
    "${NP_ESM_ARGS[@]}" \
    --threads "${THREADS}" \
    --output "${OUT_DIR}/np_esm_busted_e_esm650m.json"

"${HYPHY3_BIN}" esm-busted \
    --alignment "${SCRIPT_DIR}/influenza_np.fasta" \
    --tree "${SCRIPT_DIR}/influenza_np.nwk" \
    --no-escape \
    "${NP_ESM_ARGS[@]}" \
    --threads "${THREADS}" \
    --output "${OUT_DIR}/np_esm_busted_2class_esm650m.json"

"${HYPHY3_BIN}" esm-busted \
    --alignment "${SCRIPT_DIR}/influenza_np.fasta" \
    --tree "${SCRIPT_DIR}/influenza_np.nwk" \
    --site-priors "${SCRIPT_DIR}/influenza_np_bloom2014_dms_prefs.csv" \
    --threads "${THREADS}" \
    --output "${OUT_DIR}/np_esm_busted_e_dms.json"

"${HYPHY3_BIN}" esm-fel \
    --alignment "${SCRIPT_DIR}/influenza_np.fasta" \
    --tree "${SCRIPT_DIR}/influenza_np.nwk" \
    "${NP_ESM_ARGS[@]}" \
    --threads "${THREADS}" \
    --output "${OUT_DIR}/np_esm_fel_esm650m.json"

"${HYPHY3_BIN}" esm-fel \
    --alignment "${SCRIPT_DIR}/influenza_np.fasta" \
    --tree "${SCRIPT_DIR}/influenza_np.nwk" \
    --site-priors "${SCRIPT_DIR}/influenza_np_bloom2014_dms_prefs.csv" \
    --threads "${THREADS}" \
    --output "${OUT_DIR}/np_esm_fel_dms.json"

"${HYPHY3_BIN}" esm-meme \
    --alignment "${SCRIPT_DIR}/influenza_np.fasta" \
    --tree "${SCRIPT_DIR}/influenza_np.nwk" \
    "${NP_ESM_ARGS[@]}" \
    --threads "${THREADS}" \
    --output "${OUT_DIR}/np_esm_meme_esm650m.json"

"${HYPHY3_BIN}" esm-meme \
    --alignment "${SCRIPT_DIR}/influenza_np.fasta" \
    --tree "${SCRIPT_DIR}/influenza_np.nwk" \
    --site-priors "${SCRIPT_DIR}/influenza_np_bloom2014_dms_prefs.csv" \
    --threads "${THREADS}" \
    --output "${OUT_DIR}/np_esm_meme_dms.json"

"${HYPHY3_BIN}" walrus \
    -a "${SCRIPT_DIR}/influenza_np.fasta" \
    -t "${SCRIPT_DIR}/influenza_np.nwk" \
    "${NP_ESM_ARGS[@]}" \
    --no-spr --no-html --threads "${THREADS}" --quiet \
    -o "${OUT_DIR}/np_walrus_esm650m.json"

# ==============================================================================
# Part 2: Mammalian ISG15 (Effector) vs. ANP32A (Hijacked Foil)
# ==============================================================================
echo "=== [2/3] Mammalian ISG15 (72 x 241, 165 Human AA) ==="

"${HYPHY3_BIN}" walrus \
    -a "${SCRIPT_DIR}/ISG15.fasta" \
    -t "${SCRIPT_DIR}/ISG15.nwk" \
    "${ISG15_ESM_ARGS[@]}" \
    --no-spr --no-html --threads "${THREADS}" --quiet \
    -o "${OUT_DIR}/ISG15_walrus_esm650m.json"

"${HYPHY3_BIN}" esm-busted \
    --alignment "${SCRIPT_DIR}/ISG15.fasta" \
    --tree "${SCRIPT_DIR}/ISG15.nwk" \
    "${ISG15_ESM_ARGS[@]}" \
    --threads "${THREADS}" \
    --output "${OUT_DIR}/ISG15_esm_busted_e.json"

"${HYPHY3_BIN}" esm-fel \
    --alignment "${SCRIPT_DIR}/ISG15.fasta" \
    --tree "${SCRIPT_DIR}/ISG15.nwk" \
    "${ISG15_ESM_ARGS[@]}" \
    --threads "${THREADS}" \
    --output "${OUT_DIR}/ISG15_esm_fel.json"

"${HYPHY3_BIN}" esm-meme \
    --alignment "${SCRIPT_DIR}/ISG15.fasta" \
    --tree "${SCRIPT_DIR}/ISG15.nwk" \
    "${ISG15_ESM_ARGS[@]}" \
    --threads "${THREADS}" \
    --output "${OUT_DIR}/ISG15_esm_meme.json"

echo "=== [3/3] Mammalian ANP32A (72 x 268, 249 Human AA) ==="

"${HYPHY3_BIN}" walrus \
    -a "${SCRIPT_DIR}/ANP32A.fasta" \
    -t "${SCRIPT_DIR}/ANP32A.nwk" \
    "${ANP32A_ESM_ARGS[@]}" \
    --no-spr --no-html --threads "${THREADS}" --quiet \
    -o "${OUT_DIR}/ANP32A_walrus_esm650m.json"

"${HYPHY3_BIN}" esm-busted \
    --alignment "${SCRIPT_DIR}/ANP32A.fasta" \
    --tree "${SCRIPT_DIR}/ANP32A.nwk" \
    "${ANP32A_ESM_ARGS[@]}" \
    --threads "${THREADS}" \
    --output "${OUT_DIR}/ANP32A_esm_busted_e.json"

"${HYPHY3_BIN}" esm-fel \
    --alignment "${SCRIPT_DIR}/ANP32A.fasta" \
    --tree "${SCRIPT_DIR}/ANP32A.nwk" \
    "${ANP32A_ESM_ARGS[@]}" \
    --threads "${THREADS}" \
    --output "${OUT_DIR}/ANP32A_esm_fel.json"

"${HYPHY3_BIN}" esm-meme \
    --alignment "${SCRIPT_DIR}/ANP32A.fasta" \
    --tree "${SCRIPT_DIR}/ANP32A.nwk" \
    "${ANP32A_ESM_ARGS[@]}" \
    --threads "${THREADS}" \
    --output "${OUT_DIR}/ANP32A_esm_meme.json"

echo -e "\nAll ESM-2 showcase analyses completed! Results written to: ${OUT_DIR}"
