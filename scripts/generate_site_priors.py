#!/usr/bin/env python3
"""Generate hyphy3_site_priors_v1 masked-marginal log-potentials from ESM-2.

Supports:
  * Local fair-esm `.pt` checkpoints (~/.cache/torch/hub/checkpoints, TORCH_HOME, HYPHY_ESM_CACHE)
  * HuggingFace `transformers` (`facebook/<model>`) fallback
  * Overlapping sliding-window masked marginals (window=1022, stride=512) for proteins > 1022 AA
  * Strictly offline-first resolution (`--no-download` exits with code 4 if uncached)
"""

import argparse
import hashlib
import json
import os
import re
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
MAX_ESM_RESIDUES = 1022
WINDOW_STRIDE = 512

EXIT_OK = 0
EXIT_BAD_ARGS = 2
EXIT_NO_PACKAGE = 3
EXIT_NO_WEIGHTS = 4
EXIT_FAIL = 5

SUPPORTED_MODELS: Dict[str, str] = {
    "esm2_t33_650M_UR50D": "facebook/esm2_t33_650M_UR50D",
    "esm2_t30_150M_UR50D": "facebook/esm2_t30_150M_UR50D",
    "esm2_t36_3B_UR50D": "facebook/esm2_t36_3B_UR50D",
    "esm2_t12_35M_UR50D": "facebook/esm2_t12_35M_UR50D",
    "esm2_t6_8M_UR50D": "facebook/esm2_t6_8M_UR50D",
}

STANDARD_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

CODE_OVERRIDES = {
    "Universal": {},
    "Vertebrate-mtDNA": {"AGA": "*", "AGG": "*", "ATA": "M", "TGA": "W"},
    "Mold-Protozoan-mtDNA": {"TGA": "W"},
}


def eprint(*args) -> None:
    print(*args, file=sys.stderr, flush=True)


def compute_sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            blk = fh.read(1 << 20)
            if not blk:
                break
            h.update(blk)
    return h.hexdigest()


def load_codon_alignment(path: str) -> Tuple[List[str], List[str]]:
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    stripped = text.lstrip()
    names: List[str] = []
    seqs: List[str] = []

    if stripped.startswith(">"):
        cur_name: Optional[str] = None
        cur_buf: List[str] = []
        for raw in text.splitlines():
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_name is not None:
                    names.append(cur_name)
                    seqs.append("".join(cur_buf).upper().replace("U", "T"))
                cur_name = line[1:].strip().split()[0]
                cur_buf = []
            else:
                cur_buf.append(line.replace(" ", ""))
        if cur_name is not None:
            names.append(cur_name)
            seqs.append("".join(cur_buf).upper().replace("U", "T"))
        return names, seqs

    # NEXUS MATRIX parser
    in_matrix = False
    by_name: Dict[str, List[str]] = {}
    order: List[str] = []
    for raw in text.splitlines():
        line = re.sub(r"\[[^\]]*\]", "", raw).strip()
        if not line:
            continue
        low = line.lower()
        if not in_matrix:
            if low == "matrix":
                in_matrix = True
            continue
        if low.startswith("end;") or low == ";":
            break
        if line.endswith(";"):
            line = line[:-1].strip()
        parts = line.split(None, 1)
        if len(parts) == 2:
            tname = parts[0].strip("'\"")
            frag = parts[1].replace(" ", "").upper().replace("U", "T")
            if tname not in by_name:
                by_name[tname] = []
                order.append(tname)
            by_name[tname].append(frag)
    return order, ["".join(by_name[n]) for n in order]


def translate_codon(triplet: str, table: Dict[str, str]) -> Optional[str]:
    if len(triplet) != 3 or any(ch not in "ACGT" for ch in triplet):
        return None
    aa = table.get(triplet)
    if aa is None or aa == "*":
        return None
    return aa


def build_reference_aa(
    names: List[str],
    seqs: List[str],
    ref_mode: str,
    code_name: str,
) -> str:
    if not seqs:
        raise ValueError("Empty alignment")
    n_nt = len(seqs[0])
    if n_nt % 3 != 0 or any(len(s) != n_nt for s in seqs):
        raise ValueError("Codon alignment must have uniform length divisible by 3")
    n_sites = n_nt // 3

    table = dict(STANDARD_TABLE)
    if code_name not in CODE_OVERRIDES:
        raise ValueError(f"Unsupported standalone genetic code '{code_name}'")
    table.update(CODE_OVERRIDES[code_name])

    raw_consensus: List[str] = []
    sense_counts: List[int] = []
    for c in range(n_sites):
        counts: Dict[str, int] = {}
        n_sense = 0
        for s in seqs:
            aa = translate_codon(s[3 * c : 3 * c + 3], table)
            if aa is not None:
                counts[aa] = counts.get(aa, 0) + 1
                n_sense += 1
        sense_counts.append(n_sense)
        if counts:
            best = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
            raw_consensus.append(best)
        else:
            raw_consensus.append("-")

    n_taxa = len(seqs)
    has_majority = any(cnt * 2 >= n_taxa for cnt in sense_counts)
    majority_consensus = [
        raw_consensus[c]
        if (sense_counts[c] * 2 >= n_taxa if has_majority else sense_counts[c] > 0)
        else "-"
        for c in range(n_sites)
    ]

    if ref_mode.startswith("taxon:"):
        target = ref_mode.split(":", 1)[1].strip()
        idx = None
        for i, n in enumerate(names):
            if n == target or target.lower() in n.lower():
                idx = i
                break
        if idx is None:
            raise ValueError(f"Reference taxon '{target}' not found in alignment")
        s = seqs[idx]
        out: List[str] = []
        for c in range(n_sites):
            trip = s[3 * c : 3 * c + 3]
            aa = translate_codon(trip, table)
            if aa is not None:
                out.append(aa)
            elif len(trip) == 3 and all(ch not in "-.?" for ch in trip) and table.get(trip) != "*":
                out.append(raw_consensus[c])
            else:
                out.append("-")
        return "".join(out)

    return "".join(majority_consensus)


def find_local_pt_checkpoint(model_name: str, cache_dir: Optional[str]) -> Optional[Path]:
    candidates: List[Path] = []
    if cache_dir:
        cd = Path(cache_dir).expanduser()
        candidates.extend([cd / f"{model_name}.pt", cd / "checkpoints" / f"{model_name}.pt"])
    env_cache = os.environ.get("HYPHY_ESM_CACHE")
    if env_cache:
        ec = Path(env_cache).expanduser()
        candidates.extend([ec / f"{model_name}.pt", ec / "checkpoints" / f"{model_name}.pt"])
    torch_home = Path(os.environ.get("TORCH_HOME", str(Path.home() / ".cache" / "torch"))).expanduser()
    candidates.append(torch_home / "hub" / "checkpoints" / f"{model_name}.pt")
    candidates.append(Path.home() / ".cache" / "hyphy-esm" / f"{model_name}.pt")
    for p in candidates:
        if p.is_file():
            return p
    return None


def resolve_device(torch_mod, req: str):
    req = (req or "auto").lower()
    if req == "cuda":
        if not torch_mod.cuda.is_available():
            raise RuntimeError("CUDA requested but not available")
        return torch_mod.device("cuda")
    if req == "mps":
        if not (hasattr(torch_mod.backends, "mps") and torch_mod.backends.mps.is_available()):
            raise RuntimeError("MPS requested but not available")
        return torch_mod.device("mps")
    if req == "cpu":
        return torch_mod.device("cpu")
    if torch_mod.cuda.is_available():
        return torch_mod.device("cuda")
    if hasattr(torch_mod.backends, "mps") and torch_mod.backends.mps.is_available():
        return torch_mod.device("mps")
    return torch_mod.device("cpu")


def load_esm_backend(model_name: str, cache_dir: Optional[str], allow_download: bool, check_only: bool):
    try:
        import torch
    except Exception as exc:
        eprint(f"HYPHY_ESM_NO_PACKAGE: PyTorch unavailable ({exc})")
        sys.exit(EXIT_NO_PACKAGE)

    hf_repo = SUPPORTED_MODELS.get(model_name, f"facebook/{model_name}")
    local_pt = find_local_pt_checkpoint(model_name, cache_dir)

    # Backend 1: fair-esm (prefers local .pt checkpoint, falls back to hub if download allowed)
    esm_mod = None
    try:
        import esm as esm_mod  # type: ignore
    except Exception:
        esm_mod = None

    if esm_mod is not None and local_pt is not None:
        if check_only:
            return ("fair-esm", str(local_pt), None, None)
        if hasattr(torch.serialization, "safe_globals"):
            with torch.serialization.safe_globals([argparse.Namespace]):
                model, alphabet = esm_mod.pretrained.load_model_and_alphabet_local(str(local_pt))
        else:
            model, alphabet = esm_mod.pretrained.load_model_and_alphabet_local(str(local_pt))
        return ("fair-esm", torch, model, alphabet)

    # Backend 2: HuggingFace transformers (offline-first cache probe)
    tf_mod = None
    try:
        import transformers as tf_mod  # type: ignore
    except Exception:
        tf_mod = None

    if tf_mod is not None:
        hf_kwargs = {"local_files_only": True}
        if cache_dir:
            hf_kwargs["cache_dir"] = cache_dir
        try:
            tok = tf_mod.AutoTokenizer.from_pretrained(hf_repo, **hf_kwargs)
            if check_only:
                # Verify config + weights exist locally
                tf_mod.EsmForMaskedLM.from_pretrained(hf_repo, **hf_kwargs)
                return ("transformers", hf_repo, None, None)
            mdl = tf_mod.EsmForMaskedLM.from_pretrained(hf_repo, **hf_kwargs)
            return ("transformers", torch, mdl, tok)
        except Exception:
            pass

    if esm_mod is None and tf_mod is None:
        eprint("HYPHY_ESM_NO_PACKAGE: neither 'fair-esm' nor 'transformers' is installed in Python")
        sys.exit(EXIT_NO_PACKAGE)

    if not allow_download:
        eprint(
            f"HYPHY_ESM_NO_WEIGHTS: weights for '{model_name}' are not cached locally and --no-download is set"
        )
        sys.exit(EXIT_NO_WEIGHTS)

    if check_only:
        return ("download_needed", model_name, None, None)

    if esm_mod is not None:
        if hasattr(torch.serialization, "safe_globals"):
            with torch.serialization.safe_globals([argparse.Namespace]):
                model, alphabet = esm_mod.pretrained.load_model_and_alphabet(model_name)
        else:
            model, alphabet = esm_mod.pretrained.load_model_and_alphabet(model_name)
        return ("fair-esm", torch, model, alphabet)

    hf_dl_kwargs = {}
    if cache_dir:
        hf_dl_kwargs["cache_dir"] = cache_dir
    tok = tf_mod.AutoTokenizer.from_pretrained(hf_repo, **hf_dl_kwargs)
    mdl = tf_mod.EsmForMaskedLM.from_pretrained(hf_repo, **hf_dl_kwargs)
    return ("transformers", torch, mdl, tok)


def plan_windows(seq_len: int) -> List[Tuple[int, int]]:
    if seq_len <= MAX_ESM_RESIDUES:
        return [(0, seq_len)]
    windows: List[Tuple[int, int]] = []
    start = 0
    while start + MAX_ESM_RESIDUES < seq_len:
        windows.append((start, start + MAX_ESM_RESIDUES))
        start += WINDOW_STRIDE
    last_start = max(0, seq_len - MAX_ESM_RESIDUES)
    if not windows or windows[-1][0] != last_start:
        windows.append((last_start, seq_len))
    return windows


def assign_best_windows(seq_len: int, windows: List[Tuple[int, int]]) -> Dict[int, List[int]]:
    assignments: Dict[int, List[int]] = {wi: [] for wi in range(len(windows))}
    for pos in range(seq_len):
        best_wi = 0
        best_margin = -1
        for wi, (ws, we) in enumerate(windows):
            if ws <= pos < we:
                # Edge-aware context margin: full preference toward interior of each window
                left_d = pos - ws if ws > 0 else 10**6
                right_d = (we - 1) - pos if we < seq_len else 10**6
                margin = min(left_d, right_d)
                if margin > best_margin:
                    best_margin = margin
                    best_wi = wi
        assignments[best_wi].append(pos)
    return assignments


def compute_masked_marginals(
    ref_aa: str,
    backend_tuple,
    device_str: str,
    batch_size: int,
) -> Tuple[List[List[float]], bool]:
    kind, torch, model, tok_or_alpha = backend_tuple
    device = resolve_device(torch, device_str)
    model = model.to(device)
    model.eval()

    n_cols = len(ref_aa)
    ungapped_cols = [c for c, aa in enumerate(ref_aa) if aa in ALPHABET]
    ungapped_seq = "".join(ref_aa[c] for c in ungapped_cols)
    m_len = len(ungapped_seq)

    potentials: List[List[float]] = [[0.0] * 20 for _ in range(n_cols)]
    if m_len == 0:
        return potentials, False

    windows = plan_windows(m_len)
    windowed = m_len > MAX_ESM_RESIDUES
    by_window = assign_best_windows(m_len, windows)

    if kind == "fair-esm":
        aa_tok_ids = [tok_or_alpha.get_idx(aa) for aa in ALPHABET]
        mask_idx = tok_or_alpha.mask_idx
        batch_converter = tok_or_alpha.get_batch_converter()
    else:
        aa_tok_ids = [tok_or_alpha.convert_tokens_to_ids(aa) for aa in ALPHABET]
        mask_idx = tok_or_alpha.mask_token_id
        if any(t is None or t < 0 for t in aa_tok_ids):
            raise RuntimeError("Failed to resolve ESM amino-acid token IDs from HuggingFace tokenizer")

    aa_tok_tensor = torch.tensor(aa_tok_ids, dtype=torch.long, device=device)

    with torch.no_grad():
        for wi, (ws, we) in enumerate(windows):
            positions = by_window[wi]
            if not positions:
                continue
            sub_seq = ungapped_seq[ws:we]
            if kind == "fair-esm":
                _, _, base_tokens = batch_converter([("ref", sub_seq)])
                base_tokens = base_tokens.to(device)  # [1, L_win + 2]
            else:
                enc = tok_or_alpha(sub_seq, return_tensors="pt", add_special_tokens=True)
                base_tokens = enc["input_ids"].to(device)

            for b0 in range(0, len(positions), max(1, batch_size)):
                chunk_pos = positions[b0 : b0 + max(1, batch_size)]
                bsz = len(chunk_pos)
                batch_toks = base_tokens.repeat(bsz, 1)
                local_tok_indices = []
                for bi, global_i in enumerate(chunk_pos):
                    local_tok = (global_i - ws) + 1  # +1 skips BOS
                    batch_toks[bi, local_tok] = mask_idx
                    local_tok_indices.append(local_tok)

                if kind == "fair-esm":
                    out = model(batch_toks, repr_layers=[], return_contacts=False)
                    logits = out["logits"]
                else:
                    logits = model(input_ids=batch_toks).logits

                row_idx = torch.arange(bsz, device=device)
                tok_idx = torch.tensor(local_tok_indices, dtype=torch.long, device=device)
                masked_logits = logits[row_idx, tok_idx, :]  # [bsz, vocab]
                aa_logits = masked_logits.index_select(dim=-1, index=aa_tok_tensor).detach().cpu().to(torch.float64)
                # Zero-sum gauge centering: h_{r,a} = l_{r,a} - mean_b l_{r,b}
                centered = aa_logits - aa_logits.mean(dim=-1, keepdim=True)
                rows_py = centered.tolist()
                for bi, global_i in enumerate(chunk_pos):
                    col = ungapped_cols[global_i]
                    potentials[col] = [round(float(v), 6) for v in rows_py[bi]]

    return potentials, windowed


def compute_k4_pooled_marginals(
    medoids_payload: dict,
    backend_tuple,
    device_str: str,
    batch_size: int,
) -> Tuple[List[List[float]], bool, str]:
    meds = medoids_payload.get("medoids", [])
    site_weights = medoids_payload.get("site_weights", [])
    ref_aa = medoids_payload.get("reference_sequence_aa", "")
    if not meds or not site_weights:
        raise ValueError("--medoids-json must contain non-empty 'medoids' and 'site_weights'")
    n_sites = len(site_weights)
    if not ref_aa:
        ref_aa = meds[0]["aa_seq"]
    accum = [[0.0] * 20 for _ in range(n_sites)]
    w_tot = [0.0] * n_sites
    any_windowed = False
    for m_idx, med in enumerate(meds):
        m_seq = med["aa_seq"].strip().upper()
        pots_m, win_m = compute_masked_marginals(m_seq, backend_tuple, device_str, batch_size)
        any_windowed = any_windowed or win_m
        for s in range(min(n_sites, len(pots_m))):
            if m_seq[s] not in ALPHABET:
                continue
            w = float(site_weights[s][m_idx])
            if w <= 0.0:
                continue
            w_tot[s] += w
            row_m = pots_m[s]
            for a in range(20):
                accum[s][a] += w * float(row_m[a])

    out: List[List[float]] = []
    for s in range(n_sites):
        wt = w_tot[s]
        if wt <= 0.0:
            out.append([0.0] * 20)
            continue
        row = [accum[s][a] / wt for a in range(20)]
        mu = sum(row) / 20.0
        out.append([round(row[a] - mu, 6) for a in range(20)])
    return out, any_windowed, ref_aa


def main() -> int:
    ap = argparse.ArgumentParser(description="Generate hyphy3_site_priors_v1 JSON.")
    ap.add_argument("--alignment", help="Path to codon alignment (FASTA or NEXUS)")
    ap.add_argument("--output", help="Path to output site_priors_v1 JSON")
    ap.add_argument("--model", default="esm2_t33_650M_UR50D", help="ESM-2 model name")
    ap.add_argument("--ref-aa", default=None, help="Pre-reconstructed amino-acid string (gaps as '-')")
    ap.add_argument("--ref-aa-file", default=None, help="File containing pre-reconstructed reference AA string")
    ap.add_argument("--medoids-json", default=None, help="JSON with K<=4 dispersed medoids and per-site ACL weights")
    ap.add_argument("--ref-mode", default="consensus", help="Reference mode metadata tag")
    ap.add_argument("--code", default="Universal", help="Genetic code for standalone FASTA/NEXUS translation")
    ap.add_argument("--alignment-sha256", default=None, help="Optional SHA-256 override of input alignment")
    ap.add_argument("--device", default="auto", choices=["auto", "cuda", "mps", "cpu"])
    ap.add_argument("--batch-size", type=int, default=16)
    ap.add_argument("--cache-dir", default=None)
    ap.add_argument("--no-download", action="store_true", help="Fail with exit 4 if weights are not locally cached")
    ap.add_argument("--check", action="store_true", help="Verify runtime packages and local weights only")
    args = ap.parse_args()

    allow_download = not args.no_download
    backend = load_esm_backend(args.model, args.cache_dir, allow_download, args.check)
    if args.check:
        print(f"OK {backend[0]} {backend[1]}")
        return EXIT_OK

    if not args.alignment or not args.output:
        eprint("ERROR: --alignment and --output are required unless --check is set")
        return EXIT_BAD_ARGS

    aln_sha = args.alignment_sha256 or compute_sha256(args.alignment)
    if args.medoids_json:
        with open(args.medoids_json, "r", encoding="utf-8") as mf:
            medoids_payload = json.load(mf)
        potentials, windowed, ref_aa = compute_k4_pooled_marginals(
            medoids_payload, backend, args.device, args.batch_size
        )
    else:
        ref_aa = args.ref_aa
        if args.ref_aa_file:
            with open(args.ref_aa_file, "r", encoding="utf-8") as fh:
                ref_aa = "".join(fh.read().split()).upper()

        if ref_aa is None:
            names, seqs = load_codon_alignment(args.alignment)
            ref_aa = build_reference_aa(names, seqs, args.ref_mode, args.code)
        else:
            ref_aa = ref_aa.strip().upper()

        potentials, windowed = compute_masked_marginals(ref_aa, backend, args.device, args.batch_size)

    payload = {
        "schema": "hyphy3_site_priors_v1",
        "model": args.model,
        "alphabet": ALPHABET,
        "n_sites": len(ref_aa),
        "reference_mode": args.ref_mode,
        "reference_sequence_aa": ref_aa,
        "alignment_sha256": aln_sha,
        "windowed_inference": bool(windowed),
        "log_potentials": potentials,
    }

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=".esm_priors_", suffix=".tmp", dir=str(out_path.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, separators=(",", ":"))
            fh.write("\n")
        os.replace(tmp_name, str(out_path))
    finally:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)

    return EXIT_OK


if __name__ == "__main__":
    try:
        sys.exit(main())
    except SystemExit:
        raise
    except Exception as exc:
        eprint(f"HYPHY_ESM_ERROR: {type(exc).__name__}: {exc}")
        sys.exit(EXIT_FAIL)
