# Guide & Worked Examples: Recent Updates in HyPhy 3 (`v0.3.0`: `WALRUS`, `RELAX`, Custom Genetic Codes, `code-scan`, `dual-frame`, and `hyphaeon-gen`)

This document explains the mathematical, algorithmic, and CLI/Python changes added in **HyPhy 3 `v0.3.0`** (Waves 1–4 plus `hyphaeon-gen` in `/Users/sergei/Development/hyphy-3`), accompanied by **reproducible worked examples** executed directly on `m4.local` (Apple Silicon Release build, OpenMP) against bundled repository datasets and deterministic self-contained scripts.

> **Reproducibility Note:** Every log-likelihood, $\text{AIC}_c$, LRT, $p$-value, parameter estimate, JSON snippet, error message, and wall-clock runtime below was captured directly from running `./build/hyphy3` and `PYTHONPATH=python:build python3 -c "import hyphy3"` on `m4.local`. Nothing is approximated or hand-edited.

---

## Overview of Recent Changes

| Area | Feature / Fix | CLI Flag / Subcommand | Python API | Key Header / Source |
| :--- | :--- | :--- | :--- | :--- |
| **Wave 1A** | Extract unquoted numeric & SH-aLRT internal Newick support labels into `TreeNode::support_label` | Automatic in `Tree::from_newick` / `from_newick_file` | `TreeNode.support_label` | [`include/hyphy/core/tree.hpp`](../include/hyphy/core/tree.hpp) |
| **Wave 1B** | Protect tagged/labeled trees from coupled SPR by default; transfer tags safely across pruned/rearranged trees; replace substring `--branches` matching with exact token matching; throw on 0 or all branches matched | `hyphy3 walrus --branches <spec>` / `--spr` (opt-in override) | `CharacterizeSettings.force_spr_on_tagged_tree` | [`include/hyphy/analyses/characterize.hpp`](../include/hyphy/analyses/characterize.hpp), [`src/apps/hyphy_characterize.cpp`](../src/apps/hyphy_characterize.cpp) |
| **Wave 1C** | Partition-scaled branch-length optimization in `RELAX` (`Auto` enables `Scaled` for $N \ge 120$ with borderline-LRT per-branch polish) | `hyphy3 relax --branch-lengths <auto\|joint\|scaled\|fixed>` / `--fast` | `RELAXSettings.branch_length_mode` | [`include/hyphy/analyses/relax.hpp`](../include/hyphy/analyses/relax.hpp), [`src/apps/hyphy_relax.cpp`](../src/apps/hyphy_relax.cpp) |
| **Wave 2A** | Arbitrary custom genetic codes (`BASE+CODON=AA,...` and standalone `CODON=AA,...`, supporting RNA `U` and `*`/`STOP`/`TER`) | `--code "Universal+TAG=E"`, `--custom-code "TAG=E,TGA=W"` | `GeneticCode.from_name(...)` | [`include/hyphy/core/genetic_code.hpp`](../include/hyphy/core/genetic_code.hpp), [`include/hyphy/core/cli_common.hpp`](../include/hyphy/core/cli_common.hpp) |
| **Wave 2B** | Full branch-heterogeneous 64-codon `1H+2H+3H` CTMC engine with `M0/M1/M2/M3` ladder, 21-AA focal screen, multi-hit + BLOSUM62/binomial 2-step guardrail, breakage null controls, 64-state Inside-Outside ancestral audits, v3 JSON schema & standalone HTML report | `hyphy3 code-scan`, `hyphy3 report` | `CodeScanSettings`, `run_code_scan(...)`, `CodeScanResult` | [`include/hyphy/analyses/code_scan.hpp`](../include/hyphy/analyses/code_scan.hpp), [`src/apps/hyphy_code_scan.cpp`](../src/apps/hyphy_code_scan.cpp), [`schemas/v3/code_scan.v3.schema.json`](../schemas/v3/code_scan.v3.schema.json) |
| **Wave 3** | Audit fixes: `PRIME --branches FG`, `MSS` small-clade convergence & depth fields, `--no-html` CLI parity, exact alignment diagnostics, `RELAX` ref/BG & quality audit, `code-scan` auto-`M3` promotion, `WALRUS` Gate 3 `--divergent` & Gate 4 self-homologous tandem duplication admission | `--branches`, `--no-html`, `--divergent`, auto-`M3` | `CodeScanResult.auto_promoted_m3` | [`include/hyphy/analyses/prime.hpp`](../include/hyphy/analyses/prime.hpp), [`include/hyphy/analyses/mss.hpp`](../include/hyphy/analyses/mss.hpp), [`include/hyphy/analyses/joint_align.hpp`](../include/hyphy/analyses/joint_align.hpp), [`tests/test_wave3_audit_fixes.cpp`](../tests/test_wave3_audit_fixes.cpp) |
| **Wave 4E** | `RELAX` $K=50$ ridge stabilization (`kMaxPurifyingW1 = 0.95`, relative convergence tol, interior `K<=25` probe), trailing `_{FG}`/`_{BG}`/`{TAG}` FASTA header normalization, short diverged uORF Gate-3 excursion scaling (`median_codons < 25`), `-b`/`-o` CLI aliases | `-b`, `-o`, automatic header stripping | `Alignment.header_branch_tags` | [`include/hyphy/analyses/relax.hpp`](../include/hyphy/analyses/relax.hpp), [`include/hyphy/core/alignment.hpp`](../include/hyphy/core/alignment.hpp), [`include/hyphy/core/cli_common.hpp`](../include/hyphy/core/cli_common.hpp) |
| **Wave 4A** | Domain-partitioned `RELAX` ($H_0 \subset H_1 \subset H_2$, Holm-Bonferroni, coverage/truncation flags, heterogeneity LRT) + `WALRUS` integration | `hyphy3 relax --domains <spec\|file>` (`--domains-only`, `--domain-omegas`) | `RELAXDomainOmegaMode`, `RELAXDomainFitRow`, `RELAXDomainAnalysis` | [`include/hyphy/analyses/relax.hpp`](../include/hyphy/analyses/relax.hpp), [`schemas/v3/relax.v3.schema.json`](../schemas/v3/relax.v3.schema.json) |
| **Wave 4B** | `code-scan` C-terminal boundary stop-penalty release & `+1`/`+2` ATG overlap audit (`4B-1`); `WALRUS` Stage-0 64-codon genetic-code pre-gate (`4B-3`, aligned + unaligned) | `code-scan --terminal-boundary [auto\|col\|start-end]`, `walrus --auto-code` | `CodeScanTerminalBoundaryAudit`, `GeneticCodeStage0Audit` | [`include/hyphy/analyses/code_scan.hpp`](../include/hyphy/analyses/code_scan.hpp), [`include/hyphy/analyses/characterize.hpp`](../include/hyphy/analyses/characterize.hpp) |
| **Wave 4D** | `FEL` + `WALRUS` invariant-site & synonymous-island cross-annotation (`4D-1`); branch-context-conditioned `64 × 64` Dual-Frame vs. Cis-RNA adjudicator (`4D-2`, forward default + `--antisense`) & Stage-4B auto-adjudication | `hyphy3 fel`, `hyphy3 dual-frame --window <spec> [--antisense]`, `walrus --antisense` | `DualFrameSettings`, `DualFrameFrameFit`, `DualFrameWindowResult`, `DualFrameResult`, `run_dual_frame` | [`include/hyphy/analyses/fel.hpp`](../include/hyphy/analyses/fel.hpp), [`include/hyphy/analyses/dual_frame.hpp`](../include/hyphy/analyses/dual_frame.hpp), [`schemas/v3/dual_frame.v3.schema.json`](../schemas/v3/dual_frame.v3.schema.json) |
| **Epistasis** | Coupled full-sequence epistatic codon landscape engine (6-rung ladder + Hobolth–Stone path integral + Coupled Epistatic ASR & branch mutation ordering) | `hyphy3 hyphaeon-gen --landscape <json> --asr <out.json>` | `run_hyphaeon_gen`, `run_hyphaeon_asr`, `score_hyphaeon_mutations` | [`include/hyphy/analyses/epistatic_landscape.hpp`](../include/hyphy/analyses/epistatic_landscape.hpp), [`src/apps/hyphy_hyphaeon_gen.cpp`](../src/apps/hyphy_hyphaeon_gen.cpp) |

---

## 1. Numeric Newick Internal Support Label Extraction (`TreeNode::support_label`)

### What Changed and Why

Previously, `Tree::from_newick` stored unquoted internal bootstrap/posterior strings (such as `1.000000`, `0.875`, `96.5/100`, or integer `1`) directly in `TreeNode::name`. Downstream parsers and branch-selection specs could confuse numeric support values with taxon/clade names or collide with auto-generated keys.

Now:
- `TreeNode` carries a dedicated `std::string support_label;` field (also exposed read-only in Python as `node.support_label`).
- During Newick parsing, `from_newick` tracks whether a label was quoted (`was_quoted`).
- For **unquoted internal nodes**, if the label consists strictly of finite numeric tokens separated by `/` (e.g., `1.000`, `0.875`, `96.5/100`, `1`), it is moved into `support_label` and `name` is cleared so auto-naming assigns a strictly unique `NodeN` identifier.
- **Quoted** internal labels (e.g., `'1.000'`) remain in `name` with an empty `support_label`.
- Branch regime annotations (`{FG}` before or after the branch length, e.g., `)0.99{FG}:0.04` or `)0.95:0.02{FG}`) remain preserved in `model_tag`.

### Worked Example 1 — Parsing `tests/data/rbp3.nex` and Mixed SH-aLRT / `{FG}` / Quoted Labels

```bash
PYTHONPATH=python:build python3 - << 'PY'
import hyphy3

# 1. Real 54-taxon mammalian RBP3 embedded NEXUS tree with unquoted Bayesian posteriors
t_rbp3 = hyphy3.Tree.from_newick_file("tests/data/rbp3.nex", True)
internal = [n for n in t_rbp3.nodes if not n.is_leaf]
sup_nodes = [n for n in internal if n.support_label]
names = [n.name for n in t_rbp3.nodes]
print(f"RBP3 nodes={len(t_rbp3.nodes)} leaves={t_rbp3.num_leaves()} internal={len(internal)} "
      f"with_support={len(sup_nodes)} unique_names={len(set(names)) == len(names)}")
print("RBP3 sample support nodes:", [(n.name, n.support_label, round(n.branch_length, 6)) for n in sup_nodes[:6]])

# 2. Mixed SH-aLRT support, {FG}-tagged posterior, and quoted numeric clade name
nwk = "(((A:0.1,B:0.1)96.5/100:0.04,C:0.1)0.99{FG}:0.03,(D:0.1,E:0.1)'1.000':0.05);"
t_mix = hyphy3.Tree.from_newick(nwk, True)
print("Mixed Newick internal nodes:", [(n.name, n.support_label, round(n.branch_length, 4)) for n in t_mix.nodes if not n.is_leaf])
PY
```

**Observed Output (`m4.local`):**

```text
RBP3 nodes=106 leaves=54 internal=52 with_support=51 unique_names=True
RBP3 sample support nodes: [('Node2', '1.000000', 0.129113), ('Node3', '0.764000', 0.012225), ('Node4', '0.996000', 0.046932), ('Node5', '0.777000', 0.007243), ('Node6', '1.000000', 0.127017), ('Node7', '1.000000', 0.150627)]
Mixed Newick internal nodes: [('Node1', '', 0.0), ('Node2', '0.99', 0.03), ('Node3', '96.5/100', 0.04), ('1.000', '', 0.05)]
```

Notice that `51/52` internal nodes in `RBP3` (every non-root internal node) cleanly retain their Bayesian posterior in `support_label` while receiving unique `NodeN` identifiers, `96.5/100` moves to `support_label`, and quoted `'1.000'` stays in `name`.

---

## 2. WALRUS Tagged-Tree Protection & Strict `--branches` Semantics

### What Changed and Why

Two subtle bugs affected explicit branch-partition runs in `hyphy3 walrus` (`characterize`):
1. **Topology drift on tagged trees:** `JointAlignEngine` ran coupled SPR topology moves even when the user supplied `{TAG}` annotations or `--branches` / `--labels`.
2. **Unsafe substring matching and silent fallback:** Branch selection previously checked `nm.find(resolved_fg_spec) != std::string::npos` (so `--branches T` could match taxon names like `"Rat"` or `"Cat"`), and if 0 branches matched, WALRUS silently fell back to `"Autonomous BIC-Gated Clade Scan"`.

Now:
- Coupled SPR is **disabled automatically** when `--branches`, `--labels`, or `{TAG}` annotations (including embedded tagged trees) are present. Pass `--spr` to explicitly override this safeguard.
- `transfer_model_tags` preserves `model_tag` across `JointAlignEngine` using exact leaf-name matching for leaves and Zobrist bipartition hashing (preferring tagged nodes on ties) for internal nodes, preventing pruned superset trees from overwriting a tagged leaf with an untagged collapsed parent.
- Branch selection uses **exact token matching** (case-insensitive tag match including standard foreground synonyms, or exact branch name match) — never substring search.
- Explicit `--branches` or `--labels` specifications that match **0 branches** or **all branches** (leaving 0 reference branches) fail immediately with a non-zero exit code.

### Worked Example 2 — Tip-List Partition, Polyphyletic `{FG}`, and Fail-Fast Rejections on `CD2`

```bash
# 2A. Direct comma-separated tip list with clade propagation (default internal-nodes=All)
./build/hyphy3 walrus \
  -a benchmarks/data/cd2.fna \
  -t benchmarks/data/cd2.nwk \
  --branches Human,Chimp,Baboon,RhMonkey \
  -o doc_out/ex2_cd2_walrus.json --no-html -q

# 2B. Polyphyletic 2-clade {FG} tags preserved with default SPR setting (no --no-spr needed)
cat > doc_out/cd2_poly.nwk << 'EOF'
((((Pig:0.147969,Cow:0.213430){FG}:0.085099,Horse:0.165787,Cat:0.264806):0.058611,((RhMonkey:0.002015,Baboon:0.003108):0.022733,(Human:0.004349,Chimp:0.000799){FG}:0.011873):0.101856):0.340802,Rat:0.050958,Mouse:0.097950);
EOF
./build/hyphy3 walrus \
  -a benchmarks/data/cd2.fna \
  -t doc_out/cd2_poly.nwk \
  -o doc_out/ex2_cd2_poly.json --no-html -q

# 2C. Strict rejection (no substring match against Rat/Cat, no silent fallback)
./build/hyphy3 walrus -a benchmarks/data/cd2.fna -t benchmarks/data/cd2.nwk --branches T -o doc_out/fail_t.json --no-html -q
./build/hyphy3 walrus -a benchmarks/data/cd2.fna -t benchmarks/data/cd2.nwk --branches NO_SUCH_TAG -o doc_out/fail_none.json --no-html -q
```

**Observed Results (`m4.local`):**

| Run | `partition_source` | Test / Ref Branches | `clade_relax_k` | LRT | $p$-value | $\Delta\text{BIC}$ | Call | Contrast-FEL Diff. Sites | Preserved `model_tag` Nodes |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- | :---: | :--- |
| **2A (`cd2_tiplist`)** | `User {Foreground} Tags` | `7 / 9` | `4.5000` | `0.388` | `0.5333` | `-7.616` | `Baseline` | `13` | `Node4`, `Node5`, `RhMonkey`, `Baboon`, `Node6`, `Human`, `Chimp` (`Foreground`), plus `Group2`/`Group3` |
| **2B (`cd2_poly_fg`)** | `User {Foreground} Tags` | `2 / 14` | `0.1500` | `8.841` | `0.002945` | `+0.837` | `Relaxed` | `10` | `('Node4', 'FG')`, `('Node7', 'FG')` |

**Negative test stderr and exit codes:**

```text
--- Negative test: --branches T ---
Error: No branches matched '--branches T'.
(exit=1)
--- Negative test: --branches NO_SUCH_TAG ---
Error: No branches matched '--branches NO_SUCH_TAG'.
(exit=1)
```

---

## 3. Fast Partition-Scaled Branch-Length Optimization in `RELAX`

### What Changed and Why

On large phylogenies ($N \ge 120$), full $B$-dimensional per-branch L-BFGS refinement inside every alternating cycle of Phases 1–4 dominates wall-clock runtime. `RELAXSettings` now provides `RELAXBranchLengthMode`:

| Mode | CLI Flag | Behavior |
| :--- | :--- | :--- |
| **`Auto`** *(default)* | `--branch-lengths auto` | Selects `Joint` for $N < 120$ and `Scaled` for $N \ge 120$. In `Auto`-triggered `Scaled` runs, if the preliminary LRT lands in the borderline zone `[1.5, 8.0]`, runs 1 per-branch polish cycle on both Null and Alternative (re-checking `Start B` if needed). |
| **`Joint`** | `--branch-lengths joint` | Full per-branch L-BFGS refinement every cycle in Phases 1–4 (legacy default). |
| **`Scaled`** | `--branch-lengths scaled` or `--fast` | Caps Phase 1 GTR polish at 3 cycles and Phase 2 MG94 refinement at $\min(2, \max(1, \text{max\_joint\_cycles}))$ cycles; inside Phases 3–4 `joint_optimize`, replaces $B$-dim L-BFGS with log-scale partition scalers $(s_R, s_T[, s_U]) \in [0.05, 20.0]$ optimized via `NelderMeadND<2>/<3>`. |
| **`Fixed`** | `--branch-lengths fixed` or `--no-branch-opt` | Keeps initial GTR branch lengths fixed (global scaling only, no per-branch Phase 2 polish). |

### Worked Example 3A — `joint` vs `scaled` (`--fast`) vs `fixed` on `tests/data/Fig4E.nex`

Dataset: `33` taxa × `286` codons (`17` Test / `47` Reference branches), `--threads 8`.

```bash
for mode in joint scaled fixed; do
  ./build/hyphy3 relax \
    --alignment tests/data/Fig4E.nex \
    --branch-lengths "$mode" \
    --threads 8 \
    --output "doc_out/ex3_fig4e_${mode}.json" \
    --no-progress
done
```

| Mode | Wall Time | GTR $\ln L$ | MG94 $\ln L$ | Null $\ln L$ | Alt $\ln L$ | $\hat{K}$ | LRT | $p$-value |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`joint`** | `69.29 s` | `-5317.288` | `-4985.065` | `-5044.361` | `-4982.920` | `0.000010` | `122.881` | `1.4804e-28` |
| **`scaled` (`--fast`)** | **`26.15 s` (`2.65×` faster)** | `-5317.288` | `-4985.323` | `-5045.274` | `-4983.199` | `0.000010` | `124.149` | `7.8139e-29` |
| **`fixed` (`--no-branch-opt`)** | `26.68 s` | `-5317.289` | `-4996.426` | `-5046.728` | `-4985.625` | `0.000010` | `122.207` | `2.0800e-28` |

`scaled` achieves **the same speed as `fixed`** while staying within **0.28 nats** of full `joint` on the Alternative model (versus `fixed` losing **11.36 nats** on MG94 and **2.71 nats** on Alt).

### Worked Example 3B — Auto-Triggered `Scaled` Mode on 274-Taxon Influenza A `NP`

Dataset: `examples/esm_showcase/influenza_np.fasta` + `influenza_np.nwk` (`274` taxa × `498` codons; `34` `H2N2` Test branches vs `511` Reference branches).

```bash
./build/hyphy3 relax \
  --alignment examples/esm_showcase/influenza_np.fasta \
  --tree examples/esm_showcase/influenza_np.nwk \
  --test-regex "H2N2" \
  --branch-lengths auto \
  --threads 8 \
  --output doc_out/ex3_np_auto.json \
  --no-progress
```

**Observed Output (`m4.local`):**

```text
NP auto (N=274, C=498): wall=139.50s GTR=-13994.818 MG94=-13085.811 Null=-13069.843 Alt=-13063.200 K=0.451056 LRT=13.285 p=2.6754e-04 decision='Relaxed selection detected on test branches'
Test Branches      : 34 branches
Reference Branches : 511 branches
Total Execution Time : 139.31 s
```

---

## 4. Arbitrary Custom Genetic Codes (`--code "BASE+CODON=AA"` and `--custom-code`)

### What Changed and Why

Previously, `--code` accepted only fixed NCBI table names or numbers. Studying lineage-specific codon reassignments (e.g., `TAG=E`, `TGC=W`) forced users to proxy them by rewriting sequences in FASTA files.

`GeneticCode::from_name` and `CommonCLIOptions` now accept dynamic codon overrides across `hyphy3` subcommands (`fel`, `meme`, `busted`, `relax`, `contrast-fel`, `prime`, `walrus`/`characterize`, `hyphaeon-gen`, `code-scan`):
- **Inline syntax:** `--code "Universal+TAG=E"`, `--code "4+UGU=C,UGC=W"`, or standalone `--code "TAG=E,TGA=W"` (defaults base to `Universal`; `transl_table=N` continues to resolve as an NCBI table alias).
- **Separate flag:** `--code Universal --custom-code "TGA=W,ATA=M,AGA=*,AGG=*"` (also accepts semicolons, RNA `U` mapped to `T`, and `*` / `X` / `STOP` / `TER` for stop codons).
- **Validation:** Malformed entries, unknown nucleotides, missing `=`, or invalid amino acid symbols throw immediately.

### Worked Example 4 — Exact Parity on Mammalian mtDNA (`benchmarks/data/COXI.nex`)

`benchmarks/data/COXI.nex` (`21` mammalian taxa × `510` codons) contains abundant in-frame `TGA` (Trp) and `ATA` (Met) codons. Expressing the vertebrate mitochondrial code as an inline override or via `--custom-code` reproduces `--code Vertebrate-mtDNA` bit-for-bit:

```bash
./build/hyphy3 fel --alignment benchmarks/data/COXI.nex --code Vertebrate-mtDNA --output doc_out/ex4_coxi_vert.json --no-progress
./build/hyphy3 fel --alignment benchmarks/data/COXI.nex --code "Universal+TGA=W,ATA=M,AGA=*,AGG=*" --output doc_out/ex4_coxi_custom_inline.json --no-progress
./build/hyphy3 fel --alignment benchmarks/data/COXI.nex --code Universal --custom-code "TGA=W,ATA=M,AGA=*,AGG=*" --output doc_out/ex4_coxi_custom_flag.json --no-progress
```

| Invocation | Reported `genetic_code.name` | Sense Codons | GTR $\ln L$ | MG94 $\ln L$ | Global $\hat{\omega}$ | Sites (Purifying / Neutral) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `--code Vertebrate-mtDNA` | `Vertebrate-mtDNA` | `60` | `-15439.44085029495` | `-12195.860076484993` | `0.01702630032155179` | `487 / 23` |
| `--code "Universal+TGA=W,ATA=M,AGA=*,AGG=*"` | `Universal+TGA=W,ATA=M,AGA=*,AGG=*` | `60` | `-15439.44085029495` | `-12195.860076484993` | `0.01702630032155179` | `487 / 23` |
| `--code Universal --custom-code "TGA=W,ATA=M,AGA=*,AGG=*"` | `Universal+TGA=W,ATA=M,AGA=*,AGG=*` | `60` | `-15439.44085029495` | `-12195.860076484993` | `0.01702630032155179` | `487 / 23` |

**Python examples (`m4.local`):**

```text
Python GeneticCode('Universal+TAG=E') -> name='Universal+TAG=E', num_sense_codons=62
Python GeneticCode('4+UGU=C,UGC=W') -> name='Mold-Protozoan-mtDNA+TGT=C,TGC=W', num_sense_codons=62
Python GeneticCode('Universal+TCA=*') -> name='Universal+TCA=*', num_sense_codons=60
```

---

## 5. Branch-Heterogeneous 64-Codon CTMC Engine (`hyphy3 code-scan`)

### Mathematical Formulation

Standard `MG94` codon models drop stop codons and restrict instantaneous transitions to single-nucleotide changes ($d = 1$). To test lineage-specific genetic code reassignments directly without recoding sequences, **`code-scan`** operates on the full **64-codon state space** (`Codon64Alignment`, preserving `TAA=48`, `TAG=50`, `TGA=56` as concrete observed states):

1. **Reversible `1H+2H+3H` Generator (`Codon64RegimeEigen`):**
   For codons $u \neq v$ differing at positions $D(u,v)$ with $d = |D(u,v)| \in \{1, 2, 3\}$:
   $$m_{uv} = \left(\prod_{k \in D(u,v)} r_{u_k, v_k} \, f(k, v_k)\right) \cdot \begin{cases} 1 & d = 1 \\ \delta_{2h} & d = 2 \\ \psi_{3h} & d = 3 \end{cases}$$
   With Halpern–Bruno stop equilibrium weight $h_u = 1$ (sense) or $h_u = \epsilon_{\text{stop}}$ (default $10^{-3}$, stop), equilibrium is $\pi_u \propto h_u \tilde{\pi}_u$ (where $\tilde{\pi}_u$ is full 64-codon F3×4). Selection multipliers are $1$ (synonymous or stop→stop), $\omega$ (nonsynonymous sense↔sense), $\epsilon_{\text{stop}}$ (sense→stop), and $1$ (stop→sense).
2. **Code-Invariant Branch-Length Scale:**
   $$Q = \frac{1}{\mu_{\text{mut}}} M \odot S, \qquad \mu_{\text{mut}} = \frac{1}{3} \sum_{u=0}^{63} \sum_{v \neq u} \tilde{\pi}_u m_{uv}$$
   Because $\mu_{\text{mut}}$ depends strictly on nucleotide rates, F3×4 frequencies, and $(\delta_{2h}, \psi_{3h})$ — never on codon translation assignments — branch lengths share one physical scale across all candidate genetic codes. Detailed balance $|\pi_u Q_{uv} - \pi_v Q_{vu}|$ is enforced to machine precision (`< 1e-14`, observed `6.94e-18` on `COXI.nex`).
3. **4-Model Ladder (`M0 / M1 / M2 / M3`):**
   - `M0_Homogeneous_BaseCode`: Base code on all branches, shared $\omega$.
   - `M1_BranchOmega_BaseCode`: Base code on all branches, separate $(\omega_{\text{bg}}, \omega_{\text{fg}})$.
   - `M2_Global_AltCode`: Alternative code applied globally across the entire tree.
   - `M3_BranchHeterogeneous_AltCode`: Base code on background branches and alternative code(s) on foreground regime branches (supports semicolon-separated multi-regime `--branch-code "FG1:TAG=E;FG2:TGC=W"`).
   - Comparing **`M3` vs `M2`** immediately distinguishes a **tree-wide code difference** (`M2 >> M3`) from a **derived clade-specific reassignment** (`M3 >= M2 >> M1`).
4. **Automated 21-AA Screen, Breakage Null Controls & Two-Step Guardrail:**
   - Evaluates all 21 amino-acid assignments (`20` sense + `*`) per focal codon in parallel under both single-hit and multi-hit ($\delta_{2h} \ge 0.15, \psi_{3h} \ge 0.02$), returning $\Delta\ln L$ and Akaike weights $w_{\text{AIC}}$.
   - Breaks up to `--null-controls` (default `14`) abundant non-focal sense codons to `*` in the foreground to verify true gains exceed deliberate breakage controls.
   - Flags `two_step_or_contamination_warning = true` whenever conserved background columns (frequency $\ge 0.60$) imply $d_{\min} \ge 2$ nucleotide steps, negative mean BLOSUM62 vs background consensus, or a top-call flip between single-hit and multi-hit models.
5. **Exact 64-State Inside–Outside Ancestral Site Audits:**
   Computes marginal codon posteriors at foreground MRCA / origin-parent nodes so every reassignment call can be audited site by site.
6. **Clade-Root Tag Propagation:** When `--internal-nodes All` (default), `{FG}` on an internal clade root propagates automatically in pre-order to unlabeled descendant internal and leaf branches.

Schema: [`schemas/v3/code_scan.v3.schema.json`](../schemas/v3/code_scan.v3.schema.json). Both `hyphy3 code-scan --html <out.html>` and `hyphy3 report <out.json>` emit standalone HTML reports.

---

### Worked Example 5A — Diagnosing Tree-Wide vs Clade-Specific Code on Real `COXI.nex`

Testing whether `TGA=W` is restricted to hominoids (`H_sapiens` through `H_lar`, `13` foreground branches) relative to `Universal` base code across all `21` mammals (`26` background branches):

```bash
./build/hyphy3 code-scan \
  -a benchmarks/data/COXI.nex \
  --code Universal \
  --branch-code "H_sapiens,P_troglodytes,P_paniscus,G_gorilla,P_pygmaeus,P_pygmaeus_abelii,H_lar:TGA=W" \
  --null-controls 10 \
  -o doc_out/ex5a_coxi_codescan.json \
  --html doc_out/ex5a_coxi_codescan.html -q
```

**Observed Model Ladder (`m4.local`, `1.81 s`, `db_max_error = 6.94e-18`, `mu_mut_scale = 0.4691`):**

| Model | $\ln L$ | $k$ | $\text{AIC}_c$ | $\Delta\ln L$ vs `M1` |
| :--- | :---: | :---: | :---: | :---: |
| `M0_Homogeneous_BaseCode` | `-13243.909` | `51` | `26601.40` | `-1.941` |
| `M1_BranchOmega_BaseCode` | `-13241.967` | `52` | `26600.00` | `0.000` |
| **`M2_Global_AltCode`** | **`-12875.164`** | `53` | **`25868.88`** | **`+366.803`** |
| `M3_BranchHeterogeneous_AltCode` | `-13188.919` | `53` | `26496.39` | `+53.049` |

- **Interpretation:** Although `M3` beats `M1` decisively (`+53.049` nats, $p = 7.02 \times 10^{-25}$), **`M2` beats `M3` by `+313.755` nats** (`dll_m3_minus_m2 = -313.755`), proving `TGA=W` is a **tree-wide** reassignment shared by all 21 mammals rather than a hominoid-specific origin.
- **21-AA Focal Screen on `TGA`:** `W` ranks #1 (`+52.368` nats, $w_{\text{AIC}} = 1.000000$) over #2 `F/I/M/V` (`+4.389`). The guardrail also warns `'low BLOSUM62 (-6.47) vs BG *'` because `TGA` occurs `213` times in background mammals (where `Universal` mislabels it `*`, `bg_cons = *(0.920)`).
- **Sense-Codon Breakage Null Controls:** All 10 controls are strongly negative (ranging from `-173.16` for `TTC` to `-23.33` for `ATA`, the least penalized control since `ATA` is Met in mammalian mtDNA).
- **Ancestral Audit Sample (`Node5`, FG MRCA):** Site 25 reconstructs `TGA` with posterior `0.840` (`* → W` under alt code); Site 6 reconstructs `TGG` (`0.538`) / `TGA` (`0.462`), total `W` posterior `0.99999+`.

---

### Worked Example 5B — Derived Clade-Specific Stop-to-Sense Reassignment (`FG:TAG=E`)

Self-contained generator script (seed `291`, `12` taxa × `180` codons, `10` conserved Glu `GAA/GAG` columns reassigned to `TAG` exclusively in foreground clade `F1..F6`):

```python
import random

rng = random.Random(291)
sense_pool = [
    "ATG","GCT","GCC","GCA","GCG","GGT","GGC","GGA","GGG","TTT","TTC","TTA","TTG",
    "CTT","CTC","CTA","CTG","ATT","ATC","ATA","GTT","GTC","GTA","GTG","TCT","TCC",
    "TCA","TCG","CCT","CCC","CCA","CCG","ACT","ACC","ACA","ACG","TAT","TAC","CAT",
    "CAC","CAA","CAG","AAT","AAC","AAA","AAG","GAT","GAC","TGT","TGC","TGG","CGT",
    "CGC","CGA","CGG","AGT","AGC","AGA","AGG"
]
syn_map = {
    "GCT":"GCC","GCC":"GCA","GCA":"GCG","GCG":"GCT",
    "GGT":"GGC","GGC":"GGA","GGA":"GGG","GGG":"GGT",
    "TTT":"TTC","TTC":"TTT","ATT":"ATC","ATC":"ATT",
    "GTT":"GTC","GTC":"GTA","GTA":"GTG","GTG":"GTT",
    "TCT":"TCC","TCC":"TCA","TCA":"TCG","TCG":"TCT",
    "CCT":"CCC","CCC":"CCA","CCA":"CCG","CCG":"CCT",
    "ACT":"ACC","ACC":"ACA","ACA":"ACG","ACG":"ACT",
    "TAT":"TAC","TAC":"TAT","CAT":"CAC","CAC":"CAT",
    "CAA":"CAG","CAG":"CAA","AAT":"AAC","AAC":"AAT",
    "AAA":"AAG","AAG":"AAA","GAT":"GAC","GAC":"GAT",
    "TGT":"TGC","TGC":"TGT","CGT":"CGC","CGC":"CGA",
}
fg_taxa = ["F1","F2","F3","F4","F5","F6"]
bg_taxa = ["B1","B2","B3","B4","B5","B6"]
seqs = {t: [] for t in fg_taxa + bg_taxa}
for site in range(180):
    if site < 10:
        bg_cod = "GAA" if site % 2 == 0 else "GAG"
        for t in fg_taxa: seqs[t].append("TAG")
        for t in bg_taxa: seqs[t].append(bg_cod)
    else:
        anc = sense_pool[(site * 11 + rng.randint(0, 3)) % len(sense_pool)]
        for t in fg_taxa + bg_taxa:
            cod = anc
            if rng.random() < 0.14 and anc in syn_map:
                cod = syn_map[anc]
            seqs[t].append(cod)

nwk = ("((((F1:0.06,F2:0.06):0.05,(F3:0.06,F4:0.06):0.05):0.05,(F5:0.08,F6:0.08):0.06){FG}:0.08,"
       "(((B1:0.08,B2:0.08):0.06,(B3:0.08,B4:0.08):0.06):0.06,(B5:0.10,B6:0.10):0.06):0.08);")
with open("doc_out/ex5b_tag_e.fa", "w") as f:
    for t in fg_taxa + bg_taxa:
        f.write(f">{t}\n{''.join(seqs[t])}\n")
with open("doc_out/ex5b_tag_e.nwk", "w") as f:
    f.write(nwk + "\n")
```

Run `code-scan`, standalone `report`, downstream `fel --code "Universal+TAG=E"`, and the Python API:

```bash
./build/hyphy3 code-scan -a doc_out/ex5b_tag_e.fa -t doc_out/ex5b_tag_e.nwk \
  --branch-code "FG:TAG=E" --null-controls 10 \
  -o doc_out/ex5b_tag_e.json --html doc_out/ex5b_tag_e.html -q

./build/hyphy3 report doc_out/ex5b_tag_e.json --html doc_out/ex5b_tag_e_report.html

./build/hyphy3 fel --alignment doc_out/ex5b_tag_e.fa --tree doc_out/ex5b_tag_e.nwk \
  --code "Universal+TAG=E" --output doc_out/ex5b_fel.json --no-progress
```

**Observed Results (`m4.local`, `0.149 s`, `11` FG / `11` BG branches, `134` unique patterns):**

| Model | $\ln L$ | $k$ | $\text{AIC}_c$ | $\Delta\ln L$ vs `M1` |
| :--- | :---: | :---: | :---: | :---: |
| `M0_Homogeneous_BaseCode` | `-1613.382` | `34` | `3311.18` | `0.000` |
| `M1_BranchOmega_BaseCode` | `-1613.382` | `35` | `3314.26` | `0.000` |
| `M2_Global_AltCode` | `-1538.020` | `36` | `3166.67` | `+75.363` |
| `M3_BranchHeterogeneous_AltCode` | `-1542.567` | `36` | `3175.76` | **`+70.815`** |

- **`M3` vs `M1`:** $\Delta\ln L = +70.815$, $p = 1.17 \times 10^{-32}$ (note: because this toy alignment has `0` background `TAG` codons, `M2` also gains slightly from removing the tiny sense→`TAG` background equilibrium penalty; in contrast to Example 5A where `213` background `TGA` codons crushed `M3` by `-313.755` nats!).
- **21-AA Screen (`TAG`):** **`E` ranks #1** (`+70.292` nats, $w_{\text{AIC}} = 1.000000$, #2 `F/I/M/V` at `+15.583`). `consensus_bg_aa = 'E'` (`1.000`), `min_hamming_to_bg_consensus = 1`, `mean_blosum62_vs_bg = +5.0`, `binomial_p_value = 8.67e-79`, `best_aa_multihit = 'E'`, `two_step_or_contamination_warning = false`.
- **Null Controls:** Best (least negative) deliberate breakage control is `CTG (L)` at **`-2.71`** nats (range `-23.24` to `-2.71`); `exceeds_all_null_controls = true`.
- **64-State Inside–Outside `site_audits` (FG MRCA `Node2`):** Site 1 reconstructs `TAG` (`* → E`, posterior **`0.999944`**); Site 2 reconstructs `TAG` (`* → E`, posterior **`0.999953`**); Site 3 reconstructs `TAG` (`* → E`, posterior **`0.999944`**).
- **Downstream `FEL --code "Universal+TAG=E"`:** Treats all 10 `TAG` columns as sense Glu (`GAA/GAG ↔ TAG` synonymous): sites 1–4 report $\hat{\beta} = 0.0$ and $\hat{\alpha} \in \{0.754, 2.995\}$.
- **Python API parity (`hyphy3.run_code_scan`):** `best_aa=E w_AIC=1.000000 dLL_M3_M1=70.815 exceeds_null=True`.

```python
import hyphy3

tr = hyphy3.Tree.from_newick_file("doc_out/ex5b_tag_e.nwk", True)
cs = hyphy3.CodeScanSettings()
cs.base_code = "Universal"
cs.branch_code_spec = "FG:TAG=E"
cs.null_controls = 10
cs.quiet = True

res = hyphy3.run_code_scan("doc_out/ex5b_tag_e.fa", tr, cs)
tag = next(f for f in res.focal_codons if f.codon == "TAG")
print(tag.best_aa, tag.best_akaike_weight, res.dll_m3_minus_m1, res.exceeds_all_null_controls)
```

---

### Worked Example 5C — Two-Step / Strain-Heterogeneity Guardrail (`TAG ↔ GCN` Alanine)

When a focal codon sits **2 nucleotide substitutions** away from the conserved background amino acid (as in 2-step `TAG ↔ GCN` Ala shifts or strain-heterogeneity artifacts), a standard 1-step `MG94` codon scan cannot directly jump between `TAG` and `GCN` and mis-ranks 1-step neighbors (`S`/`E`).

```python
import random

rng = random.Random(11)
sense_pool = [
    "ATG","GGT","GGC","GGA","GGG","TTT","TTC","TTA","TTG","CTT","CTC","CTA","CTG",
    "ATT","ATC","ATA","GTT","GTC","GTA","GTG","TCT","TCC","TCA","TCG","CCT","CCC",
    "CCA","CCG","ACT","ACC","ACA","ACG","TAT","TAC","CAT","CAC","CAA","CAG","AAT",
    "AAC","AAA","AAG","GAT","GAC","GAA","GAG","TGT","TGC","TGG","CGT","CGC","CGA",
    "CGG","AGT","AGC","AGA","AGG"
]
ala_codons = ["GCA","GCC","GCG","GCT"]
fg_taxa = ["F1","F2","F3","F4","F5","F6"]
bg_taxa = ["B1","B2","B3","B4","B5","B6"]
seqs = {t: [] for t in fg_taxa + bg_taxa}
for site in range(90):
    if site < 10:
        for t in fg_taxa: seqs[t].append("TAG")
        for t in bg_taxa: seqs[t].append(ala_codons[site % 4])
    else:
        anc = sense_pool[(site * 5 + rng.randint(0, 2)) % len(sense_pool)]
        for t in fg_taxa + bg_taxa:
            seqs[t].append(anc)
with open("doc_out/ex5c_tag_ala.fa", "w") as f:
    for t in fg_taxa + bg_taxa:
        f.write(f">{t}\n{''.join(seqs[t])}\n")
```

Run in **screen-only** mode (`--branches FG --scan stops`, no `--branch-code` hypothesis required):

```bash
./build/hyphy3 code-scan -a doc_out/ex5c_tag_ala.fa -t doc_out/ex5b_tag_e.nwk \
  --branches FG --scan stops --null-controls 4 -o doc_out/ex5c_tag_ala.json -q
```

**Observed Output (`m4.local`):**

| Model Class | #1 | #2 | #3 | #4 | #5 |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **1-step (`MG94`)** | **`S`** (`+62.186`, $w_{\text{AIC}} = 0.999$) | `E` (`+55.297`, $0.001$) | `Y` (`+31.485`) | `W` (`+6.103`) | `K` (`+3.228`) |
| **Multi-hit ($\delta_{2h}=0.15, \psi_{3h}=0.02$)** | **`A`** (`+64.756`) | `S` (`+54.205`) | `E` (`+50.303`) | `Y` (`+36.848`) | `D` (`+36.103`) |

Guardrail fields emitted in `doc_out/ex5c_tag_ala.json`:

```json
{
  "codon": "TAG",
  "base_aa": "*",
  "best_aa": "S",
  "best_aa_multihit": "A",
  "consensus_bg_aa": "A",
  "consensus_bg_frac": 1.0,
  "min_hamming_to_bg_consensus": 2,
  "mean_blosum62_vs_bg": 1.0,
  "binomial_p_value": 1.0,
  "two_step_or_contamination_warning": true,
  "warning_reason": "d_min=2 to BG consensus A; multi-hit shifts top call S->A"
}
```

The guardrail catches the 1-step blind spot immediately, reports the conserved Alanine background (`d_min = 2`), and flips the #1 call from `S` to **`A`** by `+10.551` nats under multi-hit.

---

## 6. Coupled Epistatic Codon Landscapes & Epistatic ASR (`hyphy3 hyphaeon-gen`)

### What Changed and Why

`hyphy3 hyphaeon-gen` runs the full-sequence coupled epistatic codon landscape engine (`v4 Sparse-J`) directly in C++20/OpenMP using precomputed `hyphy3_landscape_v1` JSON bundles (WASM-safe, zero PyTorch required) or live checkpoints:
- Fits the **6-rung evolutionary ladder** (plus optional non-neural **Rung 2c EB-Dirichlet** baseline via `--include-eb-baseline`).
- Evaluates **Rung 4** pairwise couplings via distance-stratified Hobolth–Stone path-integral bridges.
- Scores single and multi-mutant variants (`--mutations`) including epistatic double-mutant coupling $\Delta\Delta E$.
- Runs **Coupled Epistatic Ancestral State Reconstruction** (`--asr` JSON + `--asr-fasta` MAP nucleotide FASTA), reporting Rung 3 vs Rung 4 ICM codon differences, epistatic clash sites, and branch mutation-order posteriors.

### Worked Example 6 — Mammalian `TPK1` (`64` Taxa × `243` Codons)

```bash
./build/hyphy3 hyphaeon-gen \
  -a tests/data/hyphaeon_gen/tpk1/tpk1_64mammals.fasta \
  -t tests/data/hyphaeon_gen/tpk1/tpk1_64mammals.nwk \
  --landscape tests/data/hyphaeon_gen/tpk1/tpk1_landscape.hyphy3.json \
  --include-eb-baseline \
  --mutations T196A,L204A,T196A:L204A,V119I,A137T,V119I:A137T \
  --asr doc_out/ex6_tpk1.asr.json --asr-fasta doc_out/ex6_tpk1.anc.fa \
  -o doc_out/ex6_tpk1.json -q
```

**Observed 6-Rung Ladder (`m4.local`, `15,530` non-gap sense codons, `db_61L_max_error = 2.27e-13`, `807` active undirected edges, `6.642` partners/site):**

| Rung | Description | Total $\ln L$ | $k$ | AIC | BIC | Key Fit Parameters |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **`Rung0_MG94_CF3x4_MultiHit`** | Global MG94 + multi-hit | `-14576.9927` | `2` | `29157.985` | `29173.287` | $\hat{\omega}_0 = 0.16789, c = 2.29337$ |
| **`Rung1_Sitewise_FEL`** | Per-site FEL (approx grid) | `-13110.8570` | `487` | `27195.714` | `30921.522` | `3` div / `175` pur ($p \le 0.10$) |
| **`Rung2a_Dispersed_K4_ESM2`** | Dispersed $K=4$ ESM-2 | `-13013.2372` | `3` | `26032.474` | `26055.426` | $\hat{\beta}_0 = 0.70477, \hat{\omega}_{2a} = 1.16033$ |
| **`Rung2b_Sitewise_ExcessFEL`** | Sitewise excess FEL | `-12188.7532` | `488` | `25353.506` | `29086.965` | `42` div / `31` pur ($p \le 0.10$) |
| **`Rung2c_EB_Dirichlet`** | Non-neural EB-Dirichlet | `-13103.9322` | `1` | `26209.864` | `26217.515` | $\alpha_{\text{eb}} = 14.51, \tau_{\text{eb}} = 0.01832$ |
| **`Rung3_HyphAeon_Site`** | Sitewise neural field | `-12374.2874` | `1` | **`24750.575`** | **`24758.225`** | $c = 2.02978$, `57` sites $\omega_e > 1.05$ |
| **`Rung4_HyphAeon_SparseJ`** | Coupled Hobolth–Stone (`64` bridges × `16` pairs) | `-12228.0942` *(composite)* | — | — | — | $\Delta_{\text{total}} = +146.1932 \pm 0.5778$ nats; `pure_dynamic` $= +164.6599$ nats; `mean_ESS = 35.43` (`min = 13.41`); `max_omitted_poisson_mass = 4.00e-15` |

**Scored Variants (`doc_out/ex6_tpk1.json`):**

| Mutation | $\Delta E_{\text{Rung3}}$ | $\Delta E_{\text{Rung4}}$ | Epistatic $\Delta\Delta E_{\text{Rung4}}$ |
| :--- | :---: | :---: | :---: |
| `T196A` | `-6.00915` | `-5.79608` | `0.0` |
| `L204A` | `-7.10543` | `-6.49870` | `0.0` |
| `T196A:L204A` | `-13.11457` | `-12.10160` | **`+0.19317`** |
| `V119I` | `-1.51824` | `-2.47355` | `0.0` |
| `A137T` | `-5.53031` | `-5.92972` | `0.0` |
| `V119I:A137T` | `-7.04855` | `-7.72271` | **`+0.68056`** |

**Epistatic Pairs (Top 3 by $J_{\text{Frobenius}}$):**
1. `(196 T, 204 L)`: $J_{\text{Frobenius}} = 2.28937$, `phylo_coevo_z = 3.649`, top favorable `AF(+0.62);AI(+0.58);AV(+0.51)`.
2. `(119 V, 137 A)`: $J_{\text{Frobenius}} = 1.50063$, `phylo_coevo_z = 4.860`, top favorable `IT(+0.54);IV(+0.51);AT(+0.47)`.
3. `(242 K, 243 S)`: $J_{\text{Frobenius}} = 0.96179$, `5` same-branch co-mutations (`9` same/parent-child), top clash `AN(-0.29);VN(-0.25)`.

**Coupled Epistatic ASR (`doc_out/ex6_tpk1.asr.json`, `63` internal nodes, `1.5842 s`):**
- `max_r3_codon_norm_err = 7.77e-16`, `n_total_icm_codon_diffs = 27`
- `1` epistatic clash site: `Node50`, codons `(57, 85)`, Rung 3 marginal `DI` vs coupled alternative `EV` (`delta_surrogate_nats = 0.34026`).
- `815` branch mutation-order rows (`128` bridges/row); strongest ordering signals:
  - `HLeleMaxInd3A`: `Y82F` before `T84R` = **`0.81643`** (`ESS = 100.01`, $\Delta E_{\text{int}} = +1.77654$)
  - `HLeriEur3`: `E106Q` before `R147E` = **`0.79176`** (`ESS = 102.29`, $\Delta E_{\text{int}} = +1.56198$)
  - `HLeleMaxInd3A`: `K111R` before `D116S` = **`0.76682`** (`ESS = 100.01`, $\Delta E_{\text{int}} = +1.40140$)

**Stage Timings (`stage_timings_sec`):** landscape load `0.0130 s`, Rungs 0–2 `27.1481 s`, Rung 3 MLE `2.4935 s`, Rung 4 Hobolth–Stone `2.7761 s`, Epistatic ASR `1.5842 s` (`34.0149 s` total).

---

## 7. Domain-Partitioned `RELAX` (`--domains`), `_{FG}` Header Normalization & `-b` Alias (Waves 4A & 4E)

### What Changed and Why

Gene-wide `RELAX` assumes a single $K$ across the entire coding sequence, masking opposing selective shifts between domains (e.g., relaxed N-terminal disorder vs. intensified C-terminal catalytic core). Wave 4A introduces the nested domain ladder $H_0$ ($K_d = 1$) $\subset H_1$ (shared $K$) $\subset H_2$ (per-domain $K_d$), Holm–Bonferroni correction, `Cov(T/R)` truncation flags, and the $H_2$ vs. $H_1$ heterogeneity LRT. Wave 4E also strips trailing `_{FG}` / `_{BG}` / `{TAG}` FASTA headers automatically (reconciling them onto untagged Newick leaves), stabilizes the $K = 50$ boundary ridge, and adds `-b` as a short alias for `--branches`.

### Worked Example 7A — `Fig4E.nex` (`--domains "Domain1:1-143,Domain2:144-286" --fast`)

```bash
./build/hyphy3 relax \
  --alignment tests/data/Fig4E.nex \
  --domains "Domain1:1-143,Domain2:144-286" \
  --fast --threads 8 \
  --output doc_out/ex7a_fig4e_domains.json \
  --no-progress
```

**Observed Output (`m4.local`, `67.45 s`):**

```text
Global RELAX: K = 0.0000 | LRT = 124.15 | p = 7.8139e-29
RELAX Alt ln L = -4983.20 (AICc: 10193.52) | Null ln L = -5045.27 (AICc: 10313.77)

  Domain-Partitioned RELAX (omega_mode=independent):

┌─────────┬─────────┬─────┬───────┬───────┬──────────┬──────────┬──────────┬─────────┐
│ Domain  │ Codons  │  N  │  K_d  │  LRT  │  p-val   │  Holm p  │ Cov(T/R) │  Call   │
├─────────┼─────────┼─────┼───────┼───────┼──────────┼──────────┼──────────┼─────────┤
│ Domain1 │ 1-143   │ 143 │ 0.258 │ 40.94 │ 1.57e-10 │ 1.57e-10 │     0.76 │ Relaxed │
│ Domain2 │ 144-286 │ 143 │ 0.041 │ 85.26 │ 2.61e-20 │ 5.23e-20 │     0.90 │ Relaxed │
└─────────┴─────────┴─────┴───────┴───────┴──────────┴──────────┴──────────┴─────────┘
  Heterogeneity LRT (H2 vs H1, df=1): 2.16  |  p = 1.419e-01  [Shared K adequate]
Warning: 3 Test taxon(s) have <50% sense-codon coverage (min=35%), e.g. 'EU912370_HIPPOSIDEROS_POMONA_OPN1SW_PSEUDOGENE'. Truncated ORFs can induce spurious relaxation (consider --min-taxon-coverage 0.5).
```

<details>
<summary>Self-contained stdlib Python fixture generator for Examples 7B–10B (exact Gillespie CTMC)</summary>

```bash
mkdir -p doc_out
python3 - << 'PY'
import math, random, os

NUCS = "ACGT"
STD = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L","CTT":"L","CTC":"L","CTA":"L","CTG":"L",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M","GTT":"V","GTC":"V","GTA":"V","GTG":"V",
    "TCT":"S","TCC":"S","TCA":"S","TCG":"S","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "ACT":"T","ACC":"T","ACA":"T","ACG":"T","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K","GAT":"D","GAC":"D","GAA":"E","GAG":"E",
    "TGT":"C","TGC":"C","TGA":"*","TGG":"W","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "AGT":"S","AGC":"S","AGA":"R","AGG":"R","GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}
PERITRICH = dict(STD, TAA="E", TAG="E")
TAG_E = dict(STD, TAG="E")

def single_muts(cod, tbl, omega, kappa=2.0):
    out = []
    aa0 = tbl[cod]
    for pos in range(3):
        b0 = cod[pos]
        for b1 in NUCS:
            if b1 == b0:
                continue
            nc = cod[:pos] + b1 + cod[pos+1:]
            aa1 = tbl[nc]
            if aa1 == "*":
                continue
            is_ti = {b0, b1} in ({"A","G"}, {"C","T"})
            r = (kappa if is_ti else 0.5) * (1.0 if aa1 == aa0 else omega)
            out.append((nc, r))
    return out

def evolve_codon(cod, t_len, tbl, omega, rng, kappa=2.0):
    t = 0.0
    # Match ~3 * (1/6) -> calibrate roughly so 1 unit t ~ 1 sub/codon under omega~0.3
    while True:
        ms = single_muts(cod, tbl, omega, kappa)
        tot = sum(r for _, r in ms)
        if tot <= 1e-12:
            return cod
        dt = -math.log(max(1e-15, rng.random())) / tot
        if t + dt > t_len:
            return cod
        t += dt
        u = rng.random() * tot
        acc = 0.0
        for nc, r in ms:
            acc += r
            if acc >= u:
                cod = nc
                break

def evolve_tree_codons(edges, leaves, root, n_codons, tbl, omega_fn, rng, root_pool=None, scale_fn=None):
    # edges: list of (parent, child, blen, is_fg)
    # omega_fn(site, is_fg) -> omega
    # scale_fn(site, is_fg) -> mult on blen
    sense = root_pool if root_pool is not None else [c for c, a in tbl.items() if a != "*"]
    seqs = {lf: [] for lf in leaves}
    for s in range(n_codons):
        state = {root: rng.choice(sense)}
        for p, ch, bl, is_fg in edges:
            om = omega_fn(s, is_fg)
            sc = scale_fn(s, is_fg) if scale_fn else 1.0
            state[ch] = evolve_codon(state[p], bl * sc, tbl, om, rng)
        for lf in leaves:
            seqs[lf].append(state[lf])
    return {lf: "".join(cs) for lf, cs in seqs.items()}

def write_fa(path, seqs, header_fn=None):
    with open(path, "w") as f:
        for k, v in seqs.items():
            h = header_fn(k) if header_fn else k
            f.write(f">{h}\n{v}\n")

# --- 7B: 2-domain decoupled RELAX with _{FG} FASTA headers + untagged Newick ---
edges_7b = [
    ("R","L1",0.18,False), ("R","L2",0.18,False),
    ("L1","FG1",0.24,True), ("L1","FG2",0.24,True),
    ("FG1","F1",0.32,True), ("FG1","F2",0.32,True),
    ("FG2","F3",0.32,True), ("FG2","F4",0.32,True),
    ("L2","BG1",0.22,False), ("L2","BG2",0.22,False),
    ("BG1","B1",0.32,False), ("BG1","B2",0.32,False),
    ("BG2","B3",0.32,False), ("BG2","B4",0.32,False),
    ("R","BG3",0.22,False), ("BG3","B5",0.34,False), ("BG3","B6",0.34,False),
]
leaves_7b = ["F1","F2","F3","F4","B1","B2","B3","B4","B5","B6"]
nwk_7b = "(((F1:0.32,F2:0.32):0.24,(F3:0.32,F4:0.32):0.24):0.18,((B1:0.32,B2:0.32):0.22,(B3:0.32,B4:0.32):0.22):0.18,(B5:0.34,B6:0.34):0.22);"
with open("doc_out/ex7b_untagged.nwk", "w") as f:
    f.write(nwk_7b + "\n")
rng = random.Random(7001)
w_r1 = [0.05, 0.20, 0.90]; wt1 = [0.45, 0.45, 0.10]
w_r2 = [0.08, 0.40, 2.20]; wt2 = [0.40, 0.40, 0.20]
cls1 = [rng.choices(range(3), weights=wt1)[0] for _ in range(70)]
cls2 = [rng.choices(range(3), weights=wt2)[0] for _ in range(70)]
s7_1 = evolve_tree_codons(edges_7b, leaves_7b, "R", 70, STD,
    lambda s, fg: (w_r1[cls1[s]] ** 0.15) if fg else w_r1[cls1[s]], rng)
s7_2 = evolve_tree_codons(edges_7b, leaves_7b, "R", 70, STD,
    lambda s, fg: (w_r2[cls2[s]] ** 3.00) if fg else w_r2[cls2[s]], rng)
seqs_7b = {lf: s7_1[lf] + s7_2[lf] for lf in leaves_7b}
write_fa("doc_out/ex7b_decoupled.fa", seqs_7b, lambda k: f"{k}_{{FG}}" if k.startswith("F") else k)

# --- 8A & 8B: code-scan auto-M3 (TAG=E) + terminal boundary (TGA=W with +2 ATG) ---
edges_8 = [
    ("R","FG0",0.10,True), ("FG0","FG1",0.12,True), ("FG0","FG2",0.12,True),
    ("FG1","F1",0.14,True), ("FG1","F2",0.14,True),
    ("FG2","F3",0.14,True), ("FG2","F4",0.14,True),
    ("R","BG0",0.10,False), ("BG0","BG1",0.12,False), ("BG0","BG2",0.12,False),
    ("BG1","B1",0.14,False), ("BG1","B2",0.14,False),
    ("BG2","B3",0.14,False), ("BG2","B4",0.14,False),
]
leaves_8 = ["F1","F2","F3","F4","B1","B2","B3","B4"]
nwk_8 = "(((F1{FG}:0.14,F2{FG}:0.14){FG}:0.12,(F3{FG}:0.14,F4{FG}:0.14){FG}:0.12){FG}:0.10,((B1:0.14,B2:0.14):0.12,(B3:0.14,B4:0.14):0.12):0.10);"
with open("doc_out/ex8.nwk", "w") as f:
    f.write(nwk_8 + "\n")
rng = random.Random(8001)
s8_core = evolve_tree_codons(edges_8, leaves_8, "R", 60, STD, lambda s, fg: 0.25, rng)
# 8A: Inject 6 conserved TAG codons in FG paired with GAG/GAA (Glu) in BG for auto-M3 TAG=E
s8a = {}
glu_sites = [4, 12, 20, 28, 36, 44]
for lf in leaves_8:
    arr = [s8_core[lf][3*i:3*i+3] for i in range(60)]
    for idx, pos in enumerate(glu_sites):
        arr[pos] = "TAG" if lf.startswith("F") else ("GAG" if idx % 2 == 0 else "GAA")
    s8a[lf] = "".join(arr)
write_fa("doc_out/ex8a_autocode.fa", s8a)
# 8B: Col 61 TGA overlapping +2 ATG in FG, canonical TAA + 4 gap codons in BG
s8b = {lf: s8_core[lf] + ("TGATGAGCGTTTAGA" if lf.startswith("F") else "TAA------------") for lf in leaves_8}
write_fa("doc_out/ex8b_terminal.fa", s8b)

# --- 9A: WALRUS Stage-0 Peritrich-Nuclear (TAA/TAG=E) ---
edges_9a = [
    ("R","L1",0.14,False), ("L1","P12",0.18,False), ("L1","P34",0.18,False),
    ("P12","P1",0.25,False), ("P12","P2",0.25,False),
    ("P34","P3",0.25,False), ("P34","P4",0.25,False),
    ("R","L2",0.14,False), ("L2","P56",0.18,False), ("L2","P78",0.18,False),
    ("P56","P5",0.25,False), ("P56","P6",0.25,False),
    ("P78","P7",0.25,False), ("P78","P8",0.25,False),
]
leaves_9a = ["P1","P2","P3","P4","P5","P6","P7","P8"]
nwk_9a = "(((P1:0.25,P2:0.25):0.18,(P3:0.25,P4:0.25):0.18):0.14,((P5:0.25,P6:0.25):0.18,(P7:0.25,P8:0.25):0.18):0.14);"
with open("doc_out/ex9a_peritrich.nwk", "w") as f:
    f.write(nwk_9a + "\n")
rng = random.Random(9001)
s9_glu = evolve_tree_codons(edges_9a, leaves_9a, "R", 24, PERITRICH, lambda s, fg: 0.15, rng,
                            root_pool=["TAA","TAG","GAA","GAG"])
s9_rest = evolve_tree_codons(edges_9a, leaves_9a, "R", 66, PERITRICH, lambda s, fg: 0.15, rng)
write_fa("doc_out/ex9a_peritrich.fa", {lf: s9_glu[lf] + s9_rest[lf] for lf in leaves_9a})

# --- 9B: Short 12-codon diverged uORF ---
edges_9b = [
    ("R","U12",0.10,False), ("U12","U1",0.16,False), ("U12","U2",0.16,False),
    ("R","U36",0.08,False), ("U36","U34",0.10,False), ("U36","U56",0.10,False),
    ("U34","U3",0.16,False), ("U34","U4",0.16,False),
    ("U56","U5",0.16,False), ("U56","U6",0.16,False),
]
leaves_9b = ["U1","U2","U3","U4","U5","U6"]
rng = random.Random(9002)
s9b = evolve_tree_codons(edges_9b, leaves_9b, "R", 12, STD, lambda s, fg: 0.35, rng)
write_fa("doc_out/ex9b_uorf.fa", s9b)

# --- 10A: FEL invariant-island cross-annotation (90 codons, cols 26-41 GCT) ---
edges_10 = [
    ("R","L1",0.30,False), ("L1","A12",0.35,False), ("L1","A34",0.35,False),
    ("A12","A1",0.45,False), ("A12","A2",0.45,False),
    ("A34","A3",0.45,False), ("A34","A4",0.45,False),
    ("R","L2",0.25,False), ("L2","B0",0.30,False), ("L2","C0",0.35,False),
    ("B0","B12",0.35,False), ("B0","B34",0.35,False),
    ("B12","B1",0.45,False), ("B12","B2",0.45,False),
    ("B34","B3",0.45,False), ("B34","B4",0.45,False),
    ("C0","C1",0.50,False), ("C0","C2",0.50,False),
]
leaves_10 = ["A1","A2","A3","A4","B1","B2","B3","B4","C1","C2"]
nwk_10 = "(((A1:0.45,A2:0.45):0.35,(A3:0.45,A4:0.45):0.35):0.30,(((B1:0.45,B2:0.45):0.35,(B3:0.45,B4:0.45):0.35):0.30,(C1:0.50,C2:0.50):0.35):0.25);"
with open("doc_out/ex10.nwk", "w") as f:
    f.write(nwk_10 + "\n")
rng = random.Random(10001)
s10a_raw = evolve_tree_codons(edges_10, leaves_10, "R", 90, STD, lambda s, fg: 0.20, rng)
s10a = {lf: s10a_raw[lf][:25*3] + ("GCT" * 16) + s10a_raw[lf][41*3:] for lf in leaves_10}
write_fa("doc_out/ex10a_fel_island.fa", s10a)

# --- 10B: Dual-Frame (+1 Gillespie) vs Cis-RNA (rho=0.08) ---
def gillespie_dual(start_nt, blen, omega0, omega_p1, eps0, eps_p1, rng):
    seq = list(start_nt)
    L = len(seq)
    t = 0.0
    base_rate = 1.0 / 3.0
    while True:
        muts = []
        tot = 0.0
        for pos in range(L):
            cur = seq[pos]
            f0_s = (pos // 3) * 3
            c0_old = "".join(seq[f0_s:f0_s+3])
            has_p1 = (pos >= 1 and ((pos - 1) // 3) * 3 + 3 < L)
            if has_p1:
                p1_s = 1 + ((pos - 1) // 3) * 3
                c1_old = "".join(seq[p1_s:p1_s+3])
            for nb in NUCS:
                if nb == cur:
                    continue
                seq[pos] = nb
                c0_new = "".join(seq[f0_s:f0_s+3])
                r = base_rate
                a0o, a0n = STD[c0_old], STD[c0_new]
                if a0o != "*" and a0n == "*":
                    r *= eps0
                elif a0o != "*" and a0n != "*" and a0o != a0n:
                    r *= omega0
                if has_p1:
                    c1_new = "".join(seq[p1_s:p1_s+3])
                    a1o, a1n = STD[c1_old], STD[c1_new]
                    if a1o != "*" and a1n == "*":
                        r *= eps_p1
                    elif a1o != "*" and a1n != "*" and a1o != a1n:
                        r *= omega_p1
                muts.append((pos, nb, r))
                tot += r
            seq[pos] = cur
        if tot <= 1e-12:
            break
        dt = -math.log(max(1e-15, rng.random())) / tot
        if t + dt > blen:
            break
        t += dt
        u = rng.random() * tot
        acc = 0.0
        for pos, nb, r in muts:
            acc += r
            if acc >= u:
                seq[pos] = nb
                break
    return "".join(seq)

edges_10b = [
    ("R","L1",0.22,False), ("L1","D12",0.28,False), ("L1","D34",0.28,False),
    ("D12","D1",0.35,False), ("D12","D2",0.35,False),
    ("D34","D3",0.35,False), ("D34","D4",0.35,False),
    ("R","L2",0.20,False), ("L2","D58",0.22,False), ("L2","D90",0.28,False),
    ("D58","D56",0.28,False), ("D58","D78",0.28,False),
    ("D56","D5",0.35,False), ("D56","D6",0.35,False),
    ("D78","D7",0.35,False), ("D78","D8",0.35,False),
    ("D90","D9",0.38,False), ("D90","D10",0.38,False),
]
leaves_10b = [f"D{i}" for i in range(1, 11)]
nwk_10b = "(((D1:0.35,D2:0.35):0.28,(D3:0.35,D4:0.35):0.28):0.22,(((D5:0.35,D6:0.35):0.28,(D7:0.35,D8:0.35):0.28):0.22,(D9:0.38,D10:0.38):0.28):0.20);"
with open("doc_out/ex10b.nwk", "w") as f:
    f.write(nwk_10b + "\n")

rng = random.Random(10002)
bg_dual = evolve_tree_codons(edges_10b, leaves_10b, "R", 75, STD, lambda s, fg: 0.30, rng)
safe_codons = ["GCT","GCC","GGT","GGC","ACC","TCC","CCT","CCC","CAG","GAG"]
root_seg = "".join(rng.choice(safe_codons) for _ in range(36))
node_seg = {"R": root_seg}
for p, ch, bl, _ in edges_10b:
    node_seg[ch] = gillespie_dual(node_seg[p], bl * 1.4, 0.35, 0.06, 1e-4, 1e-4, rng)
write_fa("doc_out/ex10b_dual.fa", {lf: bg_dual[lf][:19*3] + node_seg[lf] + bg_dual[lf][55*3:] for lf in leaves_10b})

rng = random.Random(10003)
bg_rna = evolve_tree_codons(edges_10b, leaves_10b, "R", 75, STD, lambda s, fg: 0.30, rng)
rna_seg = evolve_tree_codons(edges_10b, leaves_10b, "R", 36, STD, lambda s, fg: 0.30, rng,
                             root_pool=["TTA","CTA","ATA","GTA","AAA","GAA"],
                             scale_fn=lambda s, fg: 0.08)
write_fa("doc_out/ex10b_rna.fa", {lf: bg_rna[lf][:19*3] + rna_seg[lf] + bg_rna[lf][55*3:] for lf in leaves_10b})
print("FIXTURES_OK")
PY
```

</details>

### Worked Example 7B — Decoupled Domains with `_{FG}` FASTA Headers, Untagged Newick & `-b FG`

A deterministic 10-taxon, 140-codon alignment (`N_term` `1-70` evolved at $K=0.15$; `C_term` `71-140` evolved at $K=3.00$; seed `7001`) with `>F1_{FG}`..`>F4_{FG}` headers and an **untagged** tree (`doc_out/ex7b_untagged.nwk`):

```bash
./build/hyphy3 relax \
  --alignment doc_out/ex7b_decoupled.fa \
  --tree doc_out/ex7b_untagged.nwk \
  -b FG \
  --domains "N_term:1-70,C_term:71-140" \
  --fast --threads 8 \
  --output doc_out/ex7b_decoupled.json \
  --no-progress
```

**Observed Output (`m4.local`, `56.15 s`):**

```text
Test Branches      : 4 branches  |  Reference Branches : 13 branches
Global RELAX       : K = 1.4509  |  LRT = 1.57  |  p = 2.0984e-01  (No significant evidence)

  Domain-Partitioned RELAX (omega_mode=shared):

┌────────┬────────┬────┬───────┬────────┬──────────┬──────────┬──────────┬─────────────┐
│ Domain │ Codons │ N  │  K_d  │  LRT   │  p-val   │  Holm p  │ Cov(T/R) │    Call     │
├────────┼────────┼────┼───────┼────────┼──────────┼──────────┼──────────┼─────────────┤
│ N_term │ 1-70   │ 70 │ 1.059 │   3.89 │ 4.86e-02 │ 4.86e-02 │     1.00 │ Intensified │
│ C_term │ 71-140 │ 70 │ 6.047 │ 444.24 │ 1.29e-98 │ 2.58e-98 │     1.00 │ Intensified │
└────────┴────────┴────┴───────┴────────┴──────────┴──────────┴──────────┴─────────────┘
  Heterogeneity LRT (H2 vs H1, df=1): 97.27  |  p = 6.045e-23  [DOMAINS DECOUPLED]
```

Global `RELAX` missed the signal (`p = 0.2098`), whereas the domain ladder recovered strong decoupling (`H2 vs H1 LRT = 97.27, p = 6.045e-23`).

---

## 8. `code-scan` Auto-`M3` Promotion & Terminal Boundary ATG Audit (Waves 3 & 4B-1)

### Worked Example 8A — Auto-`M3` Promotion Without `--branch-code`

On an 8-taxon, 60-codon alignment (`seed=8001`) where `FG` carries `TAG` at 6 conserved Glu positions (`BG` carries `GAG`/`GAA`), running `hyphy3 code-scan` **without** `--branch-code` automatically identifies and promotes `FG:TAG=E`:

```bash
./build/hyphy3 code-scan \
  -a doc_out/ex8a_autocode.fa -t doc_out/ex8.nwk -b FG \
  --no-html -o doc_out/ex8a_autocode.json -q
```

**Observed Output (`m4.local`, `0.202 s`):**

```json
{
  "auto_promoted_m3": true,
  "promoted_branch_code": "FG:TAG=E",
  "dll_m3_minus_m0": 57.85342532056757,
  "dll_m3_minus_m1": 57.823915621549304,
  "dll_m3_minus_m2": 2.0767028648465384,
  "m3_vs_m1_p_value": 5.6765757217095266e-27,
  "exceeds_all_null_controls": true,
  "best_null_control_delta_ll": 11.216575369337079,
  "any_two_step_warning": false
}
```

Model ladder (`db_max_error = 3.47e-18`): `M0 = -1272.37`, `M1 = -1272.34`, `M2 = -1216.59` (`[auto-promoted TAG=E]`), `M3 = -1214.51` (`AICc = 2537.42`). Focal codon `TAG` picks `E` (`akaike_weight = 0.5302`, `best_delta_ll_vs_base = 52.9985`, `mean_blosum62_vs_bg = 5.0`, `min_hamming_to_bg_consensus = 1`, `binomial_p_value = 5.9605e-32`).

### Worked Example 8B — `--terminal-boundary auto` & `+2` ATG Overlap Confounder

Appending `TGATGAGCGTTTAGA` to `FG` (`col 61 = TGA` overlapping a `+2` `ATG` plus 4 post-tail codons) and `TAA------------` to `BG`:

```bash
./build/hyphy3 code-scan \
  -a doc_out/ex8b_terminal.fa -t doc_out/ex8.nwk \
  --branch-code "FG:TGA=W" --terminal-boundary auto --null-controls 0 \
  --no-html -o doc_out/ex8b_terminal.json -q
```

**Observed Output (`m4.local`, `0.35 s`):**

```json
{
  "enabled": true,
  "spec": "auto",
  "boundary_start_1based": 61,
  "boundary_end_1based": 61,
  "core_codons": 60,
  "boundary_codons": 1,
  "post_tail_codons": 4,
  "fg_terminal_candidate_fraction": 1.0,
  "bg_canonical_stop_fraction": 1.0,
  "plus1_atg_overlap_count": 0,
  "plus2_atg_overlap_count": 4,
  "fg_evaluated_termini": 4,
  "atg_overlap_fraction": 1.0,
  "atg_overlap_confounder_warning": true,
  "post_tail_gap_or_stop_fraction_fg": 0.25,
  "post_tail_gap_or_stop_fraction_bg": 1.0
}
```

---

## 9. `WALRUS` Stage-0 Genetic-Code Pre-Gate & Short Diverged uORFs (Waves 4B-3 & 4E-3)

### Worked Example 9A — Automatic `Peritrich-Nuclear` Detection (`--auto-code`)

On an 8-taxon, 90-codon `Peritrich-Nuclear` (`TAA/TAG=E`) alignment (`seed=9001`), running `hyphy3 walrus` under default `Universal` stops cleanly at Gate 2 with a diagnostic hint; adding `--auto-code` evaluates the Stage-0 64-codon audit and switches codes automatically when $\Delta\text{BIC} \ge 20$:

```bash
# Default (fails fast at Gate 2 with hint)
./build/hyphy3 walrus -a doc_out/ex9a_peritrich.fa -t doc_out/ex9a_peritrich.nwk --no-html -o doc_out/ex9a_warn.json -q

# Auto-switch via Stage-0 64-codon pre-gate
./build/hyphy3 walrus -a doc_out/ex9a_peritrich.fa -t doc_out/ex9a_peritrich.nwk --auto-code --no-html -o doc_out/ex9a_auto.json -q
```

**Observed Output (`m4.local`, default `0.18 s` / `--auto-code` `6.20 s`):**

```text
Default stderr:
Error: Gate 2 (Aligned Reading-Frame & Stop-Codon Gate): 8 of 8 aligned sequences (100.0%) contain internal premature stop codons in frame +0. Hint: Re-running with '--code Ciliate-Nuclear' resolves internal stop codons in 8/8 sequences; if foreground lineages carry genuine pseudogenes, add '--keep-pseudogenes'.
```

```json
{
  "evaluated": true,
  "conflict_detected": true,
  "auto_switched": true,
  "requested_code": "Universal",
  "active_code": "Peritrich-Nuclear",
  "recommended_code": "Peritrich-Nuclear",
  "internal_base_stops": 73,
  "taxa_with_internal_base_stops": 8,
  "base_m0_log_l": -2117.0263670212566,
  "best_m0_log_l": -1935.0445627370273,
  "delta_log_l": 181.98180428422938,
  "delta_bic": 359.48627175398053
}
```

### Worked Example 9B — Admitting Short 12-Codon Diverged uORFs

With the finite-length semi-global DP excursion correction (`median_codons < 25`), a 6-taxon, 12-codon homologous uORF (`seed=9002`, median AA identity `33.3%`, median pairwise `Z = 1.68`) passes Gate 3 without triggering false rejection (while unrelated random 12-codon sequences remain rejected in `Wave4ExtensionsTests`):

```bash
./build/hyphy3 walrus -u doc_out/ex9b_uorf.fa --no-html -o doc_out/ex9b_uorf.json -q
```

**Observed Output (`m4.local`, `1.11 s`):** `admitted_sequences = 6/6`, `quarantined_sequences = 0`, `num_codons = 12`, `median_aa_identity = 0.3333`, `median_pairwise_z = 1.6818`, `option5_mean_column_posterior = 1.0`, `wheatstone_bridges = 1`.

---

## 10. `FEL` Invariant-Island Cross-Annotation & 64-Codon `dual-frame` vs. `Cis-RNA` Adjudicator (Waves 4D-1 & 4D-2)

### Worked Example 10A — Flagging Invariant Synonymous Islands in `FEL`

On a 10-taxon, 90-codon deep-tree alignment (`seed=10001`) with a frozen 16-codon `GCT` block at columns `26-41`:

```bash
./build/hyphy3 fel \
  --alignment doc_out/ex10a_fel_island.fa \
  --tree doc_out/ex10.nwk --threads 8 \
  --output doc_out/ex10a_fel.json --no-progress
```

**Observed Output (`m4.local`, `1.27 s`):** Global `MG94xREV ln L = -2864.93` (`dN/dS = 0.3802`); `1` diversifying and `31` purifying sites ($p \le 0.10$). `22` contiguous sites (`20-41`) are cross-annotated with `in_synonymous_island = true` (including all 16 `GCT` codons). Example row (site `30`):

```json
{
  "site": 30,
  "alpha": 0.0,
  "beta": 0.0,
  "p_value": 1.0,
  "invariant_aa_zero_ds": true,
  "in_synonymous_island": true,
  "expected_neutral_nonsyn": 19.021910182691755,
  "invariant_diagnostic": "invariant_synonymous_island"
}
```

### Worked Example 10B — Standalone `hyphy3 dual-frame` (`Dual-Coding +1` vs. `Cis-RNA`) & `hyphy3 report`

`hyphy3 dual-frame` compares `M0_Frame0`, `M1_RNA` (uniform nucleotide scaling $\rho_{\text{RNA}}$), `M2_StopFree` (alt-frame stop barrier only), and `M3_Dual` (coupled `64 × 64` CTMC with $\omega_{\text{alt}}$) using exact odd/even split-codon checks. Forward frames (`+1`, `+2`) run by default; pass `--antisense` to include `-0/-1/-2`. Inside `WALRUS`, every detected `SynonymousConstraintIsland` is auto-adjudicated at Stage 4B.

```bash
# Coupled +1 dual-coding segment (window 20-55, Gillespie omega_0=0.35, omega_+1=0.06)
./build/hyphy3 dual-frame -a doc_out/ex10b_dual.fa -t doc_out/ex10b.nwk --window 20-55 --no-html -o doc_out/ex10b_dual.json -q

# Cis-RNA segment (rho_nt=0.08 with alt-frame stops)
./build/hyphy3 dual-frame -a doc_out/ex10b_rna.fa  -t doc_out/ex10b.nwk --window 20-55 --no-html -o doc_out/ex10b_rna.json  -q

# Generate standalone HTML report from dual-frame v3 JSON
./build/hyphy3 report doc_out/ex10b_dual.json -o doc_out/ex10b_dual.html
```

**Observed Results (`m4.local`):**

| Dataset | Runtime | Call | Best Frame | $\hat{\rho}_{\text{RNA}}$ | $\hat{\omega}_{\text{alt}}$ | `LRT(RNA vs F0)` | `LRT(Dual vs StopFree)` | $\Delta\text{AIC}_c$ `(RNA − Dual)` | Odd $\Delta\ln L$ | Even $\Delta\ln L$ | `db_max_error` |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`ex10b_dual.fa`** | `7.47 s` | **`Dual-Coding (+1)`** | `+1` (`alt_sf = 1.0`) | `0.1591` | `0.0606` | `284.56` | `379.30` (`p = 1.77e-84`) | **`+97.22`** | **`+19.09`** | **`+29.52`** | `6.94e-18` |
| **`ex10b_rna.fa`** | `5.97 s` | **`Cis-RNA / Regulatory Element`** | `+2` (`alt_sf = 0.7`) | `0.1543` | `0.1632` | `159.92` | `128.67` (`p = 8.02e-30`) | **`-51.64`** | **`-13.84`** | **`-11.98`** | `1.39e-17` |

`hyphy3 report doc_out/ex10b_dual.json -o doc_out/ex10b_dual.html` produced a `7.0K` standalone HTML report.

---

## Quick-Reference Cheat Sheet

```bash
# WALRUS with strict branch partitioning, Stage-0 code auto-switch, divergent preset & antisense adjudication
hyphy3 walrus -a aln.fa -t tagged.nwk -b FG -o out.json --html out.html
hyphy3 walrus -a aln.fa -t tagged.nwk --spr -o out.json          # opt-in SPR on tagged tree
hyphy3 walrus -a aln.fa --auto-code --divergent --antisense --no-html -o out.json

# Fast & domain-partitioned RELAX (_{FG} headers reconciled onto untagged Newick automatically)
hyphy3 relax --alignment aln.nex --branch-lengths auto --threads 8
hyphy3 relax --alignment aln.nex -b FG --domains "N_term:1-70,C_term:71-140" --fast --threads 8

# Custom genetic codes anywhere
hyphy3 fel --alignment aln.fa --tree tree.nwk --code "Universal+TAG=E"
hyphy3 fel --alignment aln.fa --tree tree.nwk --code 4 --custom-code "UGU=C,UGC=W"

# Branch-heterogeneous 64-codon code reassignment scan + auto-M3 + terminal boundary + HTML report
hyphy3 code-scan -a aln.fa -t tree.nwk -b FG --no-html -o scan_auto.json
hyphy3 code-scan -a aln.fa -t tree.nwk --branch-code "FG:TGA=W" --terminal-boundary auto --html scan.html
hyphy3 report scan.json -o scan_regenerated.html

# 64-codon dual-frame vs. cis-RNA adjudicator (forward +1/+2 by default; add --antisense for -0/-1/-2)
hyphy3 dual-frame -a aln.fa -t tree.nwk --window 20-55 --no-html -o dframe.json
hyphy3 dual-frame -a aln.fa -t tree.nwk --antisense -o dframe_all.json
hyphy3 report dframe.json -o dframe.html

# Coupled epistatic codon landscape + ASR
hyphy3 hyphaeon-gen -a aln.fa -t tree.nwk --landscape land.hyphy3.json \
  --include-eb-baseline --mutations T196A:L204A --asr out.asr.json --asr-fasta out.anc.fa
```
