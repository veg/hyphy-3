# Tutorial: Protein Language Model (`ESM-2`) Informed Selection Analysis in HyPhy 3

![ESM-2 Poster-Child Validation & Biological Showcase](figures/fig_esm_poster_child_showcase.png)

> **Data & Reproducibility Bundle:** All alignments, phylogenetic trees, wet-lab Deep Mutational Scanning (DMS) preferences, atomic PDB viral-interface ground truth, and precomputed `ESM2-650M` (`hyphy3_site_priors_v1`) files used in this tutorial live in [`examples/esm_showcase/`](../examples/esm_showcase/). Run the complete suite with `./examples/esm_showcase/run_showcase.sh`. For mathematical derivations and C++ engine details, see [`docs/ESM_MUTSEL_AGENT_SPEC.md`](ESM_MUTSEL_AGENT_SPEC.md).

---

## Overview & Motivation: Why Replace the Flat `MG94` Null?

Classical codon selection tests (`FEL`, `MEME`, `BUSTED`) test positive selection against a **protein-blind flat neutral baseline**: once synonymous nucleotide composition ($F3\times 4$) is fixed, all 20 amino acids are treated as equally fit ($\omega \le 1$ is uniform across amino acid identities at every codon). In real folded proteins, purifying selection eliminates roughly 70–95% of mutations at structurally constrained sites. That blind spot creates two opposite failure modes:

1. **Missed *Cryptic* Adaptive Selection:** At biochemically constrained pockets or host–virus interfaces where natural selection drives conservative or restricted amino-acid toggling against an otherwise rigid site prior, overall $dN/dS$ can remain $< 1$, hiding genuine adaptation under neutral `MG94`.
2. **Conflated *Neutral Escape* vs. True Adaptation:** At relaxed positions where ancestral constraint simply disappeared ($\beta \to 0$, $dN/dS \to 1$ relative to a flat model, yet consistent with neutral drift once folding constraint is removed), a flat test cannot tell true diversifying selection apart from relaxed constraint. Conversely, exposed oligomerization surfaces or signaling motifs can appear near-neutral under `MG94` yet be conserved far more strictly than monomer folding stability alone predicts.

HyPhy 3 integrates frozen protein language model (`ESM-2`) masked-marginal log-potentials $h_{r,a} = \log P_{\text{ESM}}(a \mid \mathbf{S}_{-r})$ directly into a detailed-balance **Mutation–Selection (`ESM-MutSel`)** codon framework parameterized by landscape stringency $\beta \ge 0$ and excess nonsynonymous rate multiplier $\omega_e$:

- **Landscape-Consistent Evolution** ($\omega_e \approx 1, \beta > 0$): Substitution dynamics match the amino-acid equilibrium predicted by `ESM-2` (or experimental DMS preferences).
- **Neutral Escape** ($\omega_e = 1, \beta = 0$): Fold constraint has flattened ($\beta \to 0$) without positive rate acceleration ($\omega_e = 1$). Explicitly isolated as Class 3 in 4-class **`ESM-BUSTED-E`**.
- **True Adaptive / Cryptic Diversifying Selection** ($\omega_e > 1$): Nonsynonymous substitutions occur faster than the mutation–selection landscape explains, unmasking conservative toggles (`MG94`-invisible) while absorbing landscape-consistent drift.
- **Hyper-Purifying Selection** ($\omega_e < 1$): Sites conserved far *more* tightly than monomer `ESM-2` folding requires—typically marking quaternary oligomerization interfaces, host-factor binding surfaces, catalytic hinges, or disordered short linear motifs.

This tutorial walks step-by-step through two complementary **"poster-child" validations** included in `examples/esm_showcase/`:

1. **Wet-Lab DMS Ground Truth — Influenza A Nucleoprotein (`NP`, 274 strains $\times$ 498 codons):** Head-to-head comparison of `MG94`, zero-shot `ESM2-650M`, and wet-lab Bloom (*Mol Biol Evol* 2014) DMS preferences. Even where UniRef50 viral sequence clustering blunts zero-shot `ESM-2` preferences, 4-class `ESM-BUSTED-E` rescues gene-wide positive selection missed by `MG94` and reproduces DMS site rankings down to the experimental replicate noise floor.
2. **Host Antiviral Effector vs. Hijacked Housekeeping Foil — Mammalian `ISG15` (72 $\times$ 241) vs. `ANP32A` (72 $\times$ 268):** Demonstrates `--esm-ref taxon:Homo_sapiens` on gapped ortholog alignments and audits predictions directly against atomic PDB complexes ($\le 4.5\,\text{\AA}$ viral contacts in `3SDL`, `5TL6`, and `8RN0`).

---

## Prerequisites & Execution Modes

Build `hyphy3` natively from source if you have not already:

```bash
mkdir -p build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
cmake --build . -j 8
cd ..
```

Every `ESM-*` and `WALRUS --esm` workflow supports two equivalent ways to supply priors:

### Mode A — Zero-PyTorch Instant Run (Bundled `--site-priors`)
All precomputed `hyphy3_site_priors_v1` JSON files and the Bloom 2014 DMS CSV are checked into `examples/esm_showcase/`. Passing `--site-priors` runs 100% inside compiled C++20/OpenMP **`hyphy3`** with zero Python, PyTorch, or GPU dependencies (the same mechanism used by the WALRUS WebAssembly build).

### Mode B — Live Zero-Shot `ESM-2` Extraction (`--esm`)
Passing `--esm esm2_t33_650M_UR50D` (or another supported `esm2_*` checkpoint) extracts masked-marginal log-potentials via `scripts/generate_site_priors.py` and automatically caches them alongside the alignment by SHA-256 checksum:

```bash
pip install torch fair-esm
# Optional if torch/esm live in a specific interpreter:
export HYPHY3_PYTHON=/path/to/python3
```

Key flags shared across `esm-busted`, `esm-fel`, `esm-meme`, `esm-relax`, `esm-contrast-fel`, `expcm`, and `walrus`:

| Flag | Purpose | Default / Options |
| :--- | :--- | :--- |
| `--site-priors <file>` | Load precomputed `hyphy3_site_priors_v1` JSON or DMS preference CSV | Bypass PyTorch extraction |
| `--esm [MODEL]` | Run PyTorch masked-marginal inference via `generate_site_priors.py` | `esm2_t33_650M_UR50D` (`8M`, `35M`, `150M`, `650M`, `3B`) |
| `--esm-ref <MODE>` | Reference protein sequence passed to ESM-2 | `map_root` \| `consensus` \| `taxon:<NAME>` |
| `--esm-device <DEV>` | PyTorch execution device | `auto` \| `cuda` \| `mps` \| `cpu` |
| `--no-esm-download` | Forbid downloading uncached ESM-2 weights | Offline safety check |
| `--no-escape` | (`esm-busted` / `busted`) Use 2-class `ESM-BUSTED` instead of 4-class `ESM-BUSTED-E` | Disabled (4-class default) |

---

## Part 1: Wet-Lab DMS Validation — Influenza A Nucleoprotein (`NP`, `274 × 498`)

Can zero-shot `ESM2-650M` priors replace or approximate experimentally measured Deep Mutational Scanning amino-acid preferences in phylogenetic selection tests—especially on viral proteins where UniRef50 clusters homologous viral sequences together?

We compare three site-preference landscapes on the exact same 274-strain Influenza A `NP` alignment (`498` gapless codons, tree length `9.233`) under identical `MG94xREV_F3x4` baseline mutation parameters ($\ln L_{\text{MG94}} = -13130.85, \hat{\omega}_{\text{MG94}} = 0.1302$):

1. **`MG94` (Neutral Null):** Flat uniform amino-acid fitness ($\beta = 0$).
2. **Zero-Shot `ESM2-650M` (`map_root`):** `examples/esm_showcase/influenza_np.esm650m.site_priors.json`.
3. **Wet-Lab Bloom 2014 DMS (`p1` equilibrium prefs):** `examples/esm_showcase/influenza_np_bloom2014_dms_prefs.csv`.

### Step 1.1 Run the 3-Way Head-to-Head Commands (From Repo Root)

Using the bundled zero-shot priors and wet-lab DMS CSV (Mode A — runs in pure C++):

```bash
mkdir -p /tmp/np_tutorial

# 1. Baseline & Gene-Wide Selection: 4-class ESM-BUSTED-E vs 2-class ESM-BUSTED
./build/hyphy3 esm-busted \
  --alignment examples/esm_showcase/influenza_np.fasta \
  --tree examples/esm_showcase/influenza_np.nwk \
  --site-priors examples/esm_showcase/influenza_np.esm650m.site_priors.json \
  --threads 8 --output /tmp/np_tutorial/np_esm_busted_e_esm650m.json

./build/hyphy3 esm-busted \
  --alignment examples/esm_showcase/influenza_np.fasta \
  --tree examples/esm_showcase/influenza_np.nwk \
  --no-escape \
  --site-priors examples/esm_showcase/influenza_np.esm650m.site_priors.json \
  --threads 8 --output /tmp/np_tutorial/np_esm_busted_2class_esm650m.json

./build/hyphy3 esm-busted \
  --alignment examples/esm_showcase/influenza_np.fasta \
  --tree examples/esm_showcase/influenza_np.nwk \
  --site-priors examples/esm_showcase/influenza_np_bloom2014_dms_prefs.csv \
  --threads 8 --output /tmp/np_tutorial/np_esm_busted_e_dms.json

# 2. Pervasive Excess & Hyper-Purifying Sites: ESM-FEL
./build/hyphy3 esm-fel \
  --alignment examples/esm_showcase/influenza_np.fasta \
  --tree examples/esm_showcase/influenza_np.nwk \
  --site-priors examples/esm_showcase/influenza_np.esm650m.site_priors.json \
  --threads 8 --output /tmp/np_tutorial/np_esm_fel_esm650m.json

./build/hyphy3 esm-fel \
  --alignment examples/esm_showcase/influenza_np.fasta \
  --tree examples/esm_showcase/influenza_np.nwk \
  --site-priors examples/esm_showcase/influenza_np_bloom2014_dms_prefs.csv \
  --threads 8 --output /tmp/np_tutorial/np_esm_fel_dms.json

# 3. Matched-Landscape Episodic Sites: ESM-MEME
./build/hyphy3 esm-meme \
  --alignment examples/esm_showcase/influenza_np.fasta \
  --tree examples/esm_showcase/influenza_np.nwk \
  --site-priors examples/esm_showcase/influenza_np.esm650m.site_priors.json \
  --threads 8 --output /tmp/np_tutorial/np_esm_meme_esm650m.json

./build/hyphy3 esm-meme \
  --alignment examples/esm_showcase/influenza_np.fasta \
  --tree examples/esm_showcase/influenza_np.nwk \
  --site-priors examples/esm_showcase/influenza_np_bloom2014_dms_prefs.csv \
  --threads 8 --output /tmp/np_tutorial/np_esm_meme_dms.json

# 4. ExpCM (HKY1x4) Stringency & Full Joint WALRUS Pipeline (MG94 + ESM layers together)
./build/hyphy3 expcm \
  --alignment examples/esm_showcase/influenza_np.fasta \
  --tree examples/esm_showcase/influenza_np.nwk \
  --site-priors examples/esm_showcase/influenza_np.esm650m.site_priors.json \
  --threads 8 --output /tmp/np_tutorial/np_expcm_esm650m.json \
  --omegabysite /tmp/np_tutorial/np_expcm_esm650m_omegabysite.tsv

./build/hyphy3 walrus \
  -a examples/esm_showcase/influenza_np.fasta \
  -t examples/esm_showcase/influenza_np.nwk \
  --site-priors examples/esm_showcase/influenza_np.esm650m.site_priors.json \
  --no-spr --html /tmp/np_tutorial/np_walrus_esm650m.html \
  --threads 8 -o /tmp/np_tutorial/np_walrus_esm650m.json
```

> [!TIP]
> **Live PyTorch Extraction on `NP`:** To generate priors on the fly instead of loading `influenza_np.esm650m.site_priors.json`, replace `--site-priors ...` with `--esm esm2_t33_650M_UR50D --esm-ref map_root --esm-device auto`. On gapless `NP`, `map_root`, `consensus`, and `Aichi68` WT produce nearly identical landscapes ($r = 0.9800\text{–}0.9900$, $\rho = 0.9718\text{–}0.9836$).

### Step 1.2 Head-to-Head Findings: UniRef50 Blind Spot, Adaptive Rescue & Site Concordance

| Metric | `MG94` (Neutral Null) | Zero-Shot `ESM2-650M` (`map_root`) | Wet-Lab `Bloom 2014 DMS` (`p1`) |
| :--- | :---: | :---: | :---: |
| **Prior Mean / Median $N_{\text{eff}}$** | $20.0$ (flat) | $16.62$ / $17.22$ (WT top-1: $11.2\%$) | $10.94$ / $11.18$ |
| **`MG94xREV_F3x4` Baseline $\ln L_0$** | $-13130.85$ | $-13043.47$ | $-11906.48$ |
| **`MG94xREV_F3x4` $\Delta \ln L_0$ / $\Delta \text{AIC}$** | $0.0$ / $0.0$ | **$+87.38$ / $-172.77$** ($7.14\%$ of DMS) | **$+1224.37$ / $-2446.74$** |
| **Baseline $\hat{\beta}_0$, $\hat{\omega}_0$, $\mathbb{E}[\omega_r]$** | $\hat{\omega} = 0.1302$ | $0.6230$, $0.1295$, $0.9626$ | $1.8765$, $0.4776$, $0.3254$ |
| **`BUSTED-E` (4-Class) $\text{LRT}$ / $p$** | $2.12$ / $0.246$ (`WALRUS`, NS) | **$12.89$ / $1.65 \times 10^{-4}$** (`WALRUS`: $13.84$, $p=9.93\times 10^{-5}$) | **$21.44$ / $1.82 \times 10^{-6}$** |
| **4-Class Adaptive Regime $\hat{\omega}_+$ (Weight)** | $2.50$ ($1.90\%$) | $2.42$ ($0.44\%$) | $2.74$ ($0.45\%$) |
| **`ESM-BUSTED` (2-Class `--no-escape`) $\text{LRT}$ / $p$** | — | $0.0$ / $1.0$ (collapses) | $9.21$ / $0.00121$ |
| **`ExpCM` (`HKY1x4`) $\ln L$ ($\Delta \ln L_0$, $\hat{\beta}$)** | $-13250.20$ ($0.0$, $\beta=0$) | $-13198.02$ ($+52.18$, $\hat{\beta}=0.645$) | $-12066.89$ ($+1183.31$, $\hat{\beta}=1.861$) |
| **`FEL` Div ($p\le 0.10$ / FDR $q\le 0.10$)** | $7$ (`WALRUS`) | $7$ / $0$ | $18$ / $8$ |
| **`FEL` Hyper-Purifying ($p\le 0.10$)** | — | $285$ (`WALRUS`: $285$) | $78$ |
| **`MEME` Episodic ($p\le 0.10$ / FDR $q\le 0.10$)** | $13$ (`WALRUS`) | $36$ / $5$ (`WALRUS`: $44$) | $41$ / $15$ |
| **Diversifying Union ($p\le 0.10$)** | $13$ | $37$ (`24` cryptic vs. `MG94`; `WALRUS`: `31`) | $46$ (`33` cryptic vs. `MG94`) |

Two central methodological lessons emerge immediately from these numbers:

1. **Why 4-Class `ESM-BUSTED-E` Matters (Escape vs. Adaptation):**
   Because UniRef50 deduplicates sequences at 50% identity, viral nucleoproteins are heavily clustered and underrepresented relative to cellular gene families, yielding flatter `ESM2-650M` site priors on `NP` ($\bar{N}_{\text{eff}} = 16.62$ vs. experimental $\bar{N}_{\text{eff}} = 10.94$) that recover $7.14\%$ of wet-lab DMS $\Delta \ln L_0$ ($+87.38$ vs. $+1224.37$). Under standard `MG94 BUSTED-E` ($\text{LRT} = 2.12, p = 0.246$) **and** under 2-class `ESM-BUSTED --no-escape` ($\text{LRT} = 0.0, p = 1.0$), gene-wide selection fails to reach significance. Including Class 3 (`Neutral Escape`: $\omega_e = 1, \beta = 0$) in default **4-class `ESM-BUSTED-E`** prevents relaxed sites from diluting the adaptive tail, rescuing significant gene-wide positive selection ($\text{LRT} = 12.89, p = 1.65 \times 10^{-4}$) with essentially the **exact same** adaptive class weight and rate ($\hat{\omega}_+ = 2.42$ on $0.44\%$) as wet-lab DMS ($\hat{\omega}_+ = 2.74$ on $0.45\%$).

2. **Site-Level Excess Selection Converges Regardless of Prior Sharpness:**
   Even when `ESM2-650M` has flatter raw preferences than wet-lab DMS ($r = 0.1787$ over $9{,}960$ amino-acid probabilities, vs. experimental replicate ceiling `Rep A vs. Rep B` $r = 0.7946$), downstream excess-selection statistics correlate remarkably strongly across all 498 codons:

| Downstream Site Metric (`ESM2-650M` vs. `Bloom 2014 DMS`) | $n$ | Pearson $r$ | Spearman $\rho$ |
| :--- | :---: | :---: | :---: |
| **`ESM-FEL` $\log_{10}\hat{\omega}_e$** | $498$ | **$0.9836$** ($p < 10^{-300}$) | **$0.8294$** |
| **`ESM-BUSTED-E` $EBF_{\text{adapt}}$** | $498$ | $0.5746$ | **$0.9445$** ($p = 6.1 \times 10^{-242}$) |
| **`ESM-MEME` LRT** | $498$ | **$0.8608$** ($p = 1.4 \times 10^{-147}$) | **$0.7572$** |
| **`ExpCM` $\hat{\omega}$ (`HKY1x4`)** | $498$ | $0.5189$ | **$0.9858$** ($p < 10^{-300}$) |

- **Top Concordant Escape Hotspots:** All **`5/5`** `ESM-MEME` FDR-significant sites (`D101`, `A131`, `P423`, `G450`, `A472`) are independently confirmed by DMS FDR. Moreover, `18` cryptic sites missed by `MG94` are unmasked by *both* `ESM2-650M` and DMS, highlighted by classic HLA-B27 CTL escape site **`E375`** (`RSA = 0.534`: `MG94` missed; `ESM` $\hat{\omega}_e = 2.39$, `MEME` $p = 2.46 \times 10^{-3}$, $EBF_{\text{adapt}} = 11{,}744.5$; `DMS` $\hat{\omega}_e = 3.34$, $p = 6.02 \times 10^{-6}$, $EBF_{\text{adapt}} = 512{,}269.3$), alongside `E465`, `I475`, `A373`, `M456`, and `D34`.
- **Exposed yet Hyper-Purifying Functional Sites (`influenza_np_2iqh_dms_metadata.csv`):** Monomer-trained `ESM2-650M` + `ESM-FEL` identifies **`75/78`** DMS Hyper-Purifying sites and flags solvent-exposed (`2IQH` Monomer C $\text{RSA} \ge 0.50$) **NP oligomerization tail-loop (`402–428`)** residues **`S402`** ($\text{RSA}=1.000$), **`A428`** ($\text{RSA}=1.000$), **`G404`** ($\text{RSA}=0.577$), **`V414`** ($\text{RSA}=0.534$), and **`N417`** ($\text{RSA}=0.656$), plus RNP-interface positions **`N319`** ($\text{RSA}=0.826$, $p=1.08\times 10^{-10}$), **`T396`** ($\text{RSA}=0.826$), and **`E454`** ($\text{RSA}=0.700$), all with $\hat{\omega}_e = 0.005\text{–}0.132$.

---

## Part 2: Antiviral Effector vs. Hijacked Hub Foil — Mammalian `ISG15` vs. `ANP32A`

In host–pathogen arms races, two genes can show deceptively similar site conservation or gene-wide summary statistics under flat `MG94`, yet differ fundamentally in *where* selection acts relative to viral antagonist interfaces:

- **`ISG15` (`72` mammals $\times$ `241` codons, `P05161`):** Interferon-stimulated antiviral effector directly targeted by Influenza B `NS1B` (PDB `3SDL`) and coronavirus papain-like proteases such as SARS-CoV `PLpro` (PDB `5TL6`).
- **`ANP32A` (`72` mammals $\times$ `268` codons, `P39687`):** Essential host nuclear co-factor hijacked by Influenza A polymerase (PDB `8RN0`) rather than locked in a surface antagonist arms race.

### Step 2.1 Choosing `--esm-ref taxon:Homo_sapiens` on Gapped Alignments

Pan-mammalian alignments contain lineage-specific insertions and deletions: `ISG15.fasta` spans `241` alignment columns, of which **`165`** correspond to folded human `ISG15` and **`76`** represent non-human lineage indels. Passing `--esm-ref taxon:Homo_sapiens` instructs `ESMBridge` / `scripts/generate_site_priors.py` to:
1. Extract strictly the ungapped `165`-AA `Homo_sapiens` sequence for the `ESM-2` forward pass (preserving `-` at human gap columns so `ESM-2` evaluates the genuine folded human protein geometry, not a chimeric multi-species insertion sequence),
2. Emit neutral flat fallback priors (`[0.0; 20]`, $\Delta h = 0$) at the 76 human-gapped MSA columns so codon likelihood evaluation stays exact across all 241 columns.

> [!NOTE]
> `ESM2-650M` priors on `ISG15` are strongly robust to reference taxon choice: `Homo_sapiens` vs. $\ge 50\%$ majority consensus (`163` shared columns) correlates at $r = 0.9724$ ($\rho = 0.9637$) across log-potentials ($r = 0.9299$ on $N_{\text{eff}}$), and `Homo_sapiens` vs. `Equus_caballus` (`160` shared columns) at $r = 0.9512$ ($\rho = 0.9397$).

### Step 2.2 Run `ISG15` & `ANP32A` (Mode A Bundled or Mode B Live)

Using bundled `hyphy3_site_priors_v1` files (Mode A):

```bash
mkdir -p /tmp/mammalian_tutorial

for GENE in ISG15 ANP32A; do
  ./build/hyphy3 walrus \
    -a examples/esm_showcase/${GENE}.fasta \
    -t examples/esm_showcase/${GENE}.nwk \
    --site-priors examples/esm_showcase/${GENE}.esm650m.site_priors.json \
    --no-spr --html /tmp/mammalian_tutorial/${GENE}_walrus_esm650m.html \
    --threads 8 -o /tmp/mammalian_tutorial/${GENE}_walrus_esm650m.json

  ./build/hyphy3 esm-busted \
    --alignment examples/esm_showcase/${GENE}.fasta \
    --tree examples/esm_showcase/${GENE}.nwk \
    --site-priors examples/esm_showcase/${GENE}.esm650m.site_priors.json \
    --threads 8 --output /tmp/mammalian_tutorial/${GENE}_esm_busted_e.json

  ./build/hyphy3 esm-fel \
    --alignment examples/esm_showcase/${GENE}.fasta \
    --tree examples/esm_showcase/${GENE}.nwk \
    --site-priors examples/esm_showcase/${GENE}.esm650m.site_priors.json \
    --threads 8 --output /tmp/mammalian_tutorial/${GENE}_esm_fel.json

  ./build/hyphy3 esm-meme \
    --alignment examples/esm_showcase/${GENE}.fasta \
    --tree examples/esm_showcase/${GENE}.nwk \
    --site-priors examples/esm_showcase/${GENE}.esm650m.site_priors.json \
    --threads 8 --output /tmp/mammalian_tutorial/${GENE}_esm_meme.json
done
```

Or extract live with `--esm esm2_t33_650M_UR50D --esm-ref taxon:Homo_sapiens`:

```bash
./build/hyphy3 walrus \
  -a examples/esm_showcase/ISG15.fasta \
  -t examples/esm_showcase/ISG15.nwk \
  --esm esm2_t33_650M_UR50D --esm-ref taxon:Homo_sapiens --esm-device auto \
  --no-spr --threads 8 -o /tmp/mammalian_tutorial/ISG15_live_walrus.json
```

### Step 2.3 Gene-Wide Comparison & Atomic PDB Viral-Interface Enrichment (`<= 4.5 Å`)

| Metric | `ISG15` (`72 × 241`, Effector, `P05161`) | `ANP32A` (`72 × 268`, Foil, `P39687`) |
| :--- | :---: | :---: |
| **Human Folded AA / Indel Gap Cols** | `165` AA / `76` gaps | `249` AA / `19` gaps |
| **ESM Prior Mean $N_{\text{eff}}$ / WT Top-1** | $7.37$ / $46.7\%$ | $1.97$ / $81.1\%$ |
| **Standalone `MG94` $\to$ `ESM` $\Delta \ln L_0$ ($\Delta\text{AIC}$)** | **$+959.47$** ($-1916.94$) | **$+758.09$** ($-1514.18$) |
| **`WALRUS` `MG94` $\to$ `ESM` $\Delta \ln L_0$ ($\Delta\text{AIC}$)** | **$+936.84$** ($-1871.67$) | **$+747.16$** ($-1492.32$) |
| **Standalone $\hat{\beta}_0$, $\hat{\omega}_0$, $\mathbb{E}[\omega_r]$** | $0.7823$, $0.6672$, $0.7325$ | $0.6585$, $0.5363$, $0.3629$ |
| **`MG94 BUSTED-E` (`WALRUS`) $\text{LRT}$ / $p$** | **$8.35$ / $0.00962$** (`True`) | $0.00$ / $1.0$ (`False`) |
| **`ESM-BUSTED-E` (4-Class) $\text{LRT}$ / $p$** | $2.22$ / $0.0680$ (`WALRUS`: $1.47$, $p=0.113$) | **$8.14$ / $0.00216$** (`WALRUS`: $8.19$, $p=0.00211$) |
| **`WALRUS` `sites_esm_cryptic_unmasked`** | **$48$** | $22$ |
| **`WALRUS` `sites_mg94_purified_by_esm`** | $2$ | $0$ |
| **`WALRUS` `sites_esm_hyper_purifying`** | $53$ | $59$ ($41$ in disordered acidic tail `158–249`) |
| **`WALRUS` `ESM-Simes` FDR ($q \le 0.10$)** | $40$ | $28$ |

Cross-referencing `site_atlas` against **`examples/esm_showcase/mammalian_pdb_viral_contacts.json`** separates host-arms-race selection from non-viral divergence cleanly:

| Structural Zone (Human `hg38` Coords) | `ISG15` (`3SDL` NS1B + `5TL6` PLpro) | `ANP32A` (`8RN0` FluA Pol) |
| :--- | :---: | :---: |
| **Direct Viral Contact ($\le 4.5\,\text{\AA}$)** | $n = 42$: `MG94` **$0/42$ ($0.0\%$)** vs. `ESM` **$10/42$ ($23.8\%$)** (`10` cryptic, `12` Hyper-Pur.) | $n = 36$: `MG94` $1/36$ ($2.8\%$) vs. `ESM` **$1/36$ ($2.8\%$)** (**`0` cryptic**, `3` Hyper-Pur.) |
| — `3SDL` FluB `NS1B` ($\le 4.5\,\text{\AA}$) | $n = 26$: `MG94` $0/26$ vs. `ESM` **$8/26$ ($30.8\%$)** (`6` Hyper-Pur., plus `V52` $EBF_{\text{adapt}}=688.4$) | — |
| — `5TL6` SARS `PLpro` ($\le 4.5\,\text{\AA}$) | $n = 16$: `MG94` $0/16$ vs. `ESM` **$2/16$ ($12.5\%$)** (`6` Hyper-Pur.) | — |
| **Proximal ($4.5\text{–}8.0\,\text{\AA}$)** | $n = 43$: `MG94` $3$, `ESM` $10$ (`8` cryptic), `14` Hyper-Pur. | $n = 40$: `MG94` $0$, `ESM` $5$ (`5` cryptic), `1` Hyper-Pur. |
| **Resolved Scaffold ($> 8.0\,\text{\AA}$)** | $n = 68$: `MG94` $7$, `ESM` $18$ (`12` cryptic), `17` Hyper-Pur. | $n = 81$: `MG94` $4$, `ESM` $15$ (`11` cryptic), `8` Hyper-Pur. |
| **Unmodeled / Disordered** | $n = 12$: `MG94` $1$, `ESM` $5$ (`4` cryptic), `0` Hyper-Pur. | $n = 92$ (`158–249` acidic tail): `MG94` $2$, `ESM` $7$ (`5` cryptic), **$41$ Hyper-Pur. ($44.6\%$)** |

- **Viral-Contact Enrichment Fisher Exact Tests:**
  - `ISG15` $\le 4.5\,\text{\AA}$ contacts (`ESM` vs. `MG94`): **$10/42$ vs. $0/42$** ($p = 0.00107$).
  - `ISG15` vs. `ANP32A` ($\le 4.5\,\text{\AA}$ cryptic unmasked): **$10/42$ vs. $0/36$** ($\mathrm{OR} = \infty, p = 0.00137$).
  - `ISG15` vs. `ANP32A` ($\le 4.5\,\text{\AA}$ total `ESM` diversifying): **$10/42$ vs. $1/36$** ($\mathrm{OR} = 10.94, p = 0.00881$).

#### Biological Highlights at Residue Resolution
- **`ISG15` Unmasked Viral Contacts & Structural Hinge:**
  - **`3SDL` FluB `NS1B` Interface ($\le 4.5\,\text{\AA}$):** `ESM2-650M` unmasks `8` cryptic episodic sites missed by `MG94`—**`I36`** (`MSA 75`, `Simes` $q = 0.0324$), **`G37`** (`MSA 76`, `FEL` $p = 0.0254$, `MEME` $p = 0.0262$, $\hat{\omega}_e = 2.77$), **`R44`** (`MSA 83`), **`A46`** (`MSA 85`), **`S50`** (`MSA 89`), **`L72`** (`MSA 113`, `MEME` $p = 0.0111$, $\hat{\omega}_e = 2.45$), **`D76`** (`MSA 117`), and **`D79`** (`MSA 120`, `MEME` $p = 0.0247$)—plus **`V52`** (`MSA 93`, Neutral Escape $EBF_{\text{adapt}} = 688.4$).
  - **`5TL6` SARS `PLpro` Interface ($\le 4.5\,\text{\AA}$):** Unmasks **`L145`** (`MSA 186`, $\hat{\omega}_e = 1.71$, `MEME` $p = 0.0169$) and **`R153`** inside the C-terminal **`LRLRGG`** conjugation motif (`MSA 194`, `MEME` $p = 1.26 \times 10^{-3}$, `Simes` $q = 0.0289$).
  - **Essential Hinge Purifying Control (`Cys78`):** `C78` (`MSA 119`) is certified **Hyper-Purifying** ($\hat{\omega}_e = 0.06$, `FEL` $q = 1.10 \times 10^{-6}$, `Simes` $q = 7.53 \times 10^{-7}$).
- **`ANP32A` Foil — Purifying Host-Specificity Pocket & Disordered Acidic Tail:**
  - **`8RN0` FluA Polymerase Contacts ($\le 4.5\,\text{\AA}$):** `0/36` cryptic sites and only `S117` (`MSA 121`, already `MG94`-positive). Instead, canonical mammalian vs. avian host-specificity determinants **`N129`** (`MSA 133`, $\hat{\omega}_e = 0.01, q = 0.0113$), **`N134`** (`MSA 138`, $\hat{\omega}_e = 0.08, q = 0.0350$), and **`D151`** (`MSA 155`, $\hat{\omega}_e = 0.05, q = 8.24 \times 10^{-3}$) are certified **Hyper-Purifying**.
  - **Disordered Poly-Acidic Tail (`158–249`) & Extreme EBF Outlier Calibration:** Because `ANP32A`'s `158–249` low-complexity acidic tail lacks globular structure, monomer `ESM2-650M` assigns weak structural preference there, flagging `41/92` (`44.6%`) tail positions (such as **`N215`**, $\hat{\omega}_e = 0.01, q = 1.35 \times 10^{-9}$) as **Hyper-Purifying** (nuclear chaperone / histone-binding constraint). Meanwhile, 3 high-EBF sites (`E2` $\hat{\omega}_e = 49.97$, $EBF_{\text{adapt}} = 60{,}492$; `N30` $EBF_{\text{adapt}} = 7{,}672$; disordered `V185` $EBF_{\text{adapt}} = 8{,}993$) drive gene-wide `ESM-BUSTED-E` ($\text{LRT} = 8.14, p = 0.00216$), illustrating why structural contact and site-level inspection remain essential alongside gene-wide p-values.

---

## Part 3: Inspecting JSON Outputs & Mapping Human PDB Coordinates to MSA Sites

### 3.1 Key JSON Fields Emitted by `hyphy3 walrus --esm` and Standalone `hyphy3 esm-*`

In **`hyphy3 walrus` (`*.CHARACTERIZE.json`)**:
- `esm_baseline`: Gene-level model fit comparing neutral `MG94` vs. `ESM-MutSel`:
  - `model_name`, `reference_mode`, `alignment_sha256`
  - `mg94_log_likelihood`, `esm_log_likelihood`, `delta_log_likelihood` ($\Delta\ln L_0$), `delta_aic`
  - `beta_0` ($\hat{\beta}_0$), `omega_0` ($\hat{\omega}_0$), `expected_omega_esm` ($\mathbb{E}[\omega_r]$)
  - `esm_omega_lrt`, `esm_omega_p_value`
  - `busted_class_omegas` (length 4 in `ESM-BUSTED-E`), `busted_class_weights`, `busted_escape_lrt`, `busted_escape_p_value`, `busted_has_positive_selection`
- `summary_counts`:
  - `sites_esm_cryptic_unmasked` (`ESM` diversifying but `MG94` non-diversifying)
  - `sites_mg94_purified_by_esm` (`MG94` diversifying absorbed by landscape-consistent `ESM` equilibrium)
  - `sites_esm_hyper_purifying` ($\hat{\omega}_e < 1$, significant excess constraint beyond `ESM-2`)
  - `sites_esm_pervasive_diversifying`, `sites_esm_episodic_diversifying`, `sites_esm_simes_fdr_significant`
- `site_atlas[i]` (0-indexed over MSA codons):
  - `esm_classification`, `esm_omega_e`, `esm_alpha`, `expected_omega_esm`
  - `esm_fel_lrt`, `esm_fel_p_value`, `esm_fel_p_diversifying`, `esm_fel_bh_q`
  - `esm_meme_lrt`, `esm_meme_p_value`, `esm_meme_bh_q`, `esm_omega_minus`, `esm_omega_plus`, `esm_weight_plus`, `esm_max_branch_ebf`
  - `esm_simes_omnibus_p`, `esm_simes_omnibus_q`
  - `esm_busted_ebf_adaptive`, `esm_busted_ebf_neutral_escape`

In **standalone `esm-busted` / `esm-fel` / `esm-meme`**:
- `esm_baseline`: Same baseline summary block (`beta_0`, `omega_0`, `delta_log_likelihood`, `delta_aic`).
- `statistical_tests`: Gene-wide LRT & p-values (for `esm-busted`) or significant site counts.
- `site_results.columns`: Columnar arrays indexed by `site` (`1..N`):
  - `esm-busted`: `ebf_adaptive`, `ebf_neutral_escape`, `posterior_adaptive`, `posterior_neutral_escape`, `expected_omega_esm`
  - `esm-fel`: `alpha`, `omega_e`, `lrt`, `p_value`, `bh_q_value`, `p_diversifying`, `bh_q_diversifying`, `classification`
  - `esm-meme`: `alpha`, `omega_minus`, `omega_plus`, `weight_plus`, `lrt`, `p_value`, `bh_q_value`, `max_branch_ebf`, `num_episodic_branches`

### 3.2 Quick Python Snippet: Querying `ISG15` Viral-Contact EBFs & Excess $\omega_e$

```python
import json

walrus = json.load(open("/tmp/mammalian_tutorial/ISG15_walrus_esm650m.json"))
gt = json.load(open("examples/esm_showcase/mammalian_pdb_viral_contacts.json"))["ISG15"]
pos2msa = gt["human_pos_to_msa_site"]

print("ISG15 dLL0 =", round(walrus["esm_baseline"]["delta_log_likelihood"], 2),
      "Cryptic unmasked =", walrus["summary_counts"]["sites_esm_cryptic_unmasked"])

for pos in [36, 37, 44, 52, 72, 78, 145, 153]:
    msa_1idx = pos2msa[str(pos)]
    rec = walrus["site_atlas"][msa_1idx - 1]
    aa = gt["human_ref_seq"][pos - 1]
    print(f"{aa}{pos} (MSA {msa_1idx}): {rec['esm_classification']:24s} "
          f"omega_e={rec['esm_omega_e']:.2f} MEME_p={rec['esm_meme_p_value']:.4g} "
          f"Simes_q={rec['esm_simes_omnibus_q']:.4g} EBF_adapt={rec['esm_busted_ebf_adaptive']:.1f}")
```
