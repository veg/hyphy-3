# ESM-2 Selection Showcase Datasets & Reproducibility Runner

This directory contains all curated alignments, phylogenetic trees, wet-lab Deep Mutational Scanning (DMS) preferences, structural PDB contact tables, and precomputed zero-shot `ESM2-650M` (`esm2_t33_650M_UR50D`) site priors accompanying **[docs/ESM_SELECTION_TUTORIAL.md](../../docs/ESM_SELECTION_TUTORIAL.md)**.

## Quick Start

Run the full showcase immediately without PyTorch or a GPU using the bundled `hyphy3_site_priors_v1` files:

```bash
cd examples/esm_showcase
./run_showcase.sh --hyphy3 ../../build/hyphy3 --threads 8
```

To re-extract zero-shot `ESM2-650M` masked-marginal log-potentials live via PyTorch (`pip install torch fair-esm`):

```bash
./run_showcase.sh --hyphy3 ../../build/hyphy3 --live-esm --esm-device auto --threads 8
```

---

## Inventory of Data Files

| File | Description | Dimensions / Format | Provenance |
| :--- | :--- | :--- | :--- |
| `influenza_np.fasta` | Influenza A Nucleoprotein (`NP`) codon MSA (100% gapless) | `274` strains $\times$ `498` codons (FASTA) | Bloom (*Mol Biol Evol* 2014; A/Aichi/2/1968 WT) |
| `influenza_np.nwk` | Maximum-likelihood codon tree for Influenza A `NP` | `274` tips (Newick) | Bloom (*Mol Biol Evol* 2014) |
| `influenza_np_bloom2014_dms_prefs.csv` | Wet-lab DMS combined `p1` amino-acid equilibrium preferences | `498` sites $\times$ `20` AAs (CSV) | Bloom (*Mol Biol Evol* 2014) |
| `influenza_np.esm650m.site_priors.json` | Zero-shot `ESM2-650M` site priors (`--esm-ref map_root`) | `498` sites (`hyphy3_site_priors_v1` JSON) | `hyphy3` + `esm2_t33_650M_UR50D` |
| `influenza_np_2iqh_dms_metadata.csv` | Structural & replicate DMS metadata (`RSA`, `DSSP`, `Neff` for `p1`/`repA`/`repB`) | `498` sites (CSV) | PDB `2IQH` Monomer C + Bloom 2014 replicates |
| `ISG15.fasta` | Mammalian `ISG15` (`P05161`) codon MSA (`165` human AAs + `76` indel cols) | `72` mammals $\times$ `241` codons (FASTA) | Mammalian ortholog curation |
| `ISG15.nwk` | Mammalian `ISG15` phylogeny | `72` tips (Newick) | WALRUS `MG94xREV` phylogeny |
| `ISG15.esm650m.site_priors.json` | Zero-shot `ESM2-650M` site priors (`--esm-ref taxon:Homo_sapiens`) | `241` sites (`165` folded, `76` gap fallback) | `scripts/generate_site_priors.py` |
| `ANP32A.fasta` | Mammalian `ANP32A` (`P39687`) codon MSA (`249` human AAs + `19` indel cols) | `72` mammals $\times$ `268` codons (FASTA) | Mammalian ortholog curation |
| `ANP32A.nwk` | Mammalian `ANP32A` phylogeny | `72` tips (Newick) | WALRUS `MG94xREV` phylogeny |
| `ANP32A.esm650m.site_priors.json` | Zero-shot `ESM2-650M` site priors (`--esm-ref taxon:Homo_sapiens`) | `268` sites (`249` folded, `19` gap fallback) | `scripts/generate_site_priors.py` |
| `mammalian_pdb_viral_contacts.json` | Atomic PDB viral contacts (`ISG15`: `3SDL`/`5TL6`; `ANP32A`: `8RN0`) + `human_pos_to_msa_site` map | Structured JSON | RCSB PDB `3SDL`, `5TL6`, `8RN0` |
| `run_showcase.sh` | Executable script reproducing all tutorial analyses | Bash CLI driver | HyPhy 3 |

## Citations & PDB Structures

- **Influenza A `NP` DMS**: Bloom JD (2014). *An experimentally determined evolutionary model dramatically improves phylogenetic fit.* Mol Biol Evol 31(8):1956–1978. Structure: **PDB `2IQH`** (Monomer C, NP oligomerization).
- **`ISG15` Viral Antagonist Complexes**: **PDB `3SDL`** (Influenza B virus `NS1B` in complex with human `ISG15`) and **PDB `5TL6`** (SARS-CoV `PLpro` bound to `ISG15`).
- **`ANP32A` Viral Polymerase Co-Factor Complex**: **PDB `8RN0`** (Influenza A virus polymerase dimer stabilizing host `ANP32A`).
