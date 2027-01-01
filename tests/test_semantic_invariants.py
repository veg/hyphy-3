import json
import math
import os
import subprocess
import sys
import tempfile
import pytest

try:
    import jsonschema
except ImportError:
    pytest.skip("jsonschema not installed", allow_module_level=True)

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
HYPHY3_BIN = os.environ.get("HYPHY3_BIN", os.path.join(REPO_ROOT, "build", "hyphy3"))
SCHEMAS_DIR = os.path.join(REPO_ROOT, "schemas", "v3")
DATA_DIR = os.path.join(REPO_ROOT, "benchmarks", "data")


def _load_schema(name):
    with open(os.path.join(SCHEMAS_DIR, name)) as f:
        return json.load(f)


def _run_cli(args, cwd):
    proc = subprocess.run([HYPHY3_BIN] + args, cwd=cwd, capture_output=True, text=True)
    assert proc.returncode == 0, f"CLI failed: {args}\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"


def _is_prob(x):
    return isinstance(x, (int, float)) and math.isfinite(x) and 0.0 <= x <= 1.0


def test_walrus_accounting_conservation_and_schema():
    if not os.path.exists(HYPHY3_BIN):
        pytest.skip("HYPHY3_BIN not found")
    schema = _load_schema("characterize.v3.schema.json")
    bglobin = os.path.join(DATA_DIR, "bglobin.nex")
    with tempfile.TemporaryDirectory() as tmp:
        out_json = os.path.join(tmp, "bglobin.walrus.json")
        _run_cli(["walrus", "-a", bglobin, "--no-spr", "--threads", "2", "--quiet", "--no-html", "-o", out_json], tmp)
        with open(out_json) as f:
            doc = json.load(f)

        jsonschema.validate(instance=doc, schema=schema)
        gw = doc["gene_wide_selection"]
        assert gw["null_log_l"] <= gw["unconstrained_log_l"] + 1e-5
        assert abs(sum(gw["omega_weights"]) - 1.0) < 1e-8
        assert 0.0 <= gw["error_sink_weight"] <= 0.05
        assert gw["lrt"] >= 0.0
        assert _is_prob(gw["p_value"])

        sites = doc["site_atlas"]
        counts = doc["summary_counts"]
        assert len(sites) == doc["alignment_and_network"]["num_codons"]
        assert sum(1 for s in sites if s["artifact_eliminated"]) == counts["false_positive_sites_eliminated"]
        assert sum(1 for s in sites if s["fdr_significant"]) == counts["sites_simes_fdr_significant"]
        assert sum(1 for s in sites if s["fdr_family"] == "diversifying") == counts["sites_simes_diversifying"]
        assert sum(1 for s in sites if s["fdr_family"] == "purifying") == counts["sites_simes_purifying"]
        assert counts["sites_pervasive_purifying"] >= counts["sites_simes_purifying"]

        for s in sites:
            assert _is_prob(s["simes_omnibus_p"]) and _is_prob(s["simes_omnibus_q"])
            assert s["simes_omnibus_p"] <= s["simes_omnibus_q"] + 1e-9
            assert _is_prob(s["purifying_p_value"]) and _is_prob(s["purifying_bh_q"])
            assert s["purifying_p_value"] <= s["purifying_bh_q"] + 1e-9
            if s["fdr_significant"]:
                assert s["simes_omnibus_q"] <= doc["analysis"]["fdr_threshold"] + 1e-9

        branches = doc["branch_profiles"]
        assert sum(1 for b in branches if b["absrel_p_value"] is not None and b["absrel_p_value"] <= 0.05) == counts["branches_episodic_diversifying"]
        assert sum(1 for b in branches if b["absrel_holm_p"] is not None and b["absrel_holm_p"] <= 0.05) == counts["branches_episodic_diversifying_holm"]
        for b in branches:
            ds = b["synonymous_subs_per_site"]
            dn = b["nonsynonymous_subs_per_site"]
            bl = b["branch_length_subs"]
            assert ds >= 0.0 and dn >= 0.0
            assert abs((ds + dn) - bl) < 1e-8
            if b["absrel_p_value"] is not None and b["absrel_holm_p"] is not None:
                assert b["absrel_p_value"] <= b["absrel_holm_p"] + 1e-9


def test_standalone_methods_schema_and_invariants():
    if not os.path.exists(HYPHY3_BIN):
        pytest.skip("HYPHY3_BIN not found")
    aln = os.path.join(DATA_DIR, "cd2_reduced.fna")
    tree = os.path.join(DATA_DIR, "cd2_reduced.nwk")
    bglobin = os.path.join(DATA_DIR, "bglobin.nex")

    runs = [
        ("fel", ["-a", aln, "-t", tree, "--threads", "2", "--no-progress"], "fel.v3.schema.json"),
        ("meme", ["-a", aln, "-t", tree, "--threads", "2", "--no-progress"], "meme.v3.schema.json"),
        ("busted", ["-a", aln, "-t", tree, "--threads", "2", "--no-progress"], "busted.v3.schema.json"),
        ("absrel", ["-a", aln, "-t", tree, "--max-rates", "2", "--threads", "2", "--no-progress"], "absrel.v3.schema.json"),
        ("prime", ["-a", aln, "-t", tree, "--threads", "2", "--no-progress"], "prime.v3.schema.json"),
        ("fubar", ["-a", aln, "-t", tree, "--threads", "2", "--no-progress"], "fubar.v3.schema.json"),
        ("slac", ["-a", aln, "-t", tree, "--samples", "0", "--no-progress"], "slac.v3.schema.json"),
        ("relax", ["-a", os.path.join(REPO_ROOT, "tests", "data", "Fig4E.nex"), "--no-progress"], "relax.v3.schema.json"),
        ("contrast-fel", ["-a", os.path.join(DATA_DIR, "cd2.fna"), "-t", os.path.join(DATA_DIR, "cd2.nwk"), "--threads", "2", "--no-progress"], "contrast_fel.v3.schema.json"),
    ]
    with tempfile.TemporaryDirectory() as tmp:
        for method, extra, schema_file in runs:
            out_json = os.path.join(tmp, f"{method}.json")
            _run_cli([method] + extra + ["-o", out_json], tmp)
            with open(out_json) as f:
                doc = json.load(f)
            jsonschema.validate(instance=doc, schema=_load_schema(schema_file))
            if method == "busted":
                gl = doc["statistical_tests"]["gene_level"]
                assert gl["statistic_value"] >= 0.0
                assert _is_prob(gl["p_value"])
                mf = doc["model_fits"]
                assert mf["constrained"]["log_likelihood"] <= mf["unconstrained"]["log_likelihood"] + 1e-5
            if method == "relax":
                gl = doc["statistical_tests"]["hypothesis_test"]
                assert gl["statistic_value"] >= 0.0
                assert _is_prob(gl["p_value"])
            if method == "absrel":
                for p in doc["branch_results"]["data"]["uncorrected_p_value"]:
                    assert _is_prob(p)
                for p, q in zip(doc["branch_results"]["data"]["uncorrected_p_value"], doc["branch_results"]["data"]["corrected_p_value"]):
                    assert p <= q + 1e-9
            if method == "contrast-fel":
                assert "pairwise_contrasts" in doc["statistical_tests"]
        # Sanity check bglobin WALRUS JSON also parses via hyphy3 report
        w_json = os.path.join(tmp, "bg.json")
        w_html = os.path.join(tmp, "bg.html")
        _run_cli(["walrus", "-a", bglobin, "--no-spr", "--threads", "2", "--quiet", "--no-html", "-o", w_json], tmp)
        _run_cli(["report", w_json, "--html", w_html], tmp)
        assert os.path.exists(w_html) and os.path.getsize(w_html) > 10000


def test_cross_target_native_vs_python_and_wasm_equivalence():
    if not os.path.exists(HYPHY3_BIN):
        pytest.skip("HYPHY3_BIN not found")
    sys.path.insert(0, os.path.join(REPO_ROOT, "python"))
    try:
        import _hyphy3 as hp
    except ImportError:
        pytest.skip("_hyphy3 Python extension not available")

    aln_path = os.path.join(DATA_DIR, "cd2_reduced.fna")
    tree_path = os.path.join(DATA_DIR, "cd2_reduced.nwk")
    with tempfile.TemporaryDirectory() as tmp:
        fel_json = os.path.join(tmp, "fel.json")
        _run_cli(["fel", "-a", aln_path, "-t", tree_path, "--threads", "2", "--no-progress", "-o", fel_json], tmp)
        with open(fel_json) as f:
            cli_doc = json.load(f)

    aln = hp.Alignment.from_fasta(aln_path)
    tree = hp.Tree.from_newick_file(tree_path)
    fel = hp.FELAnalyzer.create_and_fit(tree, aln)
    fel.run(False, False)
    py_doc = json.loads(fel.to_modern_json())
    cli_p = cli_doc["site_results"]["data"]["p_value"]
    py_p = py_doc["site_results"]["data"]["p_value"]
    assert len(cli_p) == len(py_p)
    max_dp = max(abs(a - b) for a, b in zip(cli_p, py_p))
    assert max_dp < 1e-4, f"CLI vs Python FEL p-value drift: {max_dp}"

    # Native vs pure-Eigen no-BLAS vs WASM equivalence on bglobin.nex
    bglobin = os.path.join(DATA_DIR, "bglobin.nex")
    noblas_bin = os.environ.get("HYPHY3_NOBLAS_BIN", "")
    wasm_js = os.path.join(REPO_ROOT, "web", "hyphy3_walrus.js")
    wasm_bin = os.path.join(REPO_ROOT, "web", "hyphy3_walrus.wasm")
    with tempfile.TemporaryDirectory() as tmp:
        nat_json = os.path.join(tmp, "bg_nat.json")
        _run_cli(["walrus", "-a", bglobin, "--quiet", "--no-html", "-o", nat_json], tmp)
        with open(nat_json) as f:
            nat_doc = json.load(f)
        nat_gw = nat_doc["gene_wide_selection"]

        if noblas_bin and os.path.exists(noblas_bin):
            noblas_json = os.path.join(tmp, "bg_noblas.json")
            proc = subprocess.run(
                [noblas_bin, "walrus", "-a", bglobin, "--quiet", "--no-html", "-o", noblas_json],
                cwd=tmp, capture_output=True, text=True
            )
            assert proc.returncode == 0, f"no-BLAS CLI failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            with open(noblas_json) as f:
                nb_doc = json.load(f)
            nb_gw = nb_doc["gene_wide_selection"]
            assert abs(nat_gw["null_log_l"] - nb_gw["null_log_l"]) < 1e-4, (
                f"BLAS vs no-BLAS null_log_l mismatch: {nat_gw['null_log_l']} vs {nb_gw['null_log_l']}"
            )
            assert abs(nat_gw["unconstrained_log_l"] - nb_gw["unconstrained_log_l"]) < 1e-4, (
                f"BLAS vs no-BLAS unconstrained_log_l mismatch: {nat_gw['unconstrained_log_l']} vs {nb_gw['unconstrained_log_l']}"
            )
            assert abs(nat_gw["lrt"] - nb_gw["lrt"]) < 1e-4, (
                f"BLAS vs no-BLAS lrt mismatch: {nat_gw['lrt']} vs {nb_gw['lrt']}"
            )
            assert abs(nat_gw["p_value"] - nb_gw["p_value"]) < 1e-4, (
                f"BLAS vs no-BLAS p_value mismatch: {nat_gw['p_value']} vs {nb_gw['p_value']}"
            )
            assert nat_doc["summary_counts"] == nb_doc["summary_counts"], (
                f"BLAS vs no-BLAS summary_counts mismatch: {nat_doc['summary_counts']} vs {nb_doc['summary_counts']}"
            )

        if os.path.exists(wasm_js) and os.path.exists(wasm_bin):
            wasm_json_path = os.path.join(tmp, "bg_wasm.json")
            node_script = (
                "const fs=require('fs');"
                "const create=require(process.argv[1]);"
                "(async()=>{"
                "const m=await create({wasmBinary:fs.readFileSync(process.argv[2])});"
                "const seq=fs.readFileSync(process.argv[3],'utf8');"
                "m.ccall('walrus_ping_run','string',['string','string','string','number'],[seq,'bglobin.nex','Universal',0]);"
                "const err=m.ccall('walrus_get_last_error','string',[],[]);"
                "if(err){console.error(err);process.exit(1);}"
                "fs.writeFileSync(process.argv[4],m.ccall('walrus_get_last_json','string',[],[]));"
                "})();"
            )
            proc = subprocess.run(["node", "-e", node_script, wasm_js, wasm_bin, bglobin, wasm_json_path], capture_output=True, text=True)
            if proc.returncode == 0 and os.path.exists(wasm_json_path) and os.path.getsize(wasm_json_path) > 0:
                with open(wasm_json_path) as f:
                    wasm_doc = json.load(f)
                wasm_gw = wasm_doc["gene_wide_selection"]
                assert abs(nat_gw["null_log_l"] - wasm_gw["null_log_l"]) < 1e-3, (
                    f"Native vs WASM null_log_l mismatch: {nat_gw['null_log_l']} vs {wasm_gw['null_log_l']}"
                )
                assert abs(nat_gw["unconstrained_log_l"] - wasm_gw["unconstrained_log_l"]) < 1e-3, (
                    f"Native vs WASM unconstrained_log_l mismatch: {nat_gw['unconstrained_log_l']} vs {wasm_gw['unconstrained_log_l']}"
                )
                assert nat_gw["has_positive_selection"] == wasm_gw["has_positive_selection"]
                assert nat_doc["summary_counts"]["sites_simes_fdr_significant"] == wasm_doc["summary_counts"]["sites_simes_fdr_significant"], (
                    f"Native vs WASM FDR site count mismatch: {nat_doc['summary_counts']['sites_simes_fdr_significant']} vs {wasm_doc['summary_counts']['sites_simes_fdr_significant']}"
                )
            else:
                pytest.fail(f"WASM execution failed: {proc.stderr}")
