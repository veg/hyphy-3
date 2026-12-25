import os
import sys
import json
import subprocess
import tempfile
import pytest

try:
    import jsonschema
except ImportError:
    pytest.skip("jsonschema not installed", allow_module_level=True)

# Add python binding path
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "python")))
import _hyphy3 as hp

def test_fel_modern_and_legacy_json_schema():
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    aln_path = os.path.join(repo_root, "benchmarks", "data", "cd2.fna")
    tree_path = os.path.join(repo_root, "benchmarks", "data", "cd2_fitted.nwk")
    schema_path = os.path.join(repo_root, "schemas", "v3", "fel.v3.schema.json")

    assert os.path.exists(aln_path), f"Missing alignment: {aln_path}"
    assert os.path.exists(tree_path), f"Missing tree: {tree_path}"
    assert os.path.exists(schema_path), f"Missing schema: {schema_path}"

    with open(schema_path) as sf:
        schema = json.load(sf)

    aln = hp.Alignment.from_fasta(aln_path)
    tree = hp.Tree.from_newick_file(tree_path)

    fel = hp.FELAnalyzer(tree, aln)
    fel.run(False, False)

    # 1. Test Modern JSON (v3.0)
    modern_json_str = fel.to_modern_json()
    modern = json.loads(modern_json_str)

    # Validate against formal JSON Schema
    jsonschema.validate(instance=modern, schema=schema)

    # Check key versioning and structure
    assert modern["$schema"] == "https://raw.githubusercontent.com/veg/hyphy-3/main/schemas/v3/fel.v3.schema.json"
    assert modern["schema_version"] == "3.0.0"
    assert modern["analysis"]["id"] == "fel"
    assert modern["software"]["name"] == "hyphy"
    assert modern["software"]["version"] == "3.0.0"
    assert len(modern["dataset"]["taxa"]) == 10
    assert modern["dataset"]["codon_sites"] == 187

    # Check columnar site results
    site_data = modern["site_results"]["data"]
    assert len(site_data["site"]) == 187
    assert len(site_data["alpha"]) == 187
    assert len(site_data["beta"]) == 187
    assert len(site_data["lrt"]) == 187
    assert len(site_data["p_value"]) == 187
    assert len(site_data["classification"]) == 187

    # 2. Test Legacy JSON Backward Compatibility
    legacy_json_str = fel.to_legacy_json()
    legacy = json.loads(legacy_json_str)

    assert "MLE" in legacy
    assert "headers" in legacy["MLE"]
    assert "content" in legacy["MLE"]
    assert "0" in legacy["MLE"]["content"]
    assert len(legacy["MLE"]["content"]["0"]) == 187
    assert "branch attributes" in legacy
    assert "fits" in legacy
    assert "input" in legacy

    # 3. Test Parity between Modern Columnar and Legacy Array-of-Arrays
    for i in range(187):
        leg_row = legacy["MLE"]["content"]["0"][i]
        assert abs(site_data["alpha"][i] - leg_row[0]) < 1e-9
        assert abs(site_data["beta"][i] - leg_row[1]) < 1e-9
        assert abs(site_data["alpha_null"][i] - leg_row[2]) < 1e-9
        assert abs(site_data["lrt"][i] - leg_row[3]) < 1e-9
        assert abs(site_data["p_value"][i] - leg_row[4]) < 1e-9

    print("FEL Modern & Legacy JSON Schema tests passed successfully!")

def test_meme_modern_and_legacy_json_schema():
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    aln_path = os.path.join(repo_root, "benchmarks", "data", "cd2.fna")
    tree_path = os.path.join(repo_root, "benchmarks", "data", "cd2_fitted.nwk")
    schema_path = os.path.join(repo_root, "schemas", "v3", "meme.v3.schema.json")

    assert os.path.exists(schema_path), f"Missing schema: {schema_path}"
    with open(schema_path) as sf:
        schema = json.load(sf)

    aln = hp.Alignment.from_fasta(aln_path)
    tree = hp.Tree.from_newick_file(tree_path)

    meme = hp.MEMEAnalyzer(tree, aln, hp.MG94Parameters())
    meme.run(False, False)

    # 1. Modern JSON
    modern = json.loads(meme.to_modern_json())
    jsonschema.validate(instance=modern, schema=schema)
    assert modern["schema_version"] == "3.0.0"
    assert modern["analysis"]["id"] == "meme"
    assert len(modern["site_results"]["data"]["site"]) == 187
    assert len(modern["site_results"]["data"]["beta_plus"]) == 187

    # 2. Legacy JSON
    legacy = json.loads(meme.to_legacy_json())
    assert "MLE" in legacy
    assert "0" in legacy["MLE"]["content"]
    assert len(legacy["MLE"]["content"]["0"]) == 187

    # 3. Parity
    for i in range(187):
        assert abs(modern["site_results"]["data"]["alpha"][i] - legacy["MLE"]["content"]["0"][i][0]) < 1e-9
        assert abs(modern["site_results"]["data"]["beta1"][i] - legacy["MLE"]["content"]["0"][i][1]) < 1e-9
        assert abs(modern["site_results"]["data"]["p1"][i] - legacy["MLE"]["content"]["0"][i][2]) < 1e-9
        assert abs(modern["site_results"]["data"]["beta_plus"][i] - legacy["MLE"]["content"]["0"][i][3]) < 1e-9
        assert abs(modern["site_results"]["data"]["p_plus"][i] - legacy["MLE"]["content"]["0"][i][4]) < 1e-9
        assert abs(modern["site_results"]["data"]["lrt"][i] - legacy["MLE"]["content"]["0"][i][5]) < 1e-9
        assert abs(modern["site_results"]["data"]["p_value"][i] - legacy["MLE"]["content"]["0"][i][6]) < 1e-9

    print("MEME Modern & Legacy JSON Schema tests passed successfully!")

def test_busted_modern_and_legacy_json_schema():
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    aln_path = os.path.join(repo_root, "benchmarks", "data", "cd2.fna")
    tree_path = os.path.join(repo_root, "benchmarks", "data", "cd2.nwk")
    schema_path = os.path.join(repo_root, "schemas", "v3", "busted.v3.schema.json")

    assert os.path.exists(schema_path), f"Missing schema: {schema_path}"
    with open(schema_path) as sf:
        schema = json.load(sf)

    aln = hp.Alignment.from_fasta(aln_path)
    tree = hp.Tree.from_newick_file(tree_path)

    busted = hp.BUSTEDAnalyzer.create_and_fit(tree, aln)
    res = busted.run()

    # 1. Modern JSON
    modern = json.loads(busted.to_modern_json(res))
    jsonschema.validate(instance=modern, schema=schema)
    assert modern["schema_version"] == "3.0.0"
    assert modern["analysis"]["id"] == "busted"
    assert len(modern["site_results"]["data"]["site"]) == 187
    assert len(modern["site_results"]["data"]["evidence_ratio"]) == 187

    # 2. Legacy JSON
    legacy = json.loads(busted.to_legacy_json(res))
    assert "test results" in legacy
    assert "Evidence Ratios" in legacy
    assert "fits" in legacy

    # 3. Parity
    assert abs(modern["statistical_tests"]["gene_level"]["statistic_value"] - legacy["test results"]["LRT"]) < 1e-9
    assert abs(modern["statistical_tests"]["gene_level"]["p_value"] - legacy["test results"]["p-value"]) < 1e-9
    for i in range(187):
        assert abs(modern["site_results"]["data"]["evidence_ratio"][i] - legacy["Evidence Ratios"]["optimized null"][0][i]) < 1e-9
        assert abs(modern["site_results"]["data"]["unconstrained_log_l"][i] - legacy["Site Log Likelihood"]["unconstrained"][0][i]) < 1e-9
        assert abs(modern["site_results"]["data"]["constrained_log_l"][i] - legacy["Site Log Likelihood"]["constrained"][0][i]) < 1e-9

    print("BUSTED Modern & Legacy JSON Schema tests passed successfully!")

def test_absrel_modern_and_legacy_json_schema():
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    aln_path = os.path.join(repo_root, "benchmarks", "data", "cd2.fna")
    tree_path = os.path.join(repo_root, "benchmarks", "data", "cd2.nwk")
    schema_path = os.path.join(repo_root, "schemas", "v3", "absrel.v3.schema.json")

    assert os.path.exists(schema_path), f"Missing schema: {schema_path}"
    with open(schema_path) as sf:
        schema = json.load(sf)

    aln = hp.Alignment.from_fasta(aln_path)
    tree = hp.Tree.from_newick_file(tree_path)

    settings = hp.ABSRELSettings()
    settings.max_rate_classes = 1
    settings.p_threshold = 0.05

    absrel = hp.ABSRELAnalyzer.create(tree, aln, settings)
    res = absrel.run()

    # 1. Modern JSON
    modern = json.loads(res.to_modern_json(tree, aln))
    jsonschema.validate(instance=modern, schema=schema)
    assert modern["schema_version"] == "3.0.0"
    assert modern["analysis"]["id"] == "absrel"
    assert len(modern["branch_results"]["data"]["branch"]) == len(res.tested_branches)

    # 2. Legacy JSON
    legacy = json.loads(res.to_legacy_json(tree, aln))
    assert "test results" in legacy
    assert "fits" in legacy
    assert "branch attributes" in legacy

    # 3. Parity
    assert abs(modern["model_fits"]["baseline_mg94"]["log_likelihood"] - legacy["fits"]["Baseline MG94xREV"]["Log Likelihood"]) < 1e-9
    assert abs(modern["model_fits"]["full_adaptive"]["log_likelihood"] - legacy["fits"]["Full adaptive model"]["Log Likelihood"]) < 1e-9

    print("aBSREL Modern & Legacy JSON Schema tests passed successfully!")

def test_relax_modern_and_legacy_json_schema():
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    candidates = [
        os.path.join(repo_root, "..", "hyphy", "tests", "data", "Fig4E.nex"),
        os.path.join(repo_root, "tests", "data", "Fig4E.nex"),
    ]
    aln_path = next((p for p in candidates if os.path.exists(p)), candidates[0])
    schema_path = os.path.join(repo_root, "schemas", "v3", "relax.v3.schema.json")

    assert os.path.exists(schema_path), f"Missing schema: {schema_path}"
    with open(schema_path) as sf:
        schema = json.load(sf)

    aln = hp.Alignment.load(aln_path)
    tree = hp.Tree.from_newick(aln.embedded_tree_newick)

    settings = hp.RELAXSettings()
    settings.refine_branch_lengths = False

    relax = hp.RELAXAnalyzer.create(tree, aln, settings)
    res = relax.run()

    # 1. Modern JSON
    modern = json.loads(res.to_modern_json(tree, aln))
    jsonschema.validate(instance=modern, schema=schema)
    assert modern["schema_version"] == "3.0.0"
    assert modern["analysis"]["id"] == "relax"
    assert "hypothesis_test" in modern["statistical_tests"]
    assert "k_parameter" in modern["statistical_tests"]["hypothesis_test"]

    # 2. Legacy JSON
    legacy = json.loads(res.to_legacy_json(tree, aln))
    assert "test results" in legacy
    assert "fits" in legacy
    assert "branch attributes" in legacy

    # 3. Parity
    assert abs(modern["statistical_tests"]["hypothesis_test"]["statistic_value"] - legacy["test results"]["LRT"]) < 1e-9
    assert abs(modern["statistical_tests"]["hypothesis_test"]["p_value"] - legacy["test results"]["p-value"]) < 1e-9
    assert abs(modern["statistical_tests"]["hypothesis_test"]["k_parameter"] - legacy["test results"]["relaxation or intensification parameter"]) < 1e-9

    print("RELAX Modern & Legacy JSON Schema tests passed successfully!")

def test_fel_branch_subset_json_schema():
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    aln_path = os.path.join(repo_root, "benchmarks", "data", "cd2.fna")
    tree_path = os.path.join(repo_root, "benchmarks", "data", "cd2_fitted.nwk")
    schema_path = os.path.join(repo_root, "schemas", "v3", "fel.v3.schema.json")

    assert os.path.exists(aln_path), f"Missing alignment: {aln_path}"
    assert os.path.exists(tree_path), f"Missing tree: {tree_path}"
    assert os.path.exists(schema_path), f"Missing schema: {schema_path}"

    with open(schema_path) as sf:
        schema = json.load(sf)

    aln = hp.Alignment.from_fasta(aln_path)
    tree = hp.Tree.from_newick_file(tree_path)

    settings = hp.FELSettings()
    settings.test_branches = "Leaves"

    fel = hp.FELAnalyzer(tree, aln, hp.MG94Parameters(), settings)
    assert fel.num_tested == 10
    assert fel.num_background == 6
    fel.run(False, False)

    # 1. Test Modern JSON
    modern = json.loads(fel.to_modern_json())
    jsonschema.validate(instance=modern, schema=schema)
    assert modern["analysis"]["settings"]["test_branches"] == "Leaves"
    assert "beta_background" in modern["site_results"]["data"]
    assert modern["statistical_tests"]["site_level_summary"]["tested_branches_count"] == 10
    assert modern["statistical_tests"]["site_level_summary"]["background_branches_count"] == 6

    # 2. Test Legacy JSON
    legacy = json.loads(fel.to_legacy_json())
    assert "tested" in legacy
    assert "0" in legacy["tested"]
    assert len(legacy["tested"]["0"]) == 16
    assert "non-synonymous/synonymous rate ratio for *background*" in legacy["fits"]["Global MG94xREV"]["Rate Distributions"]

    print("FEL Branch Subset Modern & Legacy JSON Schema tests passed successfully!")

def test_fubar_modern_and_legacy_json_schema():
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    aln_path = os.path.join(repo_root, "benchmarks", "data", "cd2.fna")
    if not os.path.exists(aln_path):
        aln_path = os.path.join(repo_root, "benchmarks", "data", "cd2.fna")
    tree_path = os.path.join(repo_root, "benchmarks", "data", "cd2.nwk")
    if not os.path.exists(tree_path):
        tree_path = os.path.join(repo_root, "benchmarks", "data", "cd2.nwk")
    schema_path = os.path.join(repo_root, "schemas", "v3", "fubar.v3.schema.json")

    assert os.path.exists(aln_path), f"Missing alignment: {aln_path}"
    assert os.path.exists(tree_path), f"Missing tree: {tree_path}"
    assert os.path.exists(schema_path), f"Missing schema: {schema_path}"

    with open(schema_path) as sf:
        schema = json.load(sf)

    aln = hp.Alignment.from_fasta(aln_path)
    tree = hp.Tree.from_newick_file(tree_path)

    settings = hp.FUBARSettings()
    settings.grid_points = 20
    settings.method = hp.FUBARMethod.VariationalBayes
    settings.concentration = 0.5
    settings.posterior_threshold = 0.90

    fubar = hp.FUBARAnalyzer.create_and_fit(tree, aln, settings)
    result = fubar.run(False)

    # 1. Test Modern JSON
    modern_json_str = fubar.to_modern_json(result)
    modern = json.loads(modern_json_str)

    jsonschema.validate(instance=modern, schema=schema)
    assert modern["$schema"] == "https://raw.githubusercontent.com/veg/hyphy-3/main/schemas/v3/fubar.v3.schema.json"
    assert modern["schema_version"] == "3.0.0"
    assert modern["analysis"]["id"] == "fubar"
    assert modern["dataset"]["codon_sites"] == 187
    assert len(modern["site_results"]["data"]["site"]) == 187
    assert modern["summary"]["positive_sites_count"] == 13

    # 2. Test Legacy JSON
    legacy_json_str = fubar.to_legacy_json(result)
    legacy = json.loads(legacy_json_str)

    assert "MLE" in legacy
    assert "headers" in legacy["MLE"]
    assert "content" in legacy["MLE"]
    assert "0" in legacy["MLE"]["content"]
    assert len(legacy["MLE"]["content"]["0"]) == 187
    assert "grid" in legacy
    assert len(legacy["grid"]) == 400
    assert "posterior" in legacy

    print("FUBAR Modern & Legacy JSON Schema tests passed successfully!")

def test_prime_modern_and_legacy_json_schema():
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    aln_path = os.path.join(repo_root, "benchmarks", "data", "cd2.fna")
    tree_path = os.path.join(repo_root, "benchmarks", "data", "cd2_fitted.nwk")
    schema_path = os.path.join(repo_root, "schemas", "v3", "prime.v3.schema.json")

    assert os.path.exists(aln_path), f"Missing alignment: {aln_path}"
    assert os.path.exists(tree_path), f"Missing tree: {tree_path}"
    assert os.path.exists(schema_path), f"Missing schema: {schema_path}"

    with open(schema_path) as sf:
        schema = json.load(sf)

    aln = hp.Alignment.from_fasta(aln_path)
    tree = hp.Tree.from_newick_file(tree_path)

    settings = hp.PRIMESettings()
    settings.property_set = "5PROP"
    settings.shrinkage_lambda = 0.5
    settings.fit_global = False

    prime_analyzer = hp.PRIMEAnalyzer.create_and_fit(tree, aln, settings)
    result = prime_analyzer.run(False, False)

    # 1. Test Modern JSON
    modern_json_str = result.to_modern_json(tree, aln, "hyphy3 prime", aln_path)
    modern = json.loads(modern_json_str)

    jsonschema.validate(instance=modern, schema=schema)
    assert modern["$schema"] == "https://raw.githubusercontent.com/veg/hyphy-3/main/schemas/v3/prime.v3.schema.json"
    assert modern["schema_version"] == "3.0.0"
    assert modern["analysis"]["id"] == "prime"
    assert modern["dataset"]["codon_sites"] == 187
    assert len(modern["site_results"]["data"]["site"]) == 187
    assert len(modern["properties"]) == 5

    # 2. Test Legacy JSON
    legacy_json_str = result.to_legacy_json(tree, aln, aln_path)
    legacy = json.loads(legacy_json_str)

    assert "MLE" in legacy
    assert "headers" in legacy["MLE"]
    assert "content" in legacy["MLE"]
    assert "0" in legacy["MLE"]["content"]
    assert len(legacy["MLE"]["content"]["0"]) == 187
    assert "test results" in legacy

    print("PRIME Modern & Legacy JSON Schema tests passed successfully!")

def test_gard_modern_and_legacy_json_schema():
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    aln_path = os.path.join(repo_root, "tests", "data", "adh.nex")
    schema_path = os.path.join(repo_root, "schemas", "v3", "gard.v3.schema.json")

    assert os.path.exists(aln_path), f"Missing alignment: {aln_path}"
    assert os.path.exists(schema_path), f"Missing schema: {schema_path}"

    with open(schema_path) as sf:
        schema = json.load(sf)

    aln = hp.Alignment.load_nucleotide(aln_path)
    assert aln.num_taxa == 23
    assert aln.num_nucleotides == 762

    settings = hp.GARDSettings()
    settings.input_file = aln_path
    settings.run_mode = "Faster"
    settings.max_breakpoints = 2
    settings.quiet = True

    analyzer = hp.GARDAnalyzer(aln, settings)
    result = analyzer.run()

    # 1. Test Modern JSON
    modern_json_str = result.to_modern_json()
    modern = json.loads(modern_json_str)

    jsonschema.validate(instance=modern, schema=schema)
    assert modern["$schema"] == "https://raw.githubusercontent.com/veg/hyphy-3/main/schemas/v3/gard.v3.schema.json"
    assert modern["schema_version"] == "3.0.0"
    assert modern["analysis"]["id"] == "gard"
    assert modern["dataset"]["taxa_count"] == 23
    assert modern["dataset"]["sites_count"] == 762
    assert len(modern["model_selection"]["best_model_breakpoints"]) >= 1
    assert modern["topology_test"]["topological_incongruence_supported"] is True

    # 2. Test Legacy JSON
    legacy_json_str = result.to_legacy_json()
    legacy = json.loads(legacy_json_str)

    assert "baselineScore" in legacy
    assert "bestModelAICc" in legacy
    assert "breakpointData" in legacy
    assert "trees" in legacy
    assert "improvements" in legacy
    assert "singleTreeAICc" in legacy
    assert "siteBreakPointSupport" in legacy
    assert len(legacy["breakpointData"]) >= 2

    print("GARD Modern & Legacy JSON Schema tests passed successfully!")

def test_slac_modern_and_legacy_json_schema():
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    aln_path = os.path.join(repo_root, "benchmarks", "data", "cd2.fna")
    if not os.path.exists(aln_path):
        aln_path = os.path.join(repo_root, "benchmarks", "data", "cd2.fna")
    tree_path = os.path.join(repo_root, "benchmarks", "data", "cd2_fitted.nwk")
    if not os.path.exists(tree_path):
        tree_path = os.path.join(repo_root, "benchmarks", "data", "cd2.nwk")
    schema_path = os.path.join(repo_root, "schemas", "v3", "slac.v3.schema.json")

    assert os.path.exists(aln_path), f"Missing alignment: {aln_path}"
    assert os.path.exists(tree_path), f"Missing tree: {tree_path}"
    assert os.path.exists(schema_path), f"Missing schema: {schema_path}"

    with open(schema_path) as sf:
        schema = json.load(sf)

    aln = hp.Alignment.from_fasta(aln_path)
    tree = hp.Tree.from_newick_file(tree_path)

    settings = hp.SLACSettings()
    settings.samples = 20
    settings.p_value_threshold = 0.1
    settings.full_model = False

    slac = hp.SLACAnalyzer.create_and_fit(tree, aln, settings)
    result = slac.run(False, False)

    # 1. Test Modern JSON
    modern_json_str = result.to_modern_json(aln_path, tree_path)
    modern = json.loads(modern_json_str)

    jsonschema.validate(instance=modern, schema=schema)
    assert modern["$schema"] == "https://raw.githubusercontent.com/veg/hyphy-3/main/schemas/v3/slac.v3.schema.json"
    assert modern["schema_version"] == "3.0.0"
    assert modern["analysis"]["id"] == "slac"
    assert modern["software"]["name"] == "hyphy"
    assert modern["dataset"]["codon_sites"] == 187
    assert len(modern["site_results"]["data"]["site"]) == 187
    assert len(modern["site_results"]["data"]["ES"]) == 187
    assert len(modern["site_results"]["data"]["S"]) == 187
    assert len(modern["site_results"]["data"]["p_positive"]) == 187

    # 2. Test Legacy JSON
    legacy_json_str = result.to_legacy_json(aln_path, tree_path)
    legacy = json.loads(legacy_json_str)

    assert "MLE" in legacy
    assert "headers" in legacy["MLE"]
    assert len(legacy["MLE"]["headers"]) == 11
    assert "content" in legacy["MLE"]
    assert "0" in legacy["MLE"]["content"]
    assert "by-site" in legacy["MLE"]["content"]["0"]
    assert "RESOLVED" in legacy["MLE"]["content"]["0"]["by-site"]
    assert "AVERAGED" in legacy["MLE"]["content"]["0"]["by-site"]
    assert len(legacy["MLE"]["content"]["0"]["by-site"]["RESOLVED"]) == 187
    assert "by-branch" in legacy["MLE"]["content"]["0"]
    assert "branch attributes" in legacy
    assert "fits" in legacy
    assert "sample-median" in legacy

    # 3. Check Numerical Parity between Modern Columnar and Legacy Array-of-Arrays
    site_data = modern["site_results"]["data"]
    for i in range(187):
        leg_row = legacy["MLE"]["content"]["0"]["by-site"]["RESOLVED"][i]
        assert abs(site_data["ES"][i] - leg_row[0]) < 1e-9
        assert abs(site_data["EN"][i] - leg_row[1]) < 1e-9
        assert abs(site_data["S"][i] - leg_row[2]) < 1e-9
        assert abs(site_data["N"][i] - leg_row[3]) < 1e-9
        assert abs(site_data["P_S"][i] - leg_row[4]) < 1e-9
        assert abs(site_data["p_positive"][i] - leg_row[8]) < 1e-9
        assert abs(site_data["p_negative"][i] - leg_row[9]) < 1e-9

    print("SLAC Modern & Legacy JSON Schema tests passed successfully!")

def test_dfel_json_schema():
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    json_path = os.path.join(repo_root, "tests", "data", "adh.nex.dFEL.json")
    schema_path = os.path.join(repo_root, "schemas", "v3", "dfel.v3.schema.json")

    assert os.path.exists(json_path), f"Missing dFEL json: {json_path}"
    assert os.path.exists(schema_path), f"Missing schema: {schema_path}"

    with open(schema_path) as sf:
        schema = json.load(sf)

    with open(json_path) as jf:
        instance = json.load(jf)

    jsonschema.validate(instance=instance, schema=schema)
    assert instance["analysis"]["id"] == "dfel"
    assert instance["compositional_heterogeneity"]["is_heterogeneous"] is True
    assert len(instance["root_selection"]["candidates"]) > 0
    assert len(instance["site_results"]["data"]["site"]) == 254
    print("dFEL Modern JSON Schema validation passed successfully!")

def test_ohmic_modern_and_legacy_json_schema():
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    aln_path = os.path.join(repo_root, "tests", "data", "adh.nex")
    schema_path = os.path.join(repo_root, "schemas", "v3", "ohmic.v3.schema.json")

    assert os.path.exists(aln_path), f"Missing alignment: {aln_path}"
    assert os.path.exists(schema_path), f"Missing schema: {schema_path}"

    with open(schema_path) as sf:
        schema = json.load(sf)

    aln = hp.Alignment.load_nucleotide(aln_path)

    settings = hp.OhmicAnalysisSettings()
    settings.input_file = aln_path
    settings.quiet = True

    analyzer = hp.OhmicAnalyzer(aln, settings)
    result = analyzer.run()

    # 1. Modern JSON
    modern = json.loads(result.to_modern_json(aln_path))
    jsonschema.validate(instance=modern, schema=schema)
    assert modern["$schema"] == "https://raw.githubusercontent.com/veg/hyphy-3/main/schemas/v3/ohmic.v3.schema.json"
    assert modern["schema_version"] == "3.0.0"
    assert modern["analysis"]["id"] == "ohmic"
    assert modern["software"]["name"] == "hyphy"
    assert modern["dataset"]["taxa_count"] == 23
    assert modern["dataset"]["sites_count"] == 762
    assert modern["electrical_network"]["num_bridges"] == len(modern["wheatstone_bridges"])
    assert modern["fits"]["ohmic_network"]["delta_log_likelihood"] >= -1e-9

    # 2. Legacy JSON carries the compatibility input block
    legacy = json.loads(result.to_legacy_json(aln_path))
    assert "input" in legacy
    assert legacy["input"]["number of sequences"] == 23

    print("Ohmic Modern & Legacy JSON Schema tests passed successfully!")

def test_forecast_modern_json_schema_and_numpy():
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    aln_path = os.path.join(repo_root, "benchmarks", "data", "cd2.fna")
    tree_path = os.path.join(repo_root, "benchmarks", "data", "cd2.nwk")
    schema_path = os.path.join(repo_root, "schemas", "v3", "forecast.v3.schema.json")

    assert os.path.exists(schema_path), f"Missing schema: {schema_path}"
    with open(schema_path) as sf:
        schema = json.load(sf)

    aln = hp.Alignment.from_fasta(aln_path)
    tree = hp.Tree.from_newick_file(tree_path)

    import numpy as np

    default_settings = hp.ForecastSettings()
    assert default_settings.syn_model == "None"
    assert default_settings.ancestral_weighting == "residence_time"
    assert default_settings.compress_identical_tips is True
    assert default_settings.mode == "auto"

    settings = hp.ForecastSettings()
    settings.branches = "Internal"
    settings.property_set = "3PROP"
    settings.shrinkage_prior = "global"
    settings.syn_model = "SynREV"
    settings.horizon = 0.05

    analyzer = hp.ForecastAnalyzer(tree, aln, settings)
    res = analyzer.run(False, False)

    assert res.effective_mode == "exact"
    assert res.effective_ancestral_weighting == "residence_time"
    assert res.original_taxa_count == 10
    assert res.compressed_taxa_count == 10

    assert res.aa_dms_matrix.shape == (187, 20)
    assert res.aa_stationary_matrix.shape == (187, 20)
    assert res.ancestral_aa_matrix.shape == (187, 20)
    assert res.codon_rate_matrix.shape == (187, 61)
    assert res.codon_log_prob_matrix.shape == (187, 61)

    aa_horizon = res.aa_horizon_prob_matrix()
    assert aa_horizon.shape == (187, 20)
    assert np.allclose(aa_horizon.sum(axis=1), 1.0, atol=1e-10)
    assert np.all(np.isfinite(aa_horizon))

    modern = json.loads(res.to_modern_json(analyzer.tree, aln, aln_path))
    jsonschema.validate(instance=modern, schema=schema)
    assert modern["schema_version"] == "3.0.0"
    assert modern["analysis"]["id"] == "forecast"
    assert modern["analysis"]["settings"]["effective_mode"] == "exact"
    assert modern["analysis"]["settings"]["ancestral_weighting"] == "residence_time"
    assert modern["dataset"]["original_taxa_count"] == 10
    assert modern["dataset"]["compressed_taxa_count"] == 10
    assert modern["site_results"]["row_count"] == 187
    print("FORECAST Modern JSON Schema & NumPy tensor tests passed successfully!")

def test_hierarchical_squint_bindings_and_schemas():
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    squint_dir = os.path.join(repo_root, "tests", "data", "squint")
    fel_schema_path = os.path.join(repo_root, "schemas", "v3", "fel.v3.schema.json")
    char_schema_path = os.path.join(repo_root, "schemas", "v3", "characterize.v3.schema.json")
    hyphy3_bin = os.environ.get("HYPHY3_BIN", os.path.join(repo_root, "build", "hyphy3"))

    assert os.path.exists(fel_schema_path), f"Missing schema: {fel_schema_path}"
    assert os.path.exists(char_schema_path), f"Missing schema: {char_schema_path}"
    assert os.path.exists(hyphy3_bin), f"Missing CLI binary: {hyphy3_bin}"

    with open(fel_schema_path) as sf:
        fel_schema = json.load(sf)
    with open(char_schema_path) as cf:
        char_schema = json.load(cf)

    # 1. Python nanobind checks on SQUINT fixtures
    cd2_hnex = os.path.join(squint_dir, "cd2.hnex")
    cd2_hdb = os.path.join(squint_dir, "cd2.hdb")
    kringle_hnex = os.path.join(squint_dir, "kringle.hnex")
    gjd2_hnex = os.path.join(squint_dir, "gjd2_bubble.hnex")
    mixed_hnex = os.path.join(squint_dir, "mixed_k7.hnex")
    lenti_hnex = os.path.join(squint_dir, "lentivirus_vpx_vpu.hnex")

    arch_cd2 = hp.HierarchicalArchive.load(cd2_hnex)
    assert arch_cd2.num_components() == 1
    assert arch_cd2.mode == hp.SquintMode.Codon
    comp0 = json.loads(arch_cd2.component_summary(0))
    assert comp0["num_taxa"] == 10
    assert comp0["num_global_fine_cols"] == 179
    assert comp0["num_clade_local_cols"] == 20

    arch_cd2_hdb = hp.HierarchicalArchive.load(cd2_hdb)
    assert arch_cd2_hdb.num_components() == 1
    comp0_hdb = json.loads(arch_cd2_hdb.component_summary(0))
    assert comp0_hdb["num_columns"] == comp0["num_columns"]

    aln_from_hnex = hp.Alignment.from_hnex(cd2_hnex)
    assert aln_from_hnex.num_taxa == 10
    assert len(aln_from_hnex.site_homology_posteriors) == aln_from_hnex.num_sites

    arch_kringle = hp.HierarchicalArchive.load(kringle_hnex)
    fs_list = arch_kringle.frameshifts(0)
    assert any(fs.seq_name == "fa12_human" and fs.phase_shift == 2 and fs.nt_pos == 105 for fs in fs_list)

    arch_gjd2 = hp.HierarchicalArchive.load(gjd2_hnex)
    assert arch_gjd2.mode == hp.SquintMode.Protein
    bubs = json.loads(arch_gjd2.analyze_bubbles_json(0))
    assert isinstance(bubs, list) and len(bubs) >= 1
    assert bubs[0]["left_clade_size"] == 10 and bubs[0]["right_clade_size"] == 8
    feat_map = bubs[0]["feature_tests"]
    assert feat_map["length_tokens"]["mann_whitney_p"] < 0.05
    assert feat_map["gpc_disorder_fraction"]["mann_whitney_p"] < 0.05

    arch_mixed = hp.HierarchicalArchive.load(mixed_hnex)
    assert arch_mixed.num_components() == 7

    # 2. CLI JSON Schema validation for FEL (.hnex: cd2, lentivirus --weight-homology, mixed_k7 K=7)
    with tempfile.TemporaryDirectory() as tmpdir:
        cd2_fel_out = os.path.join(tmpdir, "cd2.FEL.json")
        r1 = subprocess.run(
            [hyphy3_bin, "fel", "--alignment", cd2_hnex, "--quick", "--no-progress", "--output", cd2_fel_out],
            capture_output=True, text=True, check=True
        )
        assert r1.returncode == 0
        with open(cd2_fel_out) as f:
            cd2_fel = json.load(f)
        jsonschema.validate(instance=cd2_fel, schema=fel_schema)
        assert "hierarchical" in cd2_fel
        assert "partitions" in cd2_fel["dataset"]
        assert "homology_posterior" in cd2_fel["site_results"]["data"]

        lenti_fel_out = os.path.join(tmpdir, "lenti.FEL.json")
        r2 = subprocess.run(
            [hyphy3_bin, "fel", "--alignment", lenti_hnex, "--weight-homology", "--quick", "--no-progress", "--output", lenti_fel_out],
            capture_output=True, text=True, check=True
        )
        assert r2.returncode == 0
        with open(lenti_fel_out) as f:
            lenti_fel = json.load(f)
        jsonschema.validate(instance=lenti_fel, schema=fel_schema)
        assert "hierarchical" in lenti_fel
        assert "partitions" in lenti_fel["dataset"]
        assert "homology_posterior" in lenti_fel["site_results"]["data"]

        k7_fel_out = os.path.join(tmpdir, "mixed_k7.FEL.json")
        r3 = subprocess.run(
            [hyphy3_bin, "fel", "--alignment", mixed_hnex, "--quick", "--no-progress", "--output", k7_fel_out],
            capture_output=True, text=True, check=True
        )
        assert r3.returncode == 0
        with open(k7_fel_out) as f:
            k7_fel = json.load(f)
        jsonschema.validate(instance=k7_fel, schema=fel_schema)
        assert "components" in k7_fel and len(k7_fel["components"]) == 7
        assert sum(1 for c in k7_fel["components"] if "skipped_reason" in c) == 4
        assert sum(1 for c in k7_fel["components"] if "result" in c) == 3

        # 3. CLI JSON Schema validation for strict characterize.v3.schema.json (additionalProperties: false)
        cd2_char_out = os.path.join(tmpdir, "cd2.CHARACTERIZE.json")
        r4 = subprocess.run(
            [hyphy3_bin, "characterize", "--alignment", cd2_hnex, "--no-spr", "--no-html", "--quiet", "--output", cd2_char_out],
            capture_output=True, text=True, check=True
        )
        assert r4.returncode == 0
        with open(cd2_char_out) as f:
            cd2_char = json.load(f)
        jsonschema.validate(instance=cd2_char, schema=char_schema)
        assert "hierarchical" in cd2_char
        for k in (
            "branches_verified_pseudogene",
            "branches_dispersed_core_relaxation",
            "branches_localized_assembly_alert",
            "coevolution_pairs_total_q10",
            "coevolution_pairs_total_q20",
        ):
            assert k in cd2_char["summary_counts"]
        for k in (
            "exchangeability_raw_p_value",
            "rate_simes_bh_q",
            "simes_omnibus_div_p",
            "simes_omnibus_div_q",
        ):
            assert k in cd2_char["site_atlas"][0]
        for k in (
            "has_frame_or_stop_disruption",
            "repaired_frameshifts",
            "masked_internal_stops",
            "all_descendants_frame_disrupted",
            "constraint_anomaly_tier",
        ):
            assert k in cd2_char["branch_profiles"][0]
        for k in ("repaired_frameshifts", "masked_internal_stops"):
            assert k in cd2_char["input_admission_audit"]["taxa"][0]
        assert "horizon_bubbles" in cd2_char["hierarchical"]
        assert "frameshifts_repaired" in cd2_char["hierarchical"]
        assert "partitions_summary" in cd2_char["hierarchical"]

    print("Hierarchical SQUINT Python bindings & v3 JSON Schema tests passed successfully!")


def test_esm_selection_and_characterize_schemas():
    import numpy as np
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    cd2_aln = os.path.join(repo_root, "benchmarks", "data", "cd2.fna")
    cd2_tree = os.path.join(repo_root, "benchmarks", "data", "cd2_fitted.nwk")
    hyphy3_bin = os.environ.get("HYPHY3_BIN", os.path.join(repo_root, "build", "hyphy3"))

    priors_schema_path = os.path.join(repo_root, "schemas", "v3", "site_priors.v1.schema.json")
    esm_schema_path = os.path.join(repo_root, "schemas", "v3", "esm_selection.v3.schema.json")
    char_schema_path = os.path.join(repo_root, "schemas", "v3", "characterize.v3.schema.json")

    for p in (cd2_aln, cd2_tree, hyphy3_bin, priors_schema_path, esm_schema_path, char_schema_path):
        assert os.path.exists(p), f"Missing required path: {p}"

    with open(priors_schema_path) as f:
        priors_schema = json.load(f)
    with open(esm_schema_path) as f:
        esm_schema = json.load(f)
    with open(char_schema_path) as f:
        char_schema = json.load(f)

    # 1. Construct a valid hyphy3_site_priors_v1 fixture for CD2 (187 codons)
    aln = hp.Alignment.from_fasta(cd2_aln)
    tree = hp.Tree.from_newick_file(cd2_tree)
    gc = hp.GeneticCode.universal()
    ref_aa = hp.reconstruct_esm_reference_aa(aln, tree, gc, "map_root")
    assert len(ref_aa) == aln.num_codons == 187

    rng = np.random.default_rng(7)
    H = rng.normal(0.0, 1.5, size=(187, 20))
    H -= H.mean(axis=1, keepdims=True)
    priors_payload = {
        "schema": "hyphy3_site_priors_v1",
        "model": "esm2_t12_35M_UR50D",
        "alphabet": "ACDEFGHIKLMNPQRSTVWY",
        "n_sites": 187,
        "reference_mode": "map_root",
        "reference_sequence_aa": ref_aa,
        "alignment_sha256": "0" * 64,
        "windowed_inference": False,
        "log_potentials": [[round(float(x), 6) for x in row] for row in H],
    }
    jsonschema.validate(instance=priors_payload, schema=priors_schema)

    # Check Python bindings directly
    prefs = hp.Preferences.from_site_priors_json_str(json.dumps(priors_payload))
    assert prefs.num_sites() == 187 and prefs.has_native_log_potentials()
    prefs_np = hp.Preferences.from_log_potentials(H)
    assert prefs_np.num_sites() == 187 and prefs_np.has_native_log_potentials()

    with tempfile.TemporaryDirectory() as tmpdir:
        priors_json = os.path.join(tmpdir, "cd2_priors.json")
        with open(priors_json, "w") as f:
            json.dump(priors_payload, f)

        # 2. Validate CLI outputs for esm-busted, esm-fel, esm-meme against esm_selection.v3.schema.json
        for subcmd, out_name in [
            ("esm-busted", "cd2.ESM_BUSTED.json"),
            ("esm-fel", "cd2.ESM_FEL.json"),
            ("esm-meme", "cd2.ESM_MEME.json"),
        ]:
            out_path = os.path.join(tmpdir, out_name)
            r = subprocess.run(
                [hyphy3_bin, subcmd, "--alignment", cd2_aln, "--tree", cd2_tree,
                 "--site-priors", priors_json, "--quick", "--no-progress", "--quiet", "--output", out_path],
                capture_output=True, text=True, check=True
            )
            assert r.returncode == 0
            with open(out_path) as f:
                doc = json.load(f)
            jsonschema.validate(instance=doc, schema=esm_schema)
            assert "esm_baseline" in doc
            assert doc["site_results"]["row_count"] == 187

        # 3. Validate characterize.v3.schema.json WITHOUT ESM (all ESM keys absent)
        no_esm_out = os.path.join(tmpdir, "cd2.NO_ESM.CHARACTERIZE.json")
        subprocess.run(
            [hyphy3_bin, "characterize", "--alignment", cd2_aln, "--tree", cd2_tree,
             "--no-spr", "--no-html", "--quiet", "--output", no_esm_out],
            capture_output=True, text=True, check=True
        )
        with open(no_esm_out) as f:
            no_esm_doc = json.load(f)
        jsonschema.validate(instance=no_esm_doc, schema=char_schema)
        assert "esm_baseline" not in no_esm_doc
        assert "esm_classification" not in no_esm_doc["site_atlas"][0]
        assert "sites_esm_simes_fdr_significant" not in no_esm_doc["summary_counts"]

        # 4. Validate characterize.v3.schema.json WITH --site-priors (MG94 intact + ESM fields valid)
        with_esm_out = os.path.join(tmpdir, "cd2.ESM.CHARACTERIZE.json")
        subprocess.run(
            [hyphy3_bin, "characterize", "--alignment", cd2_aln, "--tree", cd2_tree,
             "--site-priors", priors_json, "--no-spr", "--no-html", "--quiet", "--output", with_esm_out],
            capture_output=True, text=True, check=True
        )
        with open(with_esm_out) as f:
            with_esm_doc = json.load(f)
        jsonschema.validate(instance=with_esm_doc, schema=char_schema)
        assert "esm_baseline" in with_esm_doc
        assert "gene_wide_selection" in with_esm_doc
        assert "simes_omnibus_p" in with_esm_doc["site_atlas"][0]
        assert "esm_classification" in with_esm_doc["site_atlas"][0]
        assert "esm_simes_omnibus_p" in with_esm_doc["site_atlas"][0]
        assert "sites_esm_simes_fdr_significant" in with_esm_doc["summary_counts"]
        assert "sites_mg94_purified_by_esm" in with_esm_doc["summary_counts"]
        assert "sites_esm_cryptic_unmasked" in with_esm_doc["summary_counts"]

    print("ESM selection & ESM characterize JSON schema tests passed successfully!")


def test_wave5c_additional_v3_schemas():
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    cd2_aln = os.path.join(repo_root, "benchmarks", "data", "cd2.fna")
    cd2_tree = os.path.join(repo_root, "benchmarks", "data", "cd2_fitted.nwk")
    coxi_aln = os.path.join(repo_root, "benchmarks", "data", "COXI.nex")
    hyphy3_bin = os.environ.get("HYPHY3_BIN", os.path.join(repo_root, "build", "hyphy3"))

    schemas = {}
    for key, fname in [
        ("busted", "busted.v3.schema.json"),
        ("relax", "relax.v3.schema.json"),
        ("toggle", "toggle.v3.schema.json"),
        ("dfel", "dfel.v3.schema.json"),
        ("contrast_fel", "contrast_fel.v3.schema.json"),
        ("code_scan", "code_scan.v3.schema.json"),
        ("dual_frame", "dual_frame.v3.schema.json"),
    ]:
        spath = os.path.join(repo_root, "schemas", "v3", fname)
        assert os.path.exists(spath), f"Missing schema: {spath}"
        with open(spath) as f:
            schemas[key] = json.load(f)

    for p in (cd2_aln, cd2_tree, coxi_aln, hyphy3_bin):
        assert os.path.exists(p), f"Missing required path: {p}"

    with tempfile.TemporaryDirectory() as tmpdir:
        # 1. BUSTED-PH (--branches / --comparison)
        bph_out = os.path.join(tmpdir, "cd2.BUSTED_PH.json")
        subprocess.run(
            [hyphy3_bin, "busted-ph", "--alignment", cd2_aln, "--tree", cd2_tree,
             "--branches", "Node3", "--comparison", "Node2", "--rates", "2", "--srv", "No",
             "-q", "--output", bph_out],
            capture_output=True, text=True, check=True,
        )
        with open(bph_out) as f:
            bph_doc = json.load(f)
        jsonschema.validate(instance=bph_doc, schema=schemas["busted"])
        assert "phenotype_association" in bph_doc["statistical_tests"]
        assert "background_selection" in bph_doc["statistical_tests"]

        # 2. RELAX --domains
        rel_out = os.path.join(tmpdir, "cd2.RELAX_DOM.json")
        subprocess.run(
            [hyphy3_bin, "relax", "--alignment", cd2_aln, "--tree", cd2_tree,
             "--test", "Node3", "--reference", "Node2", "--domains", "D1:1-90,D2:91-187",
             "--fast", "-q", "--output", rel_out],
            capture_output=True, text=True, check=True,
        )
        with open(rel_out) as f:
            rel_doc = json.load(f)
        jsonschema.validate(instance=rel_doc, schema=schemas["relax"])
        assert "domain_relax" in rel_doc

        # 3. TOGGLE
        tog_out = os.path.join(tmpdir, "cd2.TOGGLE.json")
        subprocess.run(
            [hyphy3_bin, "toggle", "--alignment", cd2_aln, "--tree", cd2_tree,
             "--quick", "-q", "--output", tog_out],
            capture_output=True, text=True, check=True,
        )
        with open(tog_out) as f:
            tog_doc = json.load(f)
        jsonschema.validate(instance=tog_doc, schema=schemas["toggle"])

        # 4. Live dFEL CLI output
        dfel_out = os.path.join(tmpdir, "cd2.DFEL.json")
        subprocess.run(
            [hyphy3_bin, "dfel", "--alignment", cd2_aln, "--tree", cd2_tree,
             "--quick", "-q", "--output", dfel_out],
            capture_output=True, text=True, check=True,
        )
        with open(dfel_out) as f:
            dfel_doc = json.load(f)
        jsonschema.validate(instance=dfel_doc, schema=schemas["dfel"])
        assert dfel_doc["phylogeny"]["newick"]
        assert len(dfel_doc["dataset"]["taxa"]) == 10
        assert len(dfel_doc["phylogeny"]["nodes"]) > 0
        assert "statistical_tests" in dfel_doc

        # 5. Contrast-FEL
        cfel_out = os.path.join(tmpdir, "cd2.CONTRAST_FEL.json")
        subprocess.run(
            [hyphy3_bin, "contrast-fel", "--alignment", cd2_aln, "--tree", cd2_tree,
             "--branches", "Internal,Leaves", "--quick", "-q", "--output", cfel_out],
            capture_output=True, text=True, check=True,
        )
        with open(cfel_out) as f:
            cfel_doc = json.load(f)
        jsonschema.validate(instance=cfel_doc, schema=schemas["contrast_fel"])

        # 6. code-scan
        cs_out = os.path.join(tmpdir, "coxi.CODE_SCAN.json")
        subprocess.run(
            [hyphy3_bin, "code-scan", "--alignment", coxi_aln, "--code", "Vertebrate-mtDNA",
             "--branches", "H_sapiens,P_troglodytes", "--null-controls", "1",
             "--no-html", "-q", "--output", cs_out],
            capture_output=True, text=True, check=True,
        )
        with open(cs_out) as f:
            cs_doc = json.load(f)
        jsonschema.validate(instance=cs_doc, schema=schemas["code_scan"])

        # 7. dual-frame
        df_out = os.path.join(tmpdir, "coxi.DUAL_FRAME.json")
        subprocess.run(
            [hyphy3_bin, "dual-frame", "--alignment", coxi_aln, "--code", "Vertebrate-mtDNA",
             "--window", "1-30", "--no-html", "-q", "--output", df_out],
            capture_output=True, text=True, check=True,
        )
        with open(df_out) as f:
            df_doc = json.load(f)
        jsonschema.validate(instance=df_doc, schema=schemas["dual_frame"])

    print("Wave 5C additional v3 JSON schema tests passed successfully!")


if __name__ == "__main__":
    test_fel_modern_and_legacy_json_schema()
    test_fel_branch_subset_json_schema()
    test_meme_modern_and_legacy_json_schema()
    test_busted_modern_and_legacy_json_schema()
    test_absrel_modern_and_legacy_json_schema()
    test_relax_modern_and_legacy_json_schema()
    test_fubar_modern_and_legacy_json_schema()
    test_prime_modern_and_legacy_json_schema()
    test_gard_modern_and_legacy_json_schema()
    test_slac_modern_and_legacy_json_schema()
    test_dfel_json_schema()
    test_ohmic_modern_and_legacy_json_schema()
    test_forecast_modern_json_schema_and_numpy()
    test_hierarchical_squint_bindings_and_schemas()
    test_esm_selection_and_characterize_schemas()
    test_wave5c_additional_v3_schemas()




