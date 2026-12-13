"""V04-M offline audit entry point; no ocean integration."""


def main():
    import json
    from pathlib import Path

    from ssta_model.artifact_retirement import policy, verify_v04l_inputs
    from ssta_model.data.prepare import checksum

    r = Path.cwd()
    o = r / "runs/scientific_analysis/v04m_fixed_layer_depth_audit"
    long_output = r / "runs/scientific_analysis/v04l_long_historical_reference"
    d = policy(r)
    account = json.loads(
        (long_output / "final_retained_input_verification.json").read_text()
    )
    special = {e["path"]: e for e in account["exact_six_incidental_metadata_versions"]}
    verified = 0
    for p, h in d["required_inputs"].items():
        folder, rel = p.split("/", 1)
        f = (r if folder == "ssta-model" else r.parent / "globetest") / rel
        assert f.is_file(), p
        actual = checksum(f)
        if p in special:
            assert actual == special[p]["final_observed_sha256"], p
        else:
            assert actual == h, p
            verified += 1
    inputs = verify_v04l_inputs(r)
    # Preserve all original L product seals, excluding no arbitrary paths.
    proof = json.loads((long_output / "integrity.json").read_text())
    for path, digest in proof["files"].items():
        assert checksum(r / path) == digest, path
    versions = json.loads((o / "authorized_document_versions.json").read_text())
    for path, version in versions.items():
        assert checksum(r / path) == version["successor_sha256"], path
        assert (
            checksum(r / version["predecessor_archive"])
            == version["predecessor_sha256"]
        ), path
        assert (
            checksum(r / version["successor_archive"]) == version["successor_sha256"]
        ), path
    for name in ["PROJECT_STATE.md", "docs/model_data_and_process_provenance.md"]:
        pre = o / "predecessor_documents" / name
        assert pre.exists(), name
    result = {
        "verified_required_nonincidental": verified,
        "six_exact_metadata_versions_unchanged": True,
        "broad_original_inventory_pass_claimed": False,
        "v04l_inputs": inputs,
        "retirement_entries": len(d["ledger"]["entries"]),
        "no_restoration": True,
    }
    result["v04l_sealed_files_verified"] = len(proof["files"])
    result["exact_document_successors_verified"] = len(versions)
    print(json.dumps(result, indent=2))
