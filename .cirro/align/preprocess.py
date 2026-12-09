#!/usr/bin/env python3

FORM_ONLY = ("genome_source", "genome_index", "dbsnp", "known_indels", "custom_intervals", "use_intervals", "intervals_mode")


def apply_genome_params(params: dict) -> dict:
    """Translate Cirro form fields into pipeline genome parameters."""
    p = dict(params)
    source = p.get("genome_source", "igenomes")
    if source == "dataset":
        index = p.get("genome_index")
        if not index:
            raise ValueError("Custom genome selected but no BWA genome index dataset was provided")
        p["genome"] = "null"
        # The folder picker stores a path that ends in a slash; joining onto it would give "//".
        index = index.rstrip("/")
        p["bwa_index"] = index
        p["ref_fasta"] = f"{index}/genome.fasta"
        p["ref_fasta_fai"] = f"{index}/genome.fasta.fai"
        sites = [p.get(k) for k in ("dbsnp", "known_indels") if p.get(k)]
        if sites:
            p["known_sites"] = ",".join(sites)
        if p.get("custom_intervals"):
            p["intervals"] = p["custom_intervals"]
    else:
        mode = p.get("intervals_mode") or ("none" if p.get("use_intervals") is False else "gatk_calling_regions")
        if mode == "none":
            p["no_intervals"] = True
        elif mode == "custom":
            if not p.get("custom_intervals"):
                raise ValueError("Intervals set to custom intervals but no intervals BED was selected")
            p["intervals"] = p["custom_intervals"]
    for k in FORM_ONLY:
        p.pop(k, None)
    return p


if __name__ == "__main__":
    from cirro.helpers.preprocess_dataset import PreprocessDataset

    ds = PreprocessDataset.from_running()
    resolved = apply_genome_params(ds.params)
    for key in FORM_ONLY:
        ds.remove_param(key, force=True)
    for key in ("genome", "bwa_index", "ref_fasta", "ref_fasta_fai", "known_sites", "intervals", "no_intervals"):
        if key in resolved:
            ds.add_param(key, resolved[key], overwrite=True)
