"""
Step 1 of the mechanism pipeline: PPI network + functional enrichment
for the two class-implied targets (RpoB for FAS-I-53a, PBP2x for BA-II-19).

Uses the STRING REST API (https://string-db.org/api) - no local install
needed beyond `requests`. Run locally; this sandbox can't reach string-db.org.

For each target this script:
  1. Resolves the gene name to a STRING identifier for S. pneumoniae R6
     (taxid 171101 - matches STRING's reference strain).
  2. Pulls the high-confidence first-shell interactor network.
  3. Runs STRING's built-in functional enrichment (GO Biological Process,
     GO Molecular Function, KEGG Pathway) on that interactor set.
  4. Saves everything to CSV so it drops straight into a results table.

Install: pip install requests pandas
"""

import requests
import pandas as pd
import time

STRING_API = "https://string-db.org/api"
SPECIES_TAXID = 171101          # S. pneumoniae R6 - STRING's reference strain
                                  # NOTE: if your experimental strain isn't R6,
                                  # confirm STRING has coverage for it before
                                  # trusting gene-name resolution below.
CONFIDENCE_THRESHOLD = 700        # STRING "high confidence" cutoff (0-1000 scale)

# Fill in / edit as needed once you've confirmed exact gene naming in STRING
TARGETS = {
    "RpoB": {"gene": "rpoB", "compound": "FAS-I-53a", "predicted_class": "RNA_synthesis_inhibitor"},
    "PBP2x": {"gene": "pbp2x", "compound": "BA-II-19", "predicted_class": "cell_wall_synthesis_inhibitor"},
    # If "pbp2x" doesn't resolve, try alternates: "pbpX", "penA" - PBP2x naming
    # varies across S. pneumoniae genome annotations.
}


def resolve_string_id(gene_name: str, species: int) -> dict:
    """Map a gene/common name to STRING's internal identifier."""
    resp = requests.get(
        f"{STRING_API}/tsv/get_string_ids",
        params={"identifiers": gene_name, "species": species, "limit": 1},
        timeout=30,
    )
    resp.raise_for_status()
    lines = [l for l in resp.text.strip().split("\n") if l]
    if len(lines) < 2:
        raise ValueError(
            f"No STRING match for '{gene_name}' in species {species}. "
            "Try an alternate gene name/synonym."
        )
    header, row = lines[0].split("\t"), lines[1].split("\t")
    return dict(zip(header, row))


def get_interaction_partners(string_id: str, species: int, min_score: int) -> pd.DataFrame:
    resp = requests.get(
        f"{STRING_API}/tsv/interaction_partners",
        params={"identifiers": string_id, "species": species, "required_score": min_score},
        timeout=30,
    )
    resp.raise_for_status()
    lines = [l.split("\t") for l in resp.text.strip().split("\n") if l]
    return pd.DataFrame(lines[1:], columns=lines[0])


def get_enrichment(string_ids: list, species: int) -> pd.DataFrame:
    resp = requests.post(
        f"{STRING_API}/tsv/enrichment",
        data={"identifiers": "%0d".join(string_ids), "species": species},
        timeout=30,
    )
    resp.raise_for_status()
    lines = [l.split("\t") for l in resp.text.strip().split("\n") if l]
    return pd.DataFrame(lines[1:], columns=lines[0])


def main():
    for label, info in TARGETS.items():
        print(f"\n=== {label} (predicted target for {info['compound']}, "
              f"class: {info['predicted_class']}) ===")

        resolved = resolve_string_id(info["gene"], SPECIES_TAXID)
        string_id = resolved["stringId"]
        print(f"Resolved '{info['gene']}' -> {resolved.get('preferredName')} ({string_id})")

        partners = get_interaction_partners(string_id, SPECIES_TAXID, CONFIDENCE_THRESHOLD)
        partners.to_csv(f"{label}_ppi_partners.csv", index=False)
        print(f"  {len(partners)} high-confidence interactors -> {label}_ppi_partners.csv")

        # Enrichment run on target + its interactors together
        neighbour_col = "stringId_B" if "stringId_B" in partners.columns else partners.columns[-1]
        gene_set = [string_id] + partners[neighbour_col].tolist() if len(partners) else [string_id]
        time.sleep(1)  # be polite to the API between calls
        enrichment = get_enrichment(gene_set, SPECIES_TAXID)
        enrichment.to_csv(f"{label}_functional_enrichment.csv", index=False)
        print(f"  Enrichment terms -> {label}_functional_enrichment.csv")

        if len(partners):
            avg_degree = len(partners)
            print(f"  Node degree (first-shell interactors): {avg_degree}")
        time.sleep(1)


if __name__ == "__main__":
    main()
