# Chemical-similarity target inference

Sources queried: chembl, pubchem, bindingdb. Similarity threshold: 70 %.

`similarity_inference_score` is the per-compound maximum-normalised sum of (neighbour similarity x potency weight) over the neighbours annotated against that target, where the potency weight is 1.0 at pChEMBL >= 7, 0.75 at >= 6, 0.5 at >= 5 and 0.25 otherwise or when no pChEMBL value is recorded. It ranks targets within a compound and is not comparable between compounds.

Read `max_neighbour_similarity` before any nomination: below about 0.4 the similarity-property assumption that licenses this inference does not hold, and the nomination should be treated as absent rather than weak.

Targets with `is_pneumococcal` false need orthologue mapping before they can enter the evidence matrix. Run 31_orthologue_map.py next.
