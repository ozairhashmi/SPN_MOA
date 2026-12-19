"""
Step 2 of the mechanism pipeline: selectivity check for each target -
does it have a close human homologue (on-target toxicity risk), and is
it conserved in common gut-commensal genera (dysbiosis risk)?

Uses NCBI's remote BLASTP (via Biopython) - no local BLAST+ install or
database download needed, but it does need this run from a machine with
internet access to ncbi.nlm.nih.gov (not reachable from this sandbox).
Remote BLAST is also slow (minutes per query) - that's normal.

Install: pip install biopython

*** YOU MUST FILL IN TARGET_SEQUENCES BELOW ***
Pull the protein FASTA for RpoB and PBP2x from UniProt/NCBI for the exact
S. pneumoniae strain your thesis uses experimentally (not just any strain -
strain-specific sequence matters for the alignment). See the UniProt hits
already identified for RpoB (e.g. strain G54: B5E2F3) - confirm against
your own strain before using.
"""

from Bio.Blast import NCBIWWW, NCBIXML
from Bio import pairwise2
from Bio.pairwise2 import format_alignment

# --- FILL IN: paste each target's protein sequence (single-letter AA, no header) ---
TARGET_SEQUENCES = {
    "RpoB":"MAGHDVQYGKHRTRRSFSRIKEVLDLPNLIEIQTDSFKAFLDHGLKEVFEDVLPISNFTDTMELEFVGYEIKEPKYTLEEARIHDASYSAPIFVTFRLINKETGEIKTQEVFFGDFPIMTEMGTFIINGGERIIVSQLVRSPGVYFNDKVDKNGKVGYGSTVIPNRGAWLELESDSKDITYTRIDRTRKIPFTTLVRALGFSGDDEIFDIFGDSELVRNTVEKDIHKNPMDSRTDEALKEIYERLRPGEPKTAESSRSLLVARFFDPRRYDLAAVGRYKINKKLNVKTRLLNQTIAEPLVDPETGEILVEAGTIMTRSVIESIESHLDGDLNKIVYIPNDAAVVTEPVVLQKFKVVAPTDPDRVVTIIGNANPDDKVRTVTPADILAEMSYFLNLAEGLGRVDDIDHLGNRRIRAVGELLANQVRLGLSRMERNVRERMSVQDNEVLTPQQIINIRPVTAAVKEFFGSSQLSQFMDQHNPLSELSHKRRLSALGPGGLTRDRAGYEVRDVHYTHYGRMCPIETPEGPNIGLINNLSSYGHLNKYGFVQTPYRKVDRETGVVTNEIVWLTADEEDEYTVAQANSRLNEDGTFAEKIVMGRHQGVNQEYPANIVDYMDVSPKQVVAVATACIPFLENDDSNRALMGANMQRQAVPLINPQAPYVGTGMEYQAAHDSGAAVIAQYDGKVTYADADKVEVRREDGSLDVYHIQKFRRSNSGTAYNQRTLVKVGDVVEKGDFIADGPSMENGEMALGQNPIVAYMTWEGYNFEDAVIMSERLVKDDVYTSVHLEEYESETRDTKLGPEEITREIPNVGEDALKDLDEMGIIRIGAEVKEGDILVGKVTPKGEKDLSAEERLLHAIFGDKSREVRDTSLRVPHGADGVVRDVKIFTRVNGDELQSGVNMLVRVYIAQKRKIKVGDKMAGRHGNKGVVSRIVPVEDMPYLPDGTPVDIMLNPLGVPSRMNIGQVMELHLGMAARTLGIHIATPVFDGASSEDLWSTVKEAGMDSDAKTILYDGRTGEPFDNRVSVGVMYMIKLHHMVDDKLHARSVGPYSTVTQQPLGGKAQFGGQRFGEMEVWALEAYGASNVLQEILTYKSDDINGRLKAYEAITKGKPIPKPGVPESFRVLVKELQSLGLDMRVLDEDDQEVELRDLDEGMDEDVIHVDDLEKAREKAAQEAKAAFEAEEAEKATKAEATEEAAEQE",
    "PBP2x":"MKWTKRVIRYATKNRKSPAENRRRVGKSLSLLSVFVFAIFLVNFAVIIGTGTRFGTDLAKEAKKVHQTTRTVPAKRGTIYDRNGVPIAEDATSYNVYAVIDENYKSATGKILYVEKTQFNKVAEVFHKYLDMEESYVREQLSQPNLKQVSFGAKGNGITYANMMSIKKELEAAEVKGIDFTTSPNRSYPNGQFASSFIGLAQLHENEDGSKSLLGTSGMESSLNSILAGTDGIITYEKDRLGNIVPGTEQVSQRTMDGKDVYTTISSPLQSFMETQMDAFQEKVKGKYMTATLVSAKTGEILATTQRPTFDADTKEGITEDFVWRDILYQSNYEPGSTMKVMMLAAAIDNNTFPGGEVFNSSELKIADATIRDWDVNEGLTGGRMMTFSQGFAHSSNVGMTLLEQKMGDATWLDYLNRFKFGVPTRFGLTDEYAGQLPADNIVNIAQSSFGQGISVTQTQMIRAFTAIANDGVMLEPKFISAIYDPNDQTARKSQKEIVGNPVSKDAASLTRTNMVLVGTDPVYGTMYNHSTGKPTVTVPGQNVALKSGTAQIADEKNGGYLVGLTDYIFSAVSMSPAENPDFILYVTVQQPEHYSGIQLGEFANPILERASAMKDSLNLQTTAKALEQVSQQSPYPMPSVKDISPGDLAEELRRNLVQPIVVGTGTKIKNSSAEEGKNLAPNQQVLILSDKAEEVPDMYGWTKETAETLAKWLNIELEFQGSGSTVQKQDVRANTAIKDIKKITLTLGD"
}

# --- FILL IN: active-site / ligand-binding-pocket residue numbers (1-indexed,
# numbered against the sequence you pasted above) once you've identified them
# from PDB SITE records (PBP2x: e.g. 1QMF) or from your own docking contacts.
# Whole-protein % identity is a weak/misleading selectivity proxy on its own -
# report active-site identity alongside it, not instead of the global BLAST result.
ACTIVE_SITE_RESIDUES = {
    "RpoB": [],   # e.g. rifampicin-resistance-determining-region residues, S.pneumoniae-numbered
    "PBP2x": [],  # e.g. catalytic Ser of the SXXK motif, S.pneumoniae-numbered
}

REFERENCE_SETS = {
    "human_homologue": '"Homo sapiens"[Organism]',
    "gut_commensals": (
        '"Bacteroides thetaiotaomicron"[Organism] OR '
        '"Escherichia coli"[Organism] OR '
        '"Enterococcus faecalis"[Organism] OR '
        '"Bifidobacterium longum"[Organism] OR '
        '"Faecalibacterium prausnitzii"[Organism] OR '
        '"Lactobacillus rhamnosus"[Organism]'
        # Edit this list if you'd rather use the full UHGG species-representative
        # set (Almeida et al. 2021, Nat Biotechnol) - much more comprehensive,
        # but needs a local BLAST database, not remote qblast.
    ),
}


def run_blast(sequence: str, entrez_query: str, hitlist_size: int = 10):
    result_handle = NCBIWWW.qblast(
        program="blastp",
        database="nr",
        sequence=sequence,
        entrez_query=entrez_query,
        hitlist_size=hitlist_size,
    )
    return NCBIXML.read(result_handle)


def summarise_hits(blast_record, top_n: int = 5):
    rows = []
    for alignment in blast_record.alignments[:top_n]:
        hsp = alignment.hsps[0]
        pct_identity = 100 * hsp.identities / hsp.align_length
        rows.append({
            "hit": alignment.title[:100],
            "pct_identity_global": round(pct_identity, 1),
            "align_length": hsp.align_length,
            "e_value": hsp.expect,
        })
    return rows


def active_site_identity(query_seq: str, hit_seq: str, active_site_positions: list) -> float:
    """Optional: align query vs a specific hit sequence and compute identity
    restricted to the active-site residue positions. Needs the hit's actual
    sequence (fetch via Entrez.efetch using the hit accession) - not wired up
    here since it depends on which specific hit you want to check; do this
    as a follow-up once you've picked the top hit from summarise_hits().
    """
    alignments = pairwise2.align.globalxx(query_seq, hit_seq)
    best = alignments[0]
    print(format_alignment(*best))
    raise NotImplementedError(
        "Map active_site_positions through the alignment coordinates "
        "printed above and compute identity over just those columns."
    )


def main():
    for target_label, seq in TARGET_SEQUENCES.items():
        if seq.startswith("PASTE_"):
            print(f"Skipping {target_label}: sequence not filled in yet.")
            continue
        for ref_label, entrez_query in REFERENCE_SETS.items():
            print(f"\n=== {target_label} vs {ref_label} ===")
            record = run_blast(seq, entrez_query)
            hits = summarise_hits(record)
            for h in hits:
                print(f"  {h['pct_identity_global']:5.1f}% identity | "
                      f"e={h['e_value']:.1e} | {h['hit']}")
            if not hits:
                print("  No hits returned - check entrez_query syntax / sequence.")


if __name__ == "__main__":
    main()
