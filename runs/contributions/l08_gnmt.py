"""Optional hepatic tetrameric GNMT pulse, Q14749 RHEA:19937.

PMID 14651980. The comparative kinetics table in PMC2873104 gives
the human 25 C values 0.28 mM SAM and 12.2 mM glycine, with another
human glycine estimate 6.3 mM. Prefer that table's mM interpretation
over the conflicting 12.2 micromolar UniProt entry. At the l05_glytrna
10 micromolar/U scale use 1220 U for glycine (alternative 1.22 U) and
28.1 U for 281 micromolar SAM. This is a sensitivity assumption.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycineMethylation(Component):
    source = (
        "Assume independent apparent saturations, buffered proton and "
        "rapid nucleocytosolic SAM/SAH exchange as in l08_hdc. Ignore "
        "folate inhibition and cooperativity in this limited comparison. "
        "Assume saturated activity 1/T per accessible site in tetramers."
    )
    sites: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    kg = parameter(1220 * U, within=(0.001, 10000))
    km = parameter(28.1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    transfer = cycle(rate=turnover * sites * gly / (kg + gly) * donor / (km + donor),
                     per_cycle=[move(1, gly, product), move(1, donor, spent)], publish_extent=True)


sites = cell.stock(cytosol, "tetrameric_gnmt_sites", U)
product = cell.stock(cytosol, "sarcosine", U)
route = GlycineMethylation(sites=sites, gly=glycine, product=product, donor=sam, spent=sah)
supply = synthesis(sites, 0 * U / T, source="Optional hepatic site pulse.")
loss = degradation(sites, 0.05 / T, source="Assume 20 T mean site lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
# Compare GARS1 charging at equal positive glycine and variable GNMT.
# One sarcosine accounts for one glycine and one SAM-to-SAH conversion.
start: dict[Stock, Quantity] = {sites: 0 * U, product: 0 * U}


# Methyl donor metabolism, translation of human GNMT.
# Reviewed UniProtKB 2026_04 Q14749, GO:0005829 cytosol (IDA). Human glycine
# N-methyltransferase is tetrameric (PMIDs 15340920 and 17660255). It consumes one SAM and one
# glycine per sarcosine and S-adenosylhomocysteine formed (RHEA:19937, PMID 14651980).
# Consider assembly through two dimers as an approximation. Use one competent site equivalent
# per chain in a complete tetramer, without inferring independent microscopic kinetics or
# simultaneous occupancy of all sites.
# Assume two dimers assemble into four site equivalents per complete tetramer. Folate masks
# pairs of sites. Treat the remaining free sites as a pool of available tetramer equivalents
# for dissociation, without tracking the occupancy of each particle. The existing glycine
# methylation competes with H3K27 writers for SAM in shared_cell.donor_limited(), yielding one
# sarcosine and one SAH per transfer.
# Human Protein Atlas hepatocytes, ENSG00000124713 at 1096 nCPM. Assume one U of mature
# message per million normalized counts across the transcriptome. This is a relative scenario
# weight. It does not determine a protein concentration, isoform or steady replacement rate.
# Keep the initial protein stocks unchanged.
# RefSeq Select NM_018960.6 matches the reviewed length of 295 residues. Borrow 10 residues/s
# from human translation reporters (Morisaki et al., PMID 27313040). Assume 600 s/T. Each
# completed chain frees one shared ribosome. Start with mature message.
# Assume rapid cytosolic availability after translation.

from runs.processing_clients import translated_product as donor_translation
from runs.protein_turnover import Synthesis as DonorSupply
from runs.contributions.l09_turnover import Access as DonorAccess
from runs.oligomerization import homomer as donor_assembly

donor_previous, = (
    part for part in parts
    if isinstance(part, DonorSupply) and part.protein.key == sites.key
)
parts = tuple(part for part in parts if part is not donor_previous)

gnmt_assembly = donor_assembly(
    "GNMT", cytosol, sites, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.1 / T, occupancy=0 / U, loss=0.05 / T,
    source="GNMT Q14749. Reversible assembly and precursor loss rates are assumed.",
)
# Keep the active site allocation already owned by l10_gnmt.free_gnmt_access.
parts += tuple(
    part for part in gnmt_assembly.parts
    if not (isinstance(part, DonorAccess) and part.pool.key == sites.key)
)
start.update(gnmt_assembly.start)

donor_entry, donor_decay, donor_ribosomes, donor_start = donor_translation(
    "gnmt_donors_", 1096 * U / 1_000_000, True,
    (600 * 10 / 295) / T, gnmt_assembly.chain,
)
start.update(donor_start)
parts += (donor_entry, donor_decay, donor_ribosomes)
