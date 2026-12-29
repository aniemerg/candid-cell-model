"""New nuclear pre-tRNA cohort from the POLR3G form of Pol III.

CPX-2393 ComplexTab 2196 describes the complete 17-subunit enzyme.
Oler et al. (PMID 20418882), human Pol III occupancy including HeLa,
associate binding with active chromatin. Borrow that direction for this
variant, using the common open fraction as a proxy for accessible templates.
This assumes a POLR3G-expressing cell, without claiming isoform specificity
of the chromatin effect or covering the alternative POLR3GL enzyme.

Track one arbitrary U of template capacity and one U of assembled enzyme.
Use the model's Pol I loading scale, assuming clearing a short tRNA gene
takes 0.5 T on average, faster than the 2 T 47S completion interval.
These are illustrative times, not conversions from physical units.
Template occupancy includes elongation. Nucleotide supply is buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.nuclear_inventory import cell, nucleus


class PolIIITranscription(Component):
    source = "CPX-2393 Description, Oler et al. doi:10.1038/nsmb.1801."
    free: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(2 / T, nonnegative=True)
    initiate = cycle(
        rate=loading * free * ac.recruitable.of(template, opened, closed),
        per_cycle=[spend(1, free), spend(1, template), form(1, engaged)],
    )
    finish = cycle(
        rate=completion * engaged,
        per_cycle=[spend(1, engaged), form(1, free), form(1, template), form(1, precursor)],
        publish_extent=True,
    )


class LeaderRemoval(Component):
    """Count 5' processing only. Further maturation and export remain unresolved."""

    source = (
        "PMC1201335, human nuclear RNase P and in vitro leader removal. "
        "Assume dilute substrate and a processing time of 1 T at 1 U enzyme, "
        "matching the existing precursor processing scale by convention."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    trimmed: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cleave = cycle(
        rate=activity * enzyme * precursor,
        per_cycle=[spend(1, precursor), form(1, trimmed), form(1, fragment)],
    )


pol3g = cell.stock(nucleus, "free_pol_iii_g", U)
template = cell.stock(nucleus, "available_trna_genes", U)
engaged = cell.stock(nucleus, "engaged_pol_iii_g", U)
pre_trna = cell.stock(nucleus, "pre_trna", U)
rnase_p = cell.stock(nucleus, "nuclear_rnase_p", U)
trimmed = cell.stock(nucleus, "leaderless_pre_trna", U)
leader = cell.stock(nucleus, "excised_trna_leader", U)
# Assume balanced replacement and loss of both assembled enzymes over 4 T.
# The empty RNA stocks count only products made since the start.
start: dict[Stock, Quantity] = {
    pol3g: 1 * U, template: 1 * U, engaged: 0 * U, pre_trna: 0 * U,
    rnase_p: 1 * U, trimmed: 0 * U, leader: 0 * U,
}
writer = PolIIITranscription(
    free=pol3g, template=template, engaged=engaged, opened=ac.opened,
    closed=ac.closed, precursor=pre_trna,
)
processing = LeaderRemoval(enzyme=rnase_p, precursor=pre_trna, trimmed=trimmed, fragment=leader)
parts: tuple[Component, ...] = (writer, processing)
