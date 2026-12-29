"""R-HSA-5250930, PMID 21559432. Human rDNA promoter PCAF occupancy
and H3K9ac decrease with WSTF loss. Assume B-WICH-assisted access on
already exposed promoters, without requiring stable direct interaction.
Use PCAF-SAGA as the accessible KAT2B form. Keep donor and H3K9
inventories shared. Local writes return to pooled H3K9ac for reader
binding. No extra ATP for the preceding exposure.

Compare optional PCAF pulses at matched B-WICH, wrapped promoters
and donor for SL1 availability, K9 acetylation and BRD4 binding.
Reserve one promoter and one PCAF until release or transfer. The
transient exclusion of initiating polymerase is an assumption.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l07_bwich as remodel, l07_pcaf as writer, l07_saga as histone
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class NucleolarRecruitment(Component):
    source = (
        "Assume 1 T capture at unit partners and 2 T dissociation. "
        "Borrow PCAF transfer coefficient with rapid histone sampling."
    )
    remodeler: Stock = reads_amount(U)
    promoter: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    lysine: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=capture * remodeler * promoter * enzyme,
                    per_cycle=[move(1, promoter, held), spend(1, enzyme)])
    abort = cycle(rate=off * held, per_cycle=[move(1, held, promoter), form(1, enzyme)])
    write = cycle(rate=writer.writer.activity * held * donor * lysine,
                  per_cycle=[move(1, held, promoter), form(1, enzyme),
                             move(1, donor, coa), move(1, lysine, marked)], publish_extent=True)


held = cell.stock(nucleus, "rdna_pcaf", U)
parts: tuple[Component, ...] = (
    Access(pool=writer.pcaf).named("rdna_pcaf_access"),
    Access(pool=held).named("rdna_pcaf_bound_access"),
    NucleolarRecruitment(remodeler=remodel.active, promoter=remodel.sl1_ready, enzyme=writer.pcaf,
                         held=held, donor=histone.acetyl_coa, coa=histone.coa,
                         lysine=histone.k9_free, marked=histone.k9_ac).named("bwich_pcaf_nucleolarrecruitment"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
