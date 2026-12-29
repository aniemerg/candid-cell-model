"""Process a pulse of replication-dependent histone H4 precursor.

P83369 GO:0071209 and GO:0006398. PMID 32029631 resolves human U7
machinery with a shared cleavage module. Use one LSM11 per U7 particle
and retain CPSF73 as in l04_cpsf6. Buffer SLBP, FLASH and other Sm
proteins. Assembly includes implicit trafficking to the nuclear pool.
New soluble H4 is separate from existing nucleosomal marks and H3.3
complexes. Compare H4 completion and ACTB ribosome access at fixed RNA
input with and without available LSM11.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l04_cpsf6 as processing, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class HistoneProcessing(Component):
    source = (
        "Assume stable particles and low substrate occupancy, matching "
        "basal minor transcript cleavage at 1 U U7 complex. Choose one "
        "T each for assembly at 1 U LSM11 and export. Borrow only the "
        "0.25/T loss of translation competence from MessageDecay, since "
        "this stem-loop message lacks a conventional poly(A) tail."
    )
    lsm: Stock = reads_amount(U)
    u7: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    export_rate = parameter(1 / T, nonnegative=True)
    loss = parameter(0.25 / T, nonnegative=True)
    assemble = cycle(rate=association * lsm * u7,
                     per_cycle=[spend(1, lsm), spend(1, u7), form(1, particle)])
    cleave = cycle(rate=activity * particle * nuclease * precursor,
                   per_cycle=[spend(1, precursor), form(1, mature), form(1, fragment)],
                   publish_extent=True)
    export = flow(source=mature, target=template, rate=export_rate * mature)
    silence = flow(source=template, target=inactive, rate=loss * template)


lsm = cell.stock(nucleus, "available_lsm11", U)
u7 = cell.stock(nucleus, "available_u7_snrna", U)
particle = cell.stock(nucleus, "u7_snrnp", U)
precursor = cell.stock(nucleus, "h4c1_precursor", U)
mature = cell.stock(nucleus, "h4c1_cleaved", U)
fragment = cell.stock(nucleus, "h4c1_downstream_fragment", U)
template = cell.stock(cytosol, "h4c1_mrna", U)
inactive = cell.stock(cytosol, "h4c1_inactive_mrna", U)
engaged = cell.stock(cytosol, "h4c1_ribosomes", U)
protein = cell.stock(cytosol, "new_soluble_h4", U)
process = HistoneProcessing(lsm=lsm, u7=u7, particle=particle, nuclease=processing.enzyme,
                            precursor=precursor, mature=mature, fragment=fragment,
                            template=template, inactive=inactive)
translate = tr.Translation(message=template, free=tr.free, engaged=engaged,
                           product=protein).named("translate_h4c1")
parts: tuple[Component, ...] = (
    process, translate,
    degradation(protein, 0.1 / T, source="Assume 10 T lifetime for unincorporated H4."),
)
# Precursor + mature + template + inactive is fixed. Fragment counts cleavages.
start: dict[Stock, Quantity] = {
    lsm: 1 * U, u7: 1 * U, particle: 0 * U, precursor: 0 * U, mature: 0 * U,
    fragment: 0 * U, template: 0 * U, inactive: 0 * U, engaged: 0 * U, protein: 0 * U,
}
