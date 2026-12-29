"""R03 Q69YU5 482029 (IMP), 482033 (IDA). Model UQCC6 in inner
membrane COMB, indexed by matrix like l10_respiration. Mammalian work
https://www.sciencedirect.com/science/article/pii/S221112472201021X
places COMB protection before COMC-mediated hemylation and association
with nuclear subunits. Pool downstream factors and cofactors in finite
completion sets. Do not infer a direct complex IV reaction.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.contributions.l10_respiration import active_iii
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class CYTBProtection(Component):
    source = (
        "Assume one available UQCC6-containing COMB site per protected chain. "
        "Each completed chain adds one late assembly unit, ignoring "
        "dimerization. Assume capture twice as fast as loss at unit COMB, "
        "and maturation on the 2 T timescale of other matrix assembly steps."
    )
    site: Stock = reads_amount(U)
    nascent: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    uqcrb: Stock = reads_amount(U)
    uqcrq: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    decay = parameter(0.5 / T, nonnegative=True)
    completion = parameter(0.5 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * site * nascent,
                    per_cycle=[spend(1, site), spend(1, nascent), form(1, held)])
    lose = flow(source=nascent, target=retired, rate=decay * nascent)
    # P14927, R-HSA-9866104. Resolve the MT-CYB/UQCRB/UQCRQ
    # module before addition of remaining subunits. Assume COMB
    # release at this transition and one T at unit partners.
    coupling = parameter(1 / (U * U * T), nonnegative=True)
    stabilize = cycle(rate=coupling * held * uqcrb * uqcrq,
                      per_cycle=[spend(1, held), spend(1, uqcrb), spend(1, uqcrq),
                                 form(1, site), form(1, early)], publish_extent=True)
    finish = cycle(rate=completion * early * partners,
                   per_cycle=[spend(1, early), spend(1, partners), form(1, mature)],
                   publish_extent=True)


class FinalSubunit(Component):
    source = (
        "O14957, DOI 10.3389/fgene.2015.00134. UQCR11 joins late. "
        "Assume one per protomer and rapid dimer pairing. Only count "
        "stable completed capacity, ignoring any transient activity "
        "before addition. Borrow COMB joining slope at unit partner."
    )
    precursor: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    joining = parameter(0.5 / (U * T), nonnegative=True)
    assemble = cycle(rate=joining * precursor * subunit,
                     per_cycle=[spend(1, precursor), spend(1, subunit), form(1, product)],
                     publish_extent=True)


message = cell.stock(cytosol, "uqcr11_mrna", U)
engaged = cell.stock(cytosol, "uqcr11_ribosomes", U)
subunit = cell.stock(matrix, "inner_membrane_uqcr11", U)
late = cell.stock(matrix, "ciii_without_uqcr11", U)
free = cell.stock(matrix, "uqcc6_comb_sites", U)
cytb = cell.stock(matrix, "nascent_cytb", U)
bound = cell.stock(matrix, "comb_bound_cytb", U)
lost = cell.stock(matrix, "retired_cytb", U)
partners = cell.stock(matrix, "ciii_completion_sets", U)
ub = cell.stock(matrix, "inner_membrane_uqcrb", U)
uq = cell.stock(matrix, "inner_membrane_uqcrq", U)
early = cell.stock(matrix, "mt_cyb_uqcrb_uqcrq", U)
b_message = cell.stock(cytosol, "uqcrb_mrna", U)
b_engaged = cell.stock(cytosol, "uqcrb_ribosomes", U)
protection = CYTBProtection(site=free, nascent=cytb, held=bound, retired=lost,
                            uqcrb=ub, uqcrq=uq, early=early, partners=partners, mature=late)
parts: tuple[Component, ...] = (
    protection,
    # Assume prompt import and insertion after cytosolic translation.
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=subunit).named("translate_uqcr11"),
    tr.Translation(message=b_message, free=tr.free, engaged=b_engaged,
                   product=ub).named("translate_uqcrb"),
    FinalSubunit(precursor=late, subunit=subunit, product=active_iii),
)
# One synthetic assembly pulse alongside the pre-existing mature pool.
# Site and completion stocks are initial cohorts without replacement.
start: dict[Stock, Quantity] = {free: 1 * U, cytb: 1 * U, bound: 0 * U, lost: 0 * U, partners: 1 * U,
                               message: 0 * U, engaged: 0 * U, subunit: 1 * U, late: 0 * U}
# Separate one free UQCR11 from each starting completion set. Omit
# it to trap one late equivalent per set used and compare quinol use.
# Split one B and Q per original completion set. Without B, COMB
# stays occupied and later CYB can be lost before capture.
start.update({ub: 1 * U, uq: 1 * U, early: 0 * U, b_message: 0 * U, b_engaged: 0 * U})
