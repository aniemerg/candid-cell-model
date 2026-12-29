"""MAR04281. The reduction in l08_perox_mct2 and this reverse
mass-action term use the same optional LDHBx cohort. At fixed
peroxisomal NAD, compare HSD17B4 turnover and pyruvate export
during a lactate pulse. The two directions together conserve
local NAD + NADH and C3 units. Buffer chemical protons separately
from the MCT proton inventory, as in the forward reaction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_hsd17b4 import nad, nadh
from runs.contributions.l08_perox_mct2 import enzyme, product, local
from runs.contributions.l09_turnover import Access


class PeroxisomalLactateOxidation(Component):
    source = (
        "RHEA:23447. PMID 25247702 peroxisomal targeting. Williamson "
        "et al. 1967 doi:10.1042/bj1030514, LDH equilibrium at 37 C "
        "1.11e-11 M including H+. Assume buffered pH 7, giving "
        "[pyruvate][NADH]/([lactate][NAD+]) = 1.11e-4. Multiply "
        "the default reduction coefficient by that ratio. Vary both "
        "coefficients together. Hepatocyte LDHA turnover does not "
        "determine LDHBx residence."
    )
    sites: Stock = reads_amount(U)
    lactate: Stock = reads_amount(U)
    pyruvate: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    forward_scale = parameter(1 / (U * U * T), nonnegative=True)
    oxidize = cycle(rate=1.11e-4 * forward_scale * sites * lactate * oxidized,
                    per_cycle=[move(1, lactate, pyruvate), move(1, oxidized, reduced)],
                    publish_extent=True)


route = PeroxisomalLactateOxidation(sites=enzyme, lactate=product, pyruvate=local,
                                    oxidized=nad, reduced=nadh)
parts: tuple[Component, ...] = (route, Access(pool=nad).named("peroxisomal_nad_access"))
start: dict[Stock, Quantity] = {}
