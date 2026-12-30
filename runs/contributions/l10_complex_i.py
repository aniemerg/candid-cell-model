"""Complex I at the matrix face, sharing oxidized Q with ETFDH.

O95182 GO:0006120 NAS 84166. NDUFA7 is accessory. The N-module
stabilization hypothesis (doi:10.3389/fmolb.2021.798353, NDUFA7 section,
drawing on Stroud et al. HEK293T data) motivates two active populations.
Assume bound complexes live twice as long. Borrow 4 gradient equivalents
per NADH from Beard's cardiac model doi:10.1371/journal.pcbi.0010036.
As in l10_respiration, buffer chemical protons and omit reverse flux.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l10_respiration import gradient, ubiquinone, ubiquinol
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RespiratoryEntry(Component):
    source = (
        "Synthetic irreversible incorporation, mean wait 2 T at unit partner. "
        "Assume equal low-substrate catalytic coefficients with and without A7, "
        "one NADH oxidized per T at unit enzyme, NADH and Q."
    )
    accessory: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    stable: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    qh2: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    free_access = share(accessory, capacity=ceiling * accessory, grant=proportional)
    core_access = share(core, capacity=ceiling * core, grant=proportional)
    # Retirement here and wear in l03_n_module_salvage both draw.
    stable_access = share(stable, capacity=ceiling * stable, grant=proportional)
    stabilize = cycle(
        rate=association * accessory * core,
        per_cycle=[spend(1, accessory), spend(1, core), form(1, stable)],
        publish_extent=True,
    )
    oxidize = cycle(
        rate=activity * (core + stable) * reduced * q,
        per_cycle=[spend(1, reduced), spend(1, q), form(1, oxidized),
                   form(1, qh2), form(4, drive)],
        publish_extent=True,
    )


a7 = cell.stock(matrix, "free_ndufa7", U)
partners = cell.stock(matrix, "complex_i_partners_before_acp", U)
precursor = cell.stock(matrix, "complex_i_precursor_before_a8", U)
core = cell.stock(matrix, "complex_i_without_a7", U)
stable = cell.stock(matrix, "complex_i_with_a7", U)
entry = RespiratoryEntry(accessory=a7, core=core, stable=stable, reduced=nadh,
                         oxidized=nad, q=ubiquinone, qh2=ubiquinol, drive=gradient)
core_supply = synthesis(partners, 0.2 * U / T, source="Assume partner sets before ACP allocation.")
parts: tuple[Component, ...] = (
    entry, core_supply,
    synthesis(a7, 0.2 * U / T, source="Illustrative imported A7 supply matching new complexes."),
    degradation(a7, 0.2 / T, source="Assume mean unbound lifetime 5 T."),
    degradation(core, 0.2 / T, source="Assume unstabilized lifetime 5 T."),
    degradation(stable, 0.1 / T, source="Co-retire bound A7 and complex after mean 10 T."),
)
# Equal active fractions with a free reserve, all amounts synthetic.
start: dict[Stock, Quantity] = {partners: 1 * U, precursor: 1 * U, a7: 0.5 * U, core: 0.5 * U, stable: 0.5 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_ndufa7 = measured_lifetime("NDUFA7", a7)
parts = life_ndufa7.renew(parts)
start.update(life_ndufa7.start)
