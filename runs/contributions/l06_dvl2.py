"""O14641, PMC2532521. Apply the Dishevelled-PIP5KI pathway to
DVL2 by paralogue analogy, without claiming specificity. In a
WNT3A pulse with supplied AMER1, compare Axin retention and ORP6
exchange across DVL2 input. Each PI4P becomes one PI(4,5)P2
using one ATP. The complex holds one kinase and one DVL2 until
dissociation. No direct phosphorylation of LRP6 by Dishevelled.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_lgr6 import engaged
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l05_orp6 import pm_pi4p
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WntLipidSupply(Component):
    source = (
        "Assume rapid FZD exchange, half-maximal recruitment at "
        "1 U WNT3A-bound complexes. Resolve only inducible human "
        "PIP5KI beta activity. Borrow DVL3 1 T association at unit "
        "partners and 2 T residence. Assume 1/T turnover at unit "
        "ATP and lipid. Retain the activated complex between events."
    )
    signal: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    recruit = cycle(rate=binding * kinase * adaptor * signal / (1 * U + signal),
                    per_cycle=[move(1, kinase, paired), spend(1, adaptor)])
    detach = cycle(rate=release * paired, per_cycle=[move(1, paired, kinase), form(1, adaptor)])
    write = cycle(rate=transfer * paired * substrate * atp,
                  per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


free = cell.stock(cytosol, "available_dvl2", U)
kinase = cell.stock(cytosol, "surface_pip5k1b", U)
paired = cell.stock(cytosol, "surface_dvl2_pip5k1b", U)
parts: tuple[Component, ...] = (
    WntLipidSupply(signal=engaged, adaptor=free, kinase=kinase, paired=paired,
                   substrate=pm_pi4p, product=pip2, atp=atp_c, adp=adp_c),
    Access(pool=kinase).named("surface_pip5k1b_access"),
    synthesis(kinase, 0.1 * U / T, source="Assume unit free kinase at steady state."),
    degradation(kinase, 0.1 / T, source="Borrow 10 T surface GRK6 lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, kinase: 1 * U, paired: 0 * U}
