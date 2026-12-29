"""MAR13083 RHEA:74112. At fixed ADO/CSAD supply and limited NADPH
compare MCT7 export with varying NADH. Both arms retain one sulfur
and each consumes one O2 and oxidizes one dinucleotide. Use the
existing cytosol-facing ER sites without changing their supply.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l02_csad import fmo, intermediate, product, oxygen, route
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_turnover import Access


class AlternativeDonor(Component):
    source = (
        "PMID 32156684 recombinant human FMO1 produced comparable "
        "taurine with either cofactor at pH 7.4. Assume equal dilute "
        "coefficients relative to the CSAD module NADPH arm, not a "
        "measured affinity ratio. Restrict to low combined cofactor "
        "occupancy. Buffer protons and water, retain flavin."
    )
    enzyme: Stock = reads_amount(U)
    sulfur: Stock = reads_amount(U)
    taurine: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    relative = parameter(1, nonnegative=True)
    oxygenate = cycle(
        rate=relative * route.oxidation * enzyme * sulfur * gas * reduced,
        per_cycle=[move(1, sulfur, taurine), spend(1, gas), move(1, reduced, oxidized)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    AlternativeDonor(enzyme=fmo, sulfur=intermediate, taurine=product, gas=oxygen,
                     reduced=nadh, oxidized=nad),
    Access(pool=intermediate).named("hypotaurine_access"),
)
start: dict[Stock, Quantity] = {}
