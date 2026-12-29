"""R-HSA-2161293 and PMID 16906757, extracellular ELN deposition.
PMID 9431995 examines recombinant human tropoelastin coacervation.
Use the reversible association then maturation described in PMID
21081222. Assume a permissive local environment during secretion.

Track chain equivalents throughout. Two chains entering the dense
phase add two equivalents there, independent of globule size. Assign
one effective l02_ltbp4 patch per committed equivalent for this
cohort, leaving globule stoichiometry unknown. Keep the separate
l02_elastin lysine cohort disjoint. At equal soluble input compare
MFAP2 occupancy and FBLN5 capture as maturation varies. Mobile plus
dense plus cumulative commitment conserves the initial pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_ltbp4 import cargo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlobuleFormation(Component):
    source = (
        "Assume pair-dependent mass transfer with unit fractional rate "
        "at 1 U, no inferred critical concentration. Use the FBLN5 escape "
        "timescale of 2 T for both redissolution and commitment so the "
        "two fates compete. Commitment precedes covalent linkage."
    )
    soluble: Stock = reads_amount(U)
    dense: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    maturation = parameter(0.5 / T, nonnegative=True)
    condense = flow(source=soluble, target=dense, rate=encounter * soluble * soluble)
    dissolve = flow(source=dense, target=soluble, rate=off * dense)
    commit = flow(source=dense, target=patch, rate=maturation * dense, publish_total=True)


soluble = cell.stock(cytosol, "external_soluble_tropoelastin", U)
dense = cell.stock(cytosol, "external_coacervated_tropoelastin", U)
parts: tuple[Component, ...] = (
    Access(pool=dense).named("coacervate_access"),
    GlobuleFormation(soluble=soluble, dense=dense, patch=cargo),
)
start: dict[Stock, Quantity] = {soluble: 0 * U, dense: 0 * U}
