"""Optional surface GluA1 homotetramers, without edited GluA2.

P42261, RHEA:29671 with inward calcium drive. Banumurthy et al.,
Glutamate concentration tunes AMPA receptor function through
conductance-state occupancy, Fig 7, HEK GluA1. Higher glutamate
increased relative Ca permeability. Represent this separately from
channel activation. Reuse the hippocampal GluA1 recycling mechanism
(PMC11703197) and compete with GluA4 for PRRT1.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_eaat2 import outside
from runs.contributions.l11_pkd1l3 import bath
from runs.contributions.l12_prrt1 import AmpaReturn, free
from runs.expression_inventory import cytosol
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class GluA1(Component):
    source = (
        "Assume fast glutamate equilibration with half activation at 1 U. "
        "Borrow GluA4 sodium scale. Assume calcium permeability per open "
        "channel doubles from low to high glutamate. Buffer voltage and K. "
        "No mapping from concentrations to amounts or from flux to current."
    )
    surface: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    ca_in: Stock = reads_amount(U)
    ca_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    prrt1: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    sorting = share(prrt1, capacity=limit * prrt1, grant=proportional)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    sodium = parameter(0.1 / (U * T), nonnegative=True)
    calcium = parameter(0.025 / (U * T), nonnegative=True)
    _activation = ligand / (midpoint + ligand)
    na = flow(source=na_out, target=na_in, rate=sodium * surface * _activation * na_out,
              publish_total=True)
    ca = flow(source=ca_out, target=ca_in,
              rate=calcium * surface * _activation * (1 + _activation) * ca_out,
              publish_total=True)


surface, internal, occupied = (
    cell.stock(cytosol, "gria1_" + s, U) for s in ("surface", "endosomal", "prrt1_bound")
)
channel = GluA1(surface=surface, ligand=outside, ca_in=calcium, ca_out=bath,
                na_in=sodium_in, na_out=sodium_out, prrt1=free)
recycling = AmpaReturn(exposed=surface, internal=internal, occupied=occupied,
                       free=free).named("glua1_return")
# Surface GluA1 is drawn by PRRT1-independent retrieval in l12_prrt1 and
# by the ARC-driven internalisation of l04b_arc_endocytosis, so its one
# policy sits here with the declaration.
parts: tuple[Component, ...] = (channel, recycling, Access(pool=surface).named("gria1_surface_access"))
# Closed pulse of preassembled channels. With equal external glutamate,
# vary EAAT2 and compare calcium supplied to SERCA. Conserve the sum
# of three tetramer pools and free PRRT1 plus both bound cohorts.
start: dict[Stock, Quantity] = {surface: 0 * U, internal: 0 * U, occupied: 0 * U}
