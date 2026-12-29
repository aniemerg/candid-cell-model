"""SUMO1 occupancy at the SRC-2 nuclear receptor interaction domain.

R-HSA-4085318. PMID 12060666 reports impaired AR colocalization and
coactivation on disrupting two GRIP1 interaction-domain sites. Track
K731 and K788 as exchangeable on nuclear NCOA2, unrelated to the
cytosolic glutamate receptor adaptor. Assume stronger capture after
both transfers as a limiting case. No required PIAS2 isoform inferred
from coactivation synergy. Ignore other sites and tag loss in this pulse.

Compare 0 and 0.5 U nuclear NCOA2 at fixed ligand-bound AR. Follow
RNF6 tagging and ARA54 recruitment. Assume receptor occupancy excludes
tagging of either partner until release. Count one receptor per pair,
and one or two SUMO1 per corresponding free or receptor-bound NCOA2.
Every tag discharges a shared charged UBC9.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_znf131 import EnhancedCapture
from runs.contributions.l09_arf import charged, free
from runs.contributions.l09_rnf6 import client
from runs.nuclear_inventory import cell, nucleus


class Src2Tags(Component):
    source = "PMID 12060666. Assume 1/(U T) per vacant site as for MKL1, E3 implicit."
    bare: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=2 * k * bare * donor, per_cycle=[move(1, bare, one), move(1, donor, spent)],
                  publish_extent=True)
    second = cycle(rate=k * one * donor, per_cycle=[move(1, one, two), move(1, donor, spent)],
                   publish_extent=True)


class Src2Contact(NucleosomeContact):
    source = "Assume basal 1/(U T) recruitment and 2 T residence for zero or one SUMO1."


class Src2Enhanced(EnhancedCapture):
    source = "PMID 12060666. Borrow twofold SRC1 association gain, without a measured affinity."


states = tuple(cell.stock(nucleus, f"ncoa2_nid_sumo_{i}", U) for i in range(3))
pairs = tuple(cell.stock(nucleus, f"ar_ncoa2_nid_sumo_{i}", U) for i in range(3))
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, *pairs)}
parts: tuple[Component, ...] = (
    Src2Tags(bare=states[0], one=states[1], two=states[2], donor=charged, spent=free),
    *(Src2Contact(reader=client, free=states[i], bound=pairs[i]).named(f"src2_ar_{i}") for i in range(2)),
    Src2Enhanced(receptor=client, partner=states[2], held=pairs[2]),
    *(RemodelerAccess(pool=states[i]).named(f"src2_access_{i}") for i in range(2)),
)
