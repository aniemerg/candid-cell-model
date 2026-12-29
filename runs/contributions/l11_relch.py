"""Vary RELCH with equal mobile OSBP, VAPA, Rab11-GTP and ERC sterol.
Compare VAPA scaffold assembly and STARD4 loading. Include occupied
tethers in both protein totals. Count sterol once across membranes and
loaded pockets.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_asap1_fip3 import rab
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_osbp import sterol
from runs.contributions.l11_stard4 import recycling
from runs.contributions.l11_vapa_contact import osbp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EndosomalContact(Component):
    source = (
        "Q9P260 PMID 29514919 Rab11-GTP binding and sterol transfer "
        "between model RE and TGN membranes. Assume a 1:1 RELCH-OSBP "
        "tether independent of VAPA, accessible when recycling Rab11A "
        "is active (rapid equilibrium, assumed midpoint 1 U). Treat "
        "transfer as net initial influx into sterol-poor Golgi. Hold "
        "PI4P recruitment permissive, no obligatory counterflux assigned. "
        "Borrow STARD4 1/(U T) encounter and 1 T residence scales."
    )
    loose: Stock = reads_amount(U)
    pocket: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    recipient: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=binding * loose * pocket,
                 per_cycle=[move(1, loose, tether), spend(1, pocket)])
    split = cycle(rate=release * tether,
                  per_cycle=[move(1, tether, loose), form(1, pocket)])
    transfer = flow(source=donor, target=recipient,
                    rate=exchange * tether * donor * active / (active + 1 * U), publish_total=True)


free = cell.stock(cytosol, "mobile_relch", U)
bound = cell.stock(cytosol, "relch_osbp", U)
parts: tuple[Component, ...] = (
    EndosomalContact(loose=free, pocket=osbp, tether=bound, active=rab,
                     donor=recycling, recipient=sterol),
    Access(pool=free).named("relch_access"),
    Access(pool=recycling).named("erc_cholesterol_access"),
    synthesis(free, 0 * U / T, source="Optional RELCH pulse without replacement."),
    degradation(free, 0.02 / T, source="Borrow free OSBP 50 T lifetime. Protect paired cohort."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
