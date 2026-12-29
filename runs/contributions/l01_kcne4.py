"""Q8WWG9. Compare COPII availability and bath potassium across
KCNE4 pulses at matched Kv1.3 chain input. Add four KCNA3 chains
and one accessory unit per retained complex. Release restores the
same ER channel before coat selection. No K transport in the ER.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_kcna3 import er
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KvRetention(SkaPairing):
    source = (
        "PMID 19773357 KCNE4 association with Kv1.3 in the ER and "
        "reduced surface delivery. Isolate retention before export, "
        "omitting surface gating effects. Assume one limiting accessory "
        "contact per tetramer with 1/(U T) association and 0.5/T "
        "release. No claim of fixed physical subunit number."
    )


free = cell.stock(cytosol, "er_available_kcne4", U)
held = cell.stock(cytosol, "er_kcna3_kcne4", U)
parts: tuple[Component, ...] = (
    Access(pool=er).named("kcna3_er_access"),
    KvRetention(first=er, second=free, pair=held),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
