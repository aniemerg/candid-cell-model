"""Q9UMS6, PMID 20554076. Binding assays identify FLNC repeats
20-21 and alpha-actinin as myopodin partners. Human skeletal muscle
differentiation places myopodin expression before sarcomeric
alpha-actinin. Test sequential recruitment in a peripheral Z-disc
cohort. Simultaneous occupancy and binding order are hypotheses.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_actn2 import anchored
from runs.contributions.l12_flnc import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MyopodinContact(TransContact):
    source = (
        "Assume one myopodin per accessible FLNC dimer and one pair "
        "per ACTN2 dimer already anchored to titin. Match MYOZ1 "
        "encounter at 1/(U T) and mean residence of 2 T. Release "
        "the pair before either dimer can redistribute."
    )


free, pair, held = (cell.stock(cytosol, name, U) for name in (
    "sarcomeric_synpo2", "synpo2_flnc", "synpo2_flnc_actn2_pip2_zr7",
))
parts: tuple[Component, ...] = (
    MyopodinContact(receptor=free, sites=dimer, occupied=pair).named("synpo2_filamin"),
    Access(pool=pair).named("synpo2_pair_access"),
    MyopodinContact(receptor=pair, sites=anchored, occupied=held).named("synpo2_actinin"),
)
# Vary myopodin at equal FLNC and compare sarcoglycan reinforcement.
# Pair and held each retain two FLNC. Held adds two ACTN2, PIP2 and Zr7.
start: dict[Stock, Quantity] = {free: 0 * U, pair: 0 * U, held: 0 * U}
