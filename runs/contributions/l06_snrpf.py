"""With exported U1 RNA and exhausted prepared sets, vary initial SmF.
Follow l01_smn delivery and l04_u1 recognition. Every SmF that escapes
turnover remains in an EFG unit, prepared set or downstream particle.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l01_smn import sm
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PrepareSm(Component):
    source = (
        "P62306 rows 333500, 333510. PMC1410806 describes the canonical "
        "Sm E/F/G group and D1-D2 and B-D3 pairs. Count one SmF per "
        "complete supply set. Partners are finite matched inventories, "
        "not physical E-G or four-subunit complexes. The second event "
        "earmarks both pairs for SMN, without closing a ring before RNA. "
        "Assume one T per stage at 1 U partners as in l01_smn."
    )
    subunit: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    pairs: Stock = reads_amount(U)
    prepared: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    allocation = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=association * subunit * partners,
                     per_cycle=[move(1, subunit, trimer), spend(1, partners)])
    complete = cycle(rate=allocation * trimer * pairs,
                     per_cycle=[move(1, trimer, prepared), spend(1, pairs)], publish_extent=True)


free = cell.stock(cytosol, "free_snrpf", U)
partners = cell.stock(cytosol, "sm_e_g_allotments", U)
trimer = cell.stock(cytosol, "sm_efg", U)
pairs = cell.stock(cytosol, "sm_d1d2_bd3_allotments", U)
preparation = PrepareSm(subunit=free, partners=partners, trimer=trimer, pairs=pairs, prepared=sm)
supply = synthesis(free, 0 * U / T, source="Pulse of free SmF only.")
loss = degradation(free, 0.05 / T, source="Assume free SmF lifetime of 20 T.")
parts: tuple[Component, ...] = (preparation, supply, loss)
start: dict[Stock, Quantity] = {free: 0 * U, partners: 1 * U, trimer: 0 * U, pairs: 1 * U}


# SNRPF (UniProt P62306) supplies the cytosol pool read by PrepareSm.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_snrpf = measured_lifetime("SNRPF", free)
parts = life_snrpf.renew(parts)
start.update(life_snrpf.start)
expression_birth = expression_sources.replace_supply(
    parts, "SNRPF", life_snrpf.arrival, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
