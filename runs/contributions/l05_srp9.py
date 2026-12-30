"""Partition SRP9/14 between cytosolic RNA and the nuclear SRP route.

P49458 PMID 7730321 describes human SRP9/14 binding 7SL and small
cytoplasmic Alu RNA. PMID 17154533 motivates nuclear preassembly.
Assume the dimer enters together with transport work implicit and
binds one 7SL already carrying SRP68/72. Compare matched SRP9 and
SRP14 pulses with and without competing cytosolic RNA, at fixed
7SL, SRP19 and SRP54. Follow cargo handoff to SEC61. Count one
pair in each bound or assembled state and throughout SRP cycling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l04_rpp40 import SubunitAccess
from runs.contributions.l06_srp19 import scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class AluLoading(Component):
    source = (
        "Borrow SRP19 encounter and transport times. Assume stable "
        "heterodimer and 2 T reversible cytoplasmic RNA occupancy."
    )
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    competing: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=encounter * small * large, per_cycle=[move(1, small, pair), spend(1, large)])
    capture = cycle(rate=encounter * competing * pair, per_cycle=[move(1, pair, occupied), spend(1, competing)])
    escape = cycle(rate=off * occupied, per_cycle=[move(1, occupied, pair), form(1, competing)])
    transport = flow(source=pair, target=imported, rate=entry * pair)
    dock = cycle(rate=encounter * precursor * imported,
                 per_cycle=[move(1, precursor, loaded), spend(1, imported)], publish_extent=True)


small, large, pair, competing, occupied = (cell.stock(cytosol, name, U) for name in (
    "free_srp9", "free_srp14", "srp9_14", "scalu_rna", "scalu_srp9_14",
))
imported = cell.stock(nucleus, "srp9_14", U)
precursor = cell.stock(nucleus, "7sl_srp68_72", U)
parts: tuple[Component, ...] = (
    AluLoading(small=small, large=large, pair=pair, competing=competing, occupied=occupied,
               imported=imported, precursor=precursor, loaded=scaffold),
    *(rule for stock, label in ((small, "srp9"), (large, "srp14")) for rule in (
        SubunitAccess(free=stock).named(label + "_access"),
        synthesis(stock, 0 * U / T, source="Optional arrival."),
        degradation(stock, 0.05 / T, source="Assume 20 T lifetime without converting hepatocyte hours."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (small, large, pair, competing, occupied, imported, precursor)}


# SRP14 (UniProt P37108, GO:0005786) supplies the cytosol pool read by AluLoading.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_srp14 = measured_lifetime("SRP14", large)
parts = life_srp14.renew(parts)
start.update(life_srp14.start)
expression_birth = expression_sources.replace_supply(
    parts, "SRP14", life_srp14.arrival, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# SRP9 (UniProt P49458, GO:0005047) supplies the cytosol pool read by AluLoading.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
life_srp9 = measured_lifetime("SRP9", small)
parts = life_srp9.renew(parts)
start.update(life_srp9.start)
expression_birth_srp9 = expression_sources.replace_supply(
    parts, "SRP9", life_srp9.arrival, route="rapid", existing_message=True,
)
parts = expression_birth_srp9.parts
start.update(expression_birth_srp9.start)
