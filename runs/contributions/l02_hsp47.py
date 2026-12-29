"""Reserve HSP47 on folded procollagen and release at ER exit.

R-HSA-2022073 P50454. PMC3421173 supports triple-helix recognition.
Follow mouse osteoblast imaging (PMC8932071) in releasing HSP47
before type I export. Extend that sorting choice to type III as a
comparison, leaving possible post-ER release unresolved. Each tracked
trimer has one effective site, not a measured binding multiplicity.
No assumption that all trimers must use HSP47.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions import l02_fkbp10 as proc, l02_plod2 as hydroxy, l02_fkbp14 as third
from runs.contributions.l11_copii import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Hsp47Supply(Component):
    source = "Allow three reference trimer demands plus free turnover."
    available: Stock = reads_amount(U)
    limit = parameter(4 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)


class TripleHelixSorting(Component):
    source = (
        "Assume unit-input 1 T association and 2 T residence without "
        "export. Use 1.5 times l11_copii capture to represent facilitated "
        "delivery of protected trimers to exit sites. A factor of one "
        "tests sorting with no kinetic advantage. Preserve existing "
        "unassisted budding and the common uncoating/release sequence."
    )
    free: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    export = parameter(0.9 / (U * T), nonnegative=True)
    advantage = parameter(1.5, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(folded, capacity=limit * folded, grant=proportional)
    bound_access = share(held, capacity=limit * held, grant=proportional)
    bind = cycle(rate=capture * free * folded,
                 per_cycle=[move(1, folded, held), spend(1, free)])
    release = cycle(rate=off * held, per_cycle=[move(1, held, folded), form(1, free)])
    handoff = cycle(rate=export * advantage * held * coat,
                    per_cycle=[move(1, held, loaded), spend(1, coat), form(1, free)],
                    publish_extent=True)


active = cell.stock(cytosol, "er_free_serpinh1", U)
# PMID 29449567 row 4305 primary hepatocyte 180.432 and 164.165 h
# do not set a lifetime in T or specify the free osteoblast fraction.
parts: tuple[Component, ...] = (
    Hsp47Supply(available=active),
    synthesis(active, 0.05 * U / T, source="Assume balanced unit ER delivery."),
    degradation(active, 0.05 / T, source="Match illustrative free P3H1 lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
# Held trimer and its coated form by label, for the escorted exit of l02_hsp47_ergic.
escorts: dict[str, tuple[Stock, Stock]] = {}
for label, folded, loaded in (
    ("i_lys", proc.ready, proc.loaded),
    ("i_hyl", hydroxy.ready, hydroxy.loaded),
    ("iii", third.folded, third.loaded),
):
    held = cell.stock(cytosol, "er_hsp47_procollagen_" + label, U)
    start[held] = 0 * U
    escorts[label] = (held, loaded)
    parts += (TripleHelixSorting(free=active, folded=folded, held=held,
                                 coat=free, loaded=loaded).named("hsp47_" + label),)
# At fixed I inputs vary III load. Compare free HSP47 and delivery to
# BMP1. Held counts once per corresponding trimer and HSP47, never coat.
