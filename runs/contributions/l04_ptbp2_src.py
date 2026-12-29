"""PMID 11003644, c-src N1 downstream control element assays.
nPTB promotes hnRNP H occupancy. Represent the existing H:F unit
as the recruited form, with nuclear KSRP permissive. This tests
enhancer assembly only, without generalizing the net direction
of PTBP2 regulation to all targets. Return PTBP2 upon H:F handoff
to the known N1 commitment. Assume skipping remains possible until
then. Compare SRRM4 at matched PTBP2 precursor for H:F availability,
N1 inclusion and TAP competition. One RNA and one PTBP2 per held
intermediate. Free PTBP2 turnover remains in l04_srrm4.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_hnrnpf as src
from runs.contributions.l04_srrm4 import ptbp2
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class NeuralRecruitment(Component):
    source = "Assume twice the basal 1/(U T) H:F capture on nPTB-bound RNA. Keep skipping at 1/T."
    held: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    skipped: Stock = reads_amount(U)
    cooperation = parameter(2 / (U * T), nonnegative=True)
    bypass = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=cooperation * held * pair,
                    per_cycle=[move(1, held, committed), spend(1, pair), form(1, factor)],
                    publish_extent=True)
    skip = cycle(rate=bypass * held, per_cycle=[move(1, held, skipped), form(1, factor)])


held = cell.stock(nucleus, "ptbp2_src_n1", U)
parts: tuple[Component, ...] = (
    Access(pool=ptbp2).named("ptbp2_neuronal_access"),
    Access(pool=held, ceiling=4 / T).named("ptbp2_src_access"),
    # Assume H:F-like unit capture and 2 T residence.
    CapPartner(cap=src.precursor, partner=ptbp2, occupied=held,
               association=1 / (U * T)).named("ptbp2_src_contact"),
    NeuralRecruitment(held=held, pair=src.pair, factor=ptbp2, committed=src.bound, skipped=src.skipped),
)
start: dict[Stock, Quantity] = {held: 0 * U}
