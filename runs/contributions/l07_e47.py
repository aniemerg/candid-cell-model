"""Resolve E47 dimer availability before CDH1 occupancy.

R-HSA-9765756 supports TCF3/E47 repression through E-box binding.
PMID 23555842 reports E47-ID1 interaction and absence of ID1 from
promoter-bound E47. Select a homodimer as the competent species.
Allow ID1 to partition soluble E47 only. Exclude other E proteins
and do not infer a net cellular effect of ID1.

One chain enters the ID1 complex and two enter each free or promoter-
bound homodimer. Under limiting E47 the two reactions compete. An
occupied site leaves the shared basal CDH1 transcription route and
cannot be counted again by KLF4 or ZEB2. Use closed input cohorts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions.l04_zeb2 import PairedFootprint, vacant
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class E47Pairing(Component):
    source = "Assume TFAP2A 1/(U T) dimerization with statistical factor absorbed and 2 T dwell."
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=k * chain * chain, per_cycle=[spend(2, chain), form(1, dimer)])
    split = cycle(rate=off * dimer, per_cycle=[spend(1, dimer), form(2, chain)])


class Id1Capture(BAF45Binding):
    source = "PMID 23555842. Borrow homodimer exchange scales."


class E47Footprint(PairedFootprint):
    source = "R-HSA-9765756. Assume ZEB2-like accessible occupancy and complete repression while held."


chain, dimer, inhibitor, held, bound = (cell.stock(nucleus, key, U) for key in (
    "free_tcf3_e47", "e47_homodimer", "free_id1", "id1_e47", "cdh1_e47_dimer",
))
parts: tuple[Component, ...] = (
    E47Pairing(chain=chain, dimer=dimer),
    Id1Capture(scaffold=chain, partner=inhibitor, assembled=held),
    E47Footprint(free=dimer, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=chain).named("e47_monomer_access"),
    # Nuclear ID1 is drawn by this capture, by the CLOCK and BMAL1 pairs
    # of l07_id1 and by the loss that came with the CREB1-driven gene in
    # l04b_id1_creb1, so its one policy sits here with the declaration.
    RemodelerAccess(pool=inhibitor).named("nuclear_id1_access"),
    RemodelerAccess(pool=dimer).named("e47_pair_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (chain, dimer, inhibitor, held, bound)}
