"""O15146 R-HSA-2467633. Use untethered agrin-LRP4-MuSK ternaries
from l02_agrn_lrp4. PMC2964755 supports recruitment of DOK7 after
MuSK phosphorylation, two DOK7 tyrosine marks and CRK capture in
muscle. Assume juxtaposition of two occupied receptors, one effective
priming phosphate per MuSK, one DOK7 per chain, and direct transfer
of both DOK7 marks by the paired kinases. Buffer Mg and protons.

Compare mobile CRK for BCAR1 and agrin available for matrix capture
after varying MuSK pair delivery. Resolve a single early activation
round. Count two agrins, LRP4 and MuSK each per dimer, plus two DOK7
once recruited. Use one effective CRK set as in l02_cas. Bound cohorts
remain stable except for CRK exchange during this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_agrn_lrp4 import pair, bound
from runs.contributions.l02_cas import crk
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MuskDocking(Component):
    source = __doc__
    unit: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    dok: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    # Unit encounter and per-chain transfer scales. Assume concerted
    # DOK7 capture. Borrow 2 T CRK residence from PTK6.
    binding = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    pair_up = cycle(rate=binding * unit * unit / 2, per_cycle=[spend(2, unit), form(1, dimer)])
    prime = cycle(rate=transfer * dimer * atp,
                  per_cycle=[move(1, dimer, primed), move(2, atp, adp)])
    dock = cycle(rate=capture * primed * dok * dok,
                 per_cycle=[move(1, primed, active), spend(2, dok)])
    mark = cycle(rate=transfer * active * atp / 2,
                 per_cycle=[move(1, active, marked), move(4, atp, adp)], publish_extent=True)
    recruit = cycle(rate=binding * marked * adaptor,
                    per_cycle=[move(1, marked, occupied), spend(1, adaptor)], publish_extent=True)
    release = cycle(rate=off * occupied, per_cycle=[move(1, occupied, marked), form(1, adaptor)])


dimer, primed, dok, active, marked, occupied = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "agrn_lrp4_musk_dimer", "primed_agrn_lrp4_musk_dimer", "mobile_dok7",
        "musk_dok7_dimer", "musk_phospho_dok7_dimer", "musk_phospho_dok7_crk",
    )
)
parts: tuple[Component, ...] = (
    MuskDocking(unit=bound, dimer=dimer, primed=primed, dok=dok, active=active, marked=marked,
                adaptor=crk, occupied=occupied, atp=atp_c, adp=adp_c),
    Access(pool=dok).named("dok7_access"),
    *(synthesis(s, 0 * U / T, source="Optional delivery of receptor pairs and DOK7.") for s in (pair, dok)),
    *(degradation(s, 0.05 / T, source="Assume free 20 T lifetime, twice ligand residence.") for s in (pair, dok)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
