"""Finite CENP-B binding can accelerate entry of renewed sites into mitosis.

P07199 IC 134674 and IDA 134680 motivate centromeric DNA occupancy.
PMC4421092 reports about half the centromeric CENP-C after CENP-B loss
in human cell comparisons. Borrow only this relative abundance contrast.
Assume CENP-C availability limits presentation to the existing MIS12
cohort. A twofold rate ratio is a hypothesis, not measured timing.

Supply 1 U of renewed positions and set renewal.mitotic to one. Compare
0.2 versus 2 U free CENP-B binding units. The 1 U DNA binding capacity
is independent of the kinetochore position ledger. Neither occupancy nor
the signal creates sites. Only presentation timing changes. Treat dimers
as preformed units and the short binding cohort as closed.
"""

from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form, function,
    parameter, reads_amount, reads_flow, spend,
)
from runs import expression_sources
from runs.contributions.l07_mis18 import renewal
from runs.contributions.l07_camkmt import CamMethyl
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.protein_turnover import degradation, synthesis
from runs.nuclear_inventory import cell, nucleus


@function(units_of="baseline")
def occupied_share(baseline: Quantity, occupied: Quantity, vacant: Quantity) -> Quantity:
    total = occupied + vacant
    return baseline * (occupied / total) if total.value else 0 * baseline


class CenpbBinding(Component):
    source = "PMC4421092. Assume unit-input association in 1 T and 2 T mean residence."
    free: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    transfer: Flow = reads_flow(U / T)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    gain = parameter(1, nonnegative=True)
    bind = cycle(
        rate=association * free * vacant,
        per_cycle=[spend(1, free), spend(1, vacant), form(1, occupied)],
    )
    detach = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, free), form(1, vacant)],
    )
    present = control(
        target=transfer,
        replace=transfer.baseline + gain * occupied_share.of(transfer.baseline, occupied + marked, vacant),
    )


cenpb = cell.stock(nucleus, "free_cenpb_units", U)
vacant = cell.stock(nucleus, "unoccupied_cenpb_boxes", U)
occupied = cell.stock(nucleus, "occupied_cenpb_boxes", U)
start: dict[Stock, Quantity] = {cenpb: 1 * U, vacant: 1 * U, occupied: 0 * U}
# PMID 23978223 reports enrichment of alpha-N-trimethylated CENP-B
# on chromatin and stronger box binding in human cells. Follow an optional
# pulse of new monomers before dimer assembly. Keep the original dimers
# as the reference binding class. No mixed dimers over this interval.
class CenpbMethyl(CamMethyl):
    source = (
        "NTMT1 Q9BV86. Three distributive transfers per exposed terminus. "
        "Reuse the illustrative CAMKMT single-transfer rate and SAM/SAH "
        "balance for each step. No lysine side-chain modification here."
    )


class MarkedBoxes(Component):
    source = (
        "PMID 23978223. Assume twofold faster association, with original "
        "release and unit-input dimer assembly scales. Resolve only fully "
        "marked and unmodified dimer entry, assuming slow assembly of "
        "partially modified intermediates."
    )
    unmodified: Stock = reads_amount(U)
    reference: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    pair = parameter(0.5 / (U * T), nonnegative=True)
    on_rate = parameter(2 / (U * T), nonnegative=True)
    off_rate = parameter(0.5 / T, nonnegative=True)
    plain = cycle(rate=pair * unmodified * unmodified,
                  per_cycle=[spend(2, unmodified), form(1, reference)])
    assemble = cycle(rate=pair * monomer * monomer,
                     per_cycle=[spend(2, monomer), form(1, dimer)])
    bind = cycle(rate=on_rate * dimer * available,
                 per_cycle=[spend(1, dimer), spend(1, available), form(1, bound)])
    detach = cycle(rate=off_rate * bound,
                   per_cycle=[spend(1, bound), form(1, dimer), form(1, available)])


ntmt1 = cell.stock(nucleus, "active_ntmt1", U)
chain = tuple(cell.stock(nucleus, f"cenpb_alpha_me{i}", U) for i in range(4))
dimer = cell.stock(nucleus, "cenpb_trimethylated_dimer", U)
marked = cell.stock(nucleus, "cenpb_trimethylated_boxes", U)
binding = CenpbBinding(free=cenpb, vacant=vacant, occupied=occupied, marked=marked,
                       transfer=renewal.present)
# Box balance includes both bound populations. Count two chains and six
# SAM-derived methyl groups per fully marked dimer whether bound or free.
start.update({s: 0 * U for s in (*chain, dimer, marked)})
start[ntmt1] = 1 * U
parts: tuple[Component, ...] = (
    binding,
    *(CenpbMethyl(enzyme=ntmt1, donor=sam, spent=sah, before=chain[i], after=chain[i+1])
      .named(f"cenpb_ntmt1_{i+1}") for i in range(3)),
    MarkedBoxes(unmodified=chain[0], reference=cenpb, monomer=chain[3],
                dimer=dimer, available=vacant, bound=marked),
    RemodelerAccess(pool=chain[0]).named("cenpb_monomer_access"),
    RemodelerAccess(pool=vacant).named("cenpb_box_access"),
    synthesis(ntmt1, 0.05 * U / T, source="Assume 1 U reference NTMT1."),
    degradation(ntmt1, 0.05 / T, source="Borrow CAMKMT 20 T turnover scale."),
)


# NTMT1 (UniProt Q9BV86, RHEA:54712) supplies the nucleus pool read by CenpbMethyl.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_ntmt1 = measured_lifetime("NTMT1", ntmt1)
parts = life_ntmt1.renew(parts)
start.update(life_ntmt1.start)
expression_birth = expression_sources.replace_supply(
    parts, "NTMT1", life_ntmt1.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
