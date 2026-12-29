"""Q4AE62, RHEA:12885. Reconstituted Q glycosylation (PMID
37992713): QTMAN accepts Q34 tRNA-Asp and GDP-mannose. At the
illustrative TGT scale 1 U = 1 µM, apparent Km values of 78 nM
and 69 µM give 0.078 U and 69 U. Assume independent saturation and
1/T maximum turnover per active unit. Borrow the shared exchange
kinetics for an optional Asp cohort distinct from His/Asn.

Allow both Q and manQ to reach DARS1 at 1/T. Track the modification
by transfer extent after handoff. No claim that charging requires
mannosylation. Each addition draws one donor from the fucose and ER
branches and returns GDP. Buffer H+."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow, move, share, proportional
from runs.contributions.l06_queuine import BaseExchange, tgt, queuine, guanine
from runs.contributions.l04_dars1 import free
from runs.contributions.l12_gmds import mannose
from runs.contributions.l10_cyclase import gdp


class AspMannosylation(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    manq: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    base_access = share(base, capacity=ceiling * base, grant=proportional)
    fate = share(q, capacity=ceiling * q, grant=proportional)
    transfer = cycle(
        rate=turnover * active * q / (q + 0.078 * U) * donor / (donor + 69 * U),
        per_cycle=[move(1, q, manq), spend(1, donor), form(1, gdp)], publish_extent=True,
    )
    unmodified_sugar = flow(source=q, target=free, rate=delivery * q)
    handoff = flow(source=manq, target=free, rate=delivery * manq, publish_total=True)


active = cell.stock(cytosol, "active_qtman", U)
g = cell.stock(cytosol, "asp_g34_trna", U)
q = cell.stock(cytosol, "asp_q34_trna", U)
manq = cell.stock(cytosol, "asp_manq34_trna", U)
reaction = AspMannosylation(
    active=active,
    q=q,
    manq=manq,
    base=queuine,
    donor=mannose,
    gdp=gdp,
    free=free,
)
parts: tuple[Component, ...] = (reaction, 
    BaseExchange(enzyme=tgt, base=queuine, substrate=g, modified=q, displaced=guanine).named("asp_q34"),
    *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    g: 0 * U,
    q: 0 * U,
    manq: 0 * U,
}
