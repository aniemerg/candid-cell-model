"""Compare CDON capture and competing CDH1 loading at fixed ER CDH2,
PI4P and GABARAP as PX-RICS varies. Include paired ER, licensed,
coated, inbound and Golgi cargo in both CDH2 and CTNNB1 totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l01_cdon as contact, l11_copii as coat
from runs.contributions.l01_kif5a import adaptor
from runs.contributions.l05_orp6 import er_pi4p
from runs.contributions.l11_arhgap1 import gtp, gdp, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PxRicsExport(Component):
    source = (
        "A7KAX9 PMIDs 17663722, 18451111 PX-RICS isoform has weak "
        "GAP activity and supports N-cadherin/beta-catenin export "
        "with PI4P, GABARAP and CDC42. Assume one productive CDC42 "
        "hydrolysis per eligible pair, water buffered. Rapid GABARAP "
        "and PI4P availability at assumed 1 U half-points. At saturating "
        "partners and unit cargo take 0.2 times p50RhoGAP activity. "
        "Borrow CDH1 precursor association. Use generic COPII scale "
        "and lump prodomain processing into surface transit."
    )
    er: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(0.2 / (U * U * T), nonnegative=True)
    capture = cycle(rate=binding * er * beta, per_cycle=[move(1, er, paired), spend(1, beta)])
    license = cycle(
        rate=hydrolysis * gap * active * paired * lipid / (lipid + 1 * U)
             * adaptor / (adaptor + 1 * U),
        per_cycle=[move(1, paired, ready), move(1, active, resting), form(1, pi)],
        publish_extent=True,
    )


gap, er, paired, ready, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_px_rics", "er_cdh2", "er_cdh2_ctnnb1", "licensed_cdh2_ctnnb1",
        "copii_cdh2_ctnnb1", "outbound_cdh2_ctnnb1", "golgi_cdh2_ctnnb1",
    )
)
parts: tuple[Component, ...] = (
    PxRicsExport(er=er, beta=contact.beta, paired=paired, gap=gap, lipid=er_pi4p,
                 adaptor=adaptor, active=gtp, resting=gdp, pi=phosphate_c, ready=ready),
    coat.Budding(cargo=ready, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("cdh2_budding"),
    coat.SurfaceDelivery(arrived=golgi, exposed=contact.pair).named("cdh2_delivery"),
    synthesis(gap, 0 * U / T, source="Optional PX-RICS pulse."),
    degradation(gap, 0.1 / T, source="Borrow 10 T ARHGAP21 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
