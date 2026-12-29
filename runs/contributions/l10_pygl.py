"""Optional liver PYGL-a cohort replaces the generic phosphorylase
pulse for this comparison. At fixed linear residues, more enzyme feeds
PGM1. UDP-glucose both supplies synthase and attenuates breakdown.
Each shortened unit and free phosphate give one glucose 1-phosphate.
Buffer PLP and assume few branch obstacles during this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_glycogen import glycogen, udp_glucose
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HepaticPhosphorolysis(Component):
    source = (
        "P06737 RHEA:41732. Recombinant human liver phosphorylase a "
        "(doi:10.1152/ajpendo.00425.2001) retains 77% activity with "
        "0.5 mM UDP-glucose at 1 mM Pi, 67% at 5 mM Pi. Fit only "
        "the former to K/(K+I), K=1.67 mM, assumed 1 mM/U locally. "
        "Ignore other effectors. Match l05_ppp1r3e dilute scale. "
        "No time mapping from hepatocyte half-life PMID 29449567."
    )
    enzyme: Stock = reads_amount(U)
    residues: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    midpoint = parameter(1.67 * U, within=(0.001, 1000))
    shorten = cycle(
        rate=activity * enzyme * residues * pi * midpoint / (midpoint + inhibitor),
        per_cycle=[spend(1, residues), spend(1, pi), form(1, product)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_liver_pygl_a", U)
route = HepaticPhosphorolysis(enzyme=active, residues=glycogen, pi=phosphate_c,
                              product=g1p, inhibitor=udp_glucose)
parts: tuple[Component, ...] = (
    route, Access(pool=glycogen).named("linear_glycogen_access"),
    synthesis(active, 0 * U / T, source="Preactivated hepatic PYGL only."),
    degradation(active, 0.05 / T, source="Assume 20 T persistence of this cohort."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
