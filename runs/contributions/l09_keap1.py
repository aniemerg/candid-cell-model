"""Trace an NFE2L2 pulse through CRL3–KEAP1 and common proteasomes.

R03 CPX-8107 Description and inferred 2:2:2 roster. Live-cell FLIM
(Baird, https://discovery.dundee.ac.uk/en/studentTheses/single-cell-analysis-of-keap1-nrf2-dynamics/)
supports open and closed configurations. Model sequential engagement,
requiring closure before ubiquitin transfer. Only soluble unbound NFE2L2
is considered available to other pathways. No nuclear response inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Engagement(Component):
    source = (
        "CPX-8107 GO:0043161. Assume one NFE2L2 per dimeric assembly. "
        "Borrow 1 T encounter at 1 U and 0.5/T escape from FEM1A as "
        "illustrative scales. Assume 1 T to close and one common donor "
        "package per committed factor, without resolving ubiquitin count."
    )
    ligase: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * ligase * factor,
                 per_cycle=[spend(1, ligase), spend(1, factor), form(1, single)])
    release = cycle(rate=escape * single,
                    per_cycle=[spend(1, single), form(1, ligase), form(1, factor)])
    close = flow(source=single, target=double, rate=closure * single)
    tag = cycle(rate=transfer * double * package,
                per_cycle=[spend(1, double), spend(1, package), form(1, ligase), form(1, tagged)],
                publish_extent=True)


ligase = cell.stock(cytosol, "active_crl3_keap1", U)
factor = cell.stock(cytosol, "available_nfe2l2", U)
single = cell.stock(cytosol, "open_keap1_nfe2l2", U)
double = cell.stock(cytosol, "closed_keap1_nfe2l2", U)
tagged = cell.stock(cytosol, "tagged_nfe2l2", U)
occupied = cell.stock(cytosol, "proteasome_nfe2l2", U)
products = cell.stock(cytosol, "nfe2l2_peptide_equivalents", U)
engage = Engagement(ligase=ligase, factor=factor, single=single, double=double,
                    package=donor, tagged=tagged)
parts: tuple[Component, ...] = (
    engage, p.Access(pool=ligase).named("keap1_access"), p.Access(pool=single).named("keap1_open_access"),
    # KEAP1 engagement here, the CACUL1 pause, the p300 acetylation of
    # l07_chd6 and the ATF4 dimer of l04_atf4_nfe2l2 all draw the free
    # factor, so its one policy sits here with the owner.
    p.Access(pool=factor).named("available_nfe2l2_access"),
    degradation(ligase, 0.1 / T, source="Assume 10 T free lifetime as for FEM1A."),
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_nfe2l2"),
    p.Process(bound=occupied, free=p.free, products=products).named("process_nfe2l2"),
)
# No pulse by default. Sum free, open, closed, tagged and occupied for
# intact factor. Adding peptide equivalents recovers the input pulse.
start: dict[Stock, Quantity] = {
    ligase: 0.5 * U, factor: 0 * U, single: 0 * U, double: 0 * U,
    tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
