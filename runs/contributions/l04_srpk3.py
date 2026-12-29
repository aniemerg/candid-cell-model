"""Muscle-specific option for a supplied splicing enhancer RNA.

Q9UPE1 assigns SRSF1 phosphorylation by similarity. PMC3100968
supports a phosphorylation-dependent SRSF1/U1-70K interaction and
ternary assembly with enhancer RNA. Borrow SRPK priming for SRPK3,
then require the existing nuclear CLK1 for full engagement. No
constitutive muscle signal or ACTB-specific enhancer assumed. Count
one ATP per phosphorylation stage as a lower bound on RS-domain
phosphorylation. Import is folded into priming. Hold both marks
during the observation window. Each ternary particle temporarily
removes one U1 from ACTB and ALDH2 recognition.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_clk1 as clk, l04_u1 as early, l10_exchange as energy
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class EnhancerRecognition(Component):
    source = (
        "Assume 1 T per stage at unit kinase and ATP as in CLK1. "
        "Borrow U1 recognition and exchange at unit SRSF1, "
        "pooling transient binary contacts in the association rate."
    )
    kinase: Stock = reads_amount(U)
    clk1: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    priming = parameter(1 / (U * U * T), nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    assembly = parameter(4 / (U * U * T), nonnegative=True)
    exchange = parameter(4 / T, nonnegative=True)
    import_factor = cycle(rate=priming * kinase * plain * atp,
                          per_cycle=[move(1, plain, primed), move(1, atp, adp)])
    activate = cycle(rate=activation * clk1 * primed * atp,
                     per_cycle=[move(1, primed, ready), move(1, atp, adp)])
    recruit = cycle(
        rate=assembly * ready * site * particle,
        per_cycle=[spend(1, ready), spend(1, site), spend(1, particle), form(1, bound)],
        publish_extent=True,
    )
    release = cycle(
        rate=exchange * bound,
        per_cycle=[spend(1, bound), form(1, ready), form(1, site), form(1, particle)],
    )


active = cell.stock(cytosol, "active_srpk3", U)
plain = cell.stock(cytosol, "unmodified_srsf1", U)
primed = cell.stock(nucleus, "primed_srsf1", U)
ready = cell.stock(nucleus, "hyperphosphorylated_srsf1", U)
site = cell.stock(nucleus, "available_srsf1_enhancer_rna", U)
bound = cell.stock(nucleus, "srsf1_enhancer_u1", U)
parts: tuple[Component, ...] = (
    EnhancerRecognition(kinase=active, clk1=clk.active, plain=plain, primed=primed,
                        ready=ready, site=site, particle=early.free_u1, bound=bound,
                        atp=energy.atp_c, adp=energy.adp_c),
    synthesis(active, 0 * U / T, source="Conditional muscle kinase pulse."),
    degradation(active, 0.05 / T, source="Borrow CLK1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, plain, primed, ready, site, bound)}
