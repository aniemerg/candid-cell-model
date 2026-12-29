"""Q969Z4. With a supplied surface RELT cohort vary WNK-primed active
SPAK and compare active MKK6, active MKK7 and the SPAK left for NKCC
marking. RELT docks active SPAK, is phosphorylated by it and, while
marked, drives the p38 and JNK kinase cascades. A docked unit holds
one RELT and one SPAK. Phosphorylation costs one ATP and returns
SPAK. The marked receptor is retained while it converts MKK6 and
MKK7, two ATP each.

Two kinds of evidence are kept apart. Demonstrated change: p38 and
JNK activation by overexpressed RELT, which needs SPAK binding. That
is the relay modeled here, off unless RELT is supplied. Physical
interaction only: TRAF1, RELL1, RELL2 and PLSCR1 binding, with no
activity change tied to them, so none is given a rate. The reported
cell death is not represented.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_wnk3 import kinase as spak
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_map3k3 import mkk6, six
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_mlk3 import resting as seven, active as mkk7
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReltRelay(Component):
    source = (
        "PMID 16530727 (Polek 2006, transfected HEK-293) RELT binds "
        "SPAK and needs that binding and SPAK kinase activity to "
        "activate p38 and JNK. PMID 16389068 (Cusick 2006, in vitro) "
        "the related OSR1 phosphorylates RELT. No site, "
        "stoichiometry or rate is reported, and no MAP3K is named. "
        "Borrowed from the RELL2 relay in l02_rell2: 1/(U T) "
        "encounter, 2 T residence, one phosphate per receptor at "
        "1/(U T) with ATP, 0.25/T removal standing for an "
        "unidentified phosphatase, and the MEKK3 dilute scale "
        "0.5/(U U T) for each MAP2K with its two ATP. Those two "
        "coefficients absorb the unidentified kinase between RELT "
        "and the MAP2Ks. Assumed: the same marked receptor serves "
        "both branches."
    )
    kinase: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    resting_six: Stock = reads_amount(U)
    active_six: Stock = reads_amount(U)
    resting_seven: Stock = reads_amount(U)
    active_seven: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    removal = parameter(0.25 / T, nonnegative=True)
    relay = parameter(0.5 / (U * U * T), nonnegative=True)
    dock = cycle(rate=encounter * kinase * receptor,
                 per_cycle=[move(1, receptor, docked), spend(1, kinase)])
    undock = cycle(rate=off * docked,
                   per_cycle=[move(1, docked, receptor), form(1, kinase)])
    phosphorylate = cycle(rate=transfer * docked * atp,
                          per_cycle=[move(1, docked, marked), form(1, kinase),
                                     move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=removal * marked,
                  per_cycle=[move(1, marked, receptor), form(1, pi)])
    to_p38 = cycle(rate=relay * marked * resting_six * atp,
                   per_cycle=[move(1, resting_six, active_six), move(2, atp, adp)],
                   publish_extent=True)
    to_jnk = cycle(rate=relay * marked * resting_seven * atp,
                   per_cycle=[move(1, resting_seven, active_seven), move(2, atp, adp)],
                   publish_extent=True)


# Owned here: the RELT states. Active SPAK, both MAP2Ks, ATP and phosphate
# keep their owners and policies (active_spak_access in l08_wnk3,
# resting_mkk6_access in l06_map3k4, resting_mkk7_access in l10_map3k3).
relt, docked, marked = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_relt", "surface_relt_spak", "surface_phospho_relt",
))
parts: tuple[Component, ...] = (
    ReltRelay(kinase=spak, receptor=relt, docked=docked, marked=marked, resting_six=six,
              active_six=mkk6, resting_seven=seven, active_seven=mkk7, atp=atp_c, adp=adp_c,
              pi=phosphate_c).named("l06_relt_spak_relay"),
    Access(pool=relt).named("l06_relt_surface_access"),
    Access(pool=docked).named("l06_relt_spak_docked_access"),
    synthesis(relt, 0 * U / T, source="Optional RELT cohort. Reported effects use overexpression."),
    degradation(relt, 0.05 / T, source="Borrow the RELL2 20 T lifetime for the free unmarked form."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
