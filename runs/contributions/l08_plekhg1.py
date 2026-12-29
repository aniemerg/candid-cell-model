"""Q9ULL1 PLEKHG1. Active FYN is held while it switches the GEF on.

PMID 35031323 (Nakano 2022, cultured cells): PLEKHG1 activates Cdc42
after activation by FYN. Activation needs the FYN SH3-SH2 region to
bind PLEKHG1 and FYN-induced tyrosine phosphorylation. Tyr-720 and
Tyr-801 matter for activation. PMID 25795300 lists PLEKHG1 among the
Rho-GEFs needed for stretch-induced endothelial reorientation.

The recruited partner is active FYN from l10_nephrin. One FYN sits
on one resting PLEKHG1, transfers two ATP phosphates, and leaves.
While bound it cannot mark nephrin motifs or its other substrates,
so PLEKHG1 competes for the kinase. The marked GEF then loads
CDC42 from the l11_fgd5 pool for the Arp2/3, Par and PAK routes.
RAC1 exchange is in the UniProt summary but not in this evidence,
so it is not coded. That is unresolved, not zero.

No phosphatase is identified. A first-order return to the resting
form releases both phosphates and stands in for it.

Compare CDC42-GTP and nephrin marking at equal active FYN with and
without a PLEKHG1 cohort. Total PLEKHG1 is resting + FYN-bound +
marked. Total FYN adds the bound form. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_nephrin import fyn
from runs.contributions.l11_fgd5 import gdp as cdc42_off, gtp as cdc42_on
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FynSwitch(Component):
    source = (
        "PMID 35031323 for the binding and phosphorylation requirement "
        "and the two tyrosines. No rate was measured. Assumed: 1/(U T) "
        "docking with 2 T residence, both sites marked in one 1/(U T) "
        "step at unit ATP, a 4 T marked lifetime ended by an "
        "unidentified phosphatase, and no activity before marking. "
        "Borrowed: the 1/(U^2 T) dilute CDC42 exchange used for other "
        "GEFs here. The kinase and the GEF are retained. Water buffered."
    )
    kinase: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    undocking = parameter(0.5 / T, nonnegative=True)
    marking = parameter(1 / (U * T), nonnegative=True)
    clearing = parameter(0.25 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=docking * kinase * resting,
                 per_cycle=[move(1, resting, docked), spend(1, kinase)], publish_extent=True)
    undock = cycle(rate=undocking * docked,
                   per_cycle=[move(1, docked, resting), form(1, kinase)])
    mark = cycle(rate=marking * docked * atp,
                 per_cycle=[move(1, docked, marked), form(1, kinase), spend(2, atp), form(2, adp)],
                 publish_extent=True)
    clear = cycle(rate=clearing * marked,
                  per_cycle=[move(1, marked, resting), form(2, pi)], publish_extent=True)
    load = cycle(rate=exchange * marked * off * donor,
                 per_cycle=[move(1, off, on), move(1, donor, released)], publish_extent=True)


resting = cell.stock(cytosol, "resting_plekhg1", U)
docked = cell.stock(cytosol, "fyn_plekhg1", U)
marked = cell.stock(cytosol, "plekhg1_py720_py801", U)
parts: tuple[Component, ...] = (
    FynSwitch(kinase=fyn, resting=resting, docked=docked, marked=marked, atp=atp_c, adp=adp_c,
              pi=phosphate_c, off=cdc42_off, on=cdc42_on, donor=gtp,
              released=gdp).named("l08_plekhg1_fyn_switch"),
    Access(pool=resting).named("l08_plekhg1_resting_access"),
    # No PLEKHG1 translation is modeled. The cohort is an explicit
    # input with zero default.
    synthesis(resting, 0 * U / T, source="Optional PLEKHG1 cohort. Zero is a default, not a measurement."),
    degradation(resting, 0.1 / T, source="Assume 10 T lifetime of the resting form only."),
)
start: dict[Stock, Quantity] = {resting: 0 * U, docked: 0 * U, marked: 0 * U}
