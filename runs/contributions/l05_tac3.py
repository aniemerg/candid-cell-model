"""Q9UHF0 TAC3. Neurokinin B is split between NK3 and NK2 receptors.

The TAC3 product neurokinin B (NKB) is secreted, so it arrives from
outside as the l01_tacr3 pulse and this cell does not make it. Its
NK3 receptor route already exists there: NKB recruits resting Gq-GDP
and releases Gq-GTP to the PLC route (PMID 37391393, NKB-NK3R-Gq).

Distinct step added here: the same peptide also occupies NK2 receptor.
Tachykinin receptors accept all three mammalian tachykinins with
different potency. At NK2 the order is NKA > NKB > substance P and NKB
is a full, less potent agonist (Regoli et al. 1994, Pharmacol Rev
46:551; IUPHAR/BPS tachykinin receptor summary). Borrowed rank order,
no measured rate.

Recruited partners: free surface TACR2, taken from the pool NKA uses in
l02_tacr2, then Gq-GDP from the single resting pool of l09_mrgprx4.
Released: Gq-GTP to the existing PLC route. Second step affected: each
NKB held on TACR2 is absent from the NK3 route, and each TACR2 held by
NKB is closed to NKA and to its slow state. Conditional on a
TACR2-positive cohort. With no surface TACR2 nothing here moves.

Compare NKB-TACR3 exchange extent and NKA occupancy at equal pulses
with and without surface TACR2. Count each new state toward NKB, TACR2
and Gq totals, and ternary GDP toward guanine. Illustrative, untested.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l01_tacr3 import peptide
from runs.contributions.l02_tacr2 import surface
from runs.contributions.l09_mrgprx4 import active, resting
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeurokininBAtNK2(Component):
    source = (
        "Q9UHF0 GO:0048018. NK2 potency order NKA > NKB > SP, Pharmacol "
        "Rev 46:551. Assumed: tenfold weaker NKB affinity than the NKA "
        "scale of l02_tacr2, placed entirely in association as in "
        "l01_nlgn3. Borrowed: l01_tacr3 GDP-retaining Gq encounter, "
        "1/T releases and exchange at unit GTP. The slow NKA state of "
        "PMID 17371796 is not assumed for NKB. Unknown, not zero."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    association = parameter(0.1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    coupling = parameter(1 / (U * T), nonnegative=True)
    uncoupling = parameter(1 / T, nonnegative=True)
    activation = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    occupied_access = share(bound, capacity=ceiling * bound, grant=proportional)
    coupled_access = share(ternary, capacity=ceiling * ternary, grant=proportional)
    bind = cycle(rate=association * ligand * receptor,
                 per_cycle=[spend(1, ligand), move(1, receptor, bound)], publish_extent=True)
    unbind = cycle(rate=release * bound,
                   per_cycle=[form(1, ligand), move(1, bound, receptor)])
    capture = cycle(rate=coupling * bound * inactive,
                    per_cycle=[spend(1, inactive), move(1, bound, ternary)])
    escape = cycle(rate=uncoupling * ternary,
                   per_cycle=[form(1, inactive), move(1, ternary, bound)])
    exchange = cycle(rate=activation * ternary * donor,
                     per_cycle=[move(1, ternary, bound), form(1, engaged),
                                move(1, donor, displaced)], publish_extent=True)


occupied = cell.stock(cytosol, "nkb_tacr2", U)
coupled = cell.stock(cytosol, "nkb_tacr2_gnaq_gdp", U)
parts: tuple[Component, ...] = (
    NeurokininBAtNK2(ligand=peptide, receptor=surface, bound=occupied, ternary=coupled,
                     inactive=resting, engaged=active, donor=gtp,
                     displaced=gdp).named("l05b_nkb_tacr2_capture"),
)
# The NKB pulse and surface TACR2 keep their owners' starting amounts and policies.
start: dict[Stock, Quantity] = {occupied: 0 * U, coupled: 0 * U}
