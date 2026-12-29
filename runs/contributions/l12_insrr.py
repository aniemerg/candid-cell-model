"""P14616 RHEA:10596. Conditional membrane IRR pulse.

PMID 21641549 reports rapid reversible receptor activation at alkaline
extracellular pH. PMID 28438671 finds IRS1 phosphorylation without
detectable Akt activation in MIN6 cells. Borrow the substrate, leaving
the tyrosine unresolved. Use only a receptor-engaged IRS1 pool here.
Do not label its product Y612 or infer PI3K activation. Compare insulin
access to free IRS1 over a short overlapping pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_tns2 import bare
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlkalineReceptor(Component):
    source = (
        "Start after autophosphorylation with one representative phosphate "
        "per active dimer. Assume 1 T deactivation after the external cue "
        "ends. Allow one IRS1 docking site. At unit inputs borrow insulin "
        "receptor capture and transfer scales. Assume phosphorylated IRS1 "
        "remains associated until effective dephosphorylation over 1 T. "
        "Buffer water and protons. No conversion from bicarbonate to pH."
    )
    receptor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(substrate, capacity=limit * substrate, grant=proportional)
    capture = parameter(2 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    reversal = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * substrate * receptor,
                 per_cycle=[move(1, receptor, engaged), spend(1, substrate)])
    write = cycle(rate=activity * engaged * atp,
                  per_cycle=[move(1, engaged, marked), move(1, atp, adp)], publish_extent=True)
    clear = cycle(rate=reversal * marked,
                  per_cycle=[move(1, marked, receptor), form(1, substrate), form(1, pi)])
    reset = cycle(rate=reversal * receptor, per_cycle=[move(1, receptor, spent), form(1, pi)])


receptor, spent, engaged, marked = (
    cell.stock(cytosol, name, U) for name in (
        "surface_active_insrr", "surface_inactive_insrr", "insrr_irs1", "insrr_phospho_irs1",
    )
)
route = AlkalineReceptor(receptor=receptor, spent=spent, substrate=bare, engaged=engaged,
                         marked=marked, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
# Both complexes count one IRS1 and one dimer. Marked has two phosphates.
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, spent, engaged, marked)}
