"""Q5NDL2 RHEA:48904, PMID 22310717 HEK293T Notch1 EGF repeats.

Assume an ER-accessible repeat during the l05_mir449 delivery window.
One EOGT event diverts one nascent receptor, using lumenal UDP-GlcNAc
shared with POMGNT2. UDP returns to the ER pool. Preserve the same
surface delivery hazard after modification, so the mark itself does
not delay export. Pool delivered receptors under the existing saturating
Delta assumption. No assignment of an altered binding affinity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_mir449 import new, surface
from runs.contributions.l05_ugt8 import udp
from runs.contributions.l10_pomgnt2 import glcnac
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NotchGlcNAc(Component):
    source = (
        "Borrow POMGNT2 dilute transfer law, 1/T at unit partners. "
        "Choose two pools per T for competed inputs. Match 2 T "
        "mean transit of unmarked receptors. H+ buffered."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    cargo = share(precursor, capacity=limit * precursor, grant=proportional)
    donors = share(sugar, capacity=limit * sugar, grant=proportional)
    transfer = cycle(
        rate=activity * enzyme * precursor * sugar,
        per_cycle=[move(1, precursor, marked), move(1, sugar, released)],
        publish_extent=True,
    )
    deliver = flow(source=marked, target=surface, rate=transit * marked, publish_total=True)


active = cell.stock(cytosol, "er_active_eogt", U)
marked = cell.stock(cytosol, "er_notch1_o_glcnac", U)
parts: tuple[Component, ...] = (
    NotchGlcNAc(enzyme=active, precursor=new, marked=marked, surface=surface,
                sugar=glcnac, released=udp),
    synthesis(active, 0.1 * U / T, source="Assume balanced lumenal supply at 1 U."),
    degradation(active, 0.1 / T, source="Borrow POMGNT2 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, marked: 0 * U}
