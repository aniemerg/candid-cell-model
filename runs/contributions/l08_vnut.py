"""Q9BYT1 PMID 18375752, reconstitution and PC12 cell release.
doi:10.1152/physiol.00033.2012 reports 0.8 mM ATP Km and chloride
dependence. Assume 1 mM/U ATP. Use a short positive-inside vesicle
potential clamp, without coupling proton movement to cargo. No ATP
hydrolysis by VNUT. Treat chloride as permissive, not consumed.

Compare ENTPD2 and P2X3 after an intracellular calcium pulse. Count
one ATP tracer per loaded or primed vesicle equivalent and three
per open or inactive P2X3. Include delivered membrane in vesicle
balance. Separate SNARE recovery ATP costs from transported ATP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l06_p2rx1 import atp
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l11_exocyst import ready, cis
from runs.contributions.l11_syt10 import Syt10Release
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NucleotideLoading(Component):
    source = (
        "One empty vesicle equivalent admits one ATP tracer. Assume "
        "rapid access by active sites, 1/T turnover with saturated ATP "
        "and chloride at unit empty capacity. Assume chloride midpoint "
        "1 U. Ignore other nucleotides."
    )
    carrier: Stock = reads_amount(U)
    chloride: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    km = parameter(0.8 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=activity * carrier * empty * substrate / (km + substrate)
                 * chloride / (1 * U + chloride),
                 per_cycle=[move(1, empty, loaded), spend(1, substrate)], publish_extent=True)


class NucleotideRelease(Syt10Release):
    source = (
        "Borrow only the effective one-Ca priming and common SNARE "
        "fusion law from the IGF1 cohort without assigning SYT10. "
        "Assume a preassociated sensor. Ignore membrane return."
    )


active, empty, loaded, primed, delivered = (
    cell.stock(cytosol, "vnut_" + name, U)
    for name in ("active_sites", "empty", "atp_loaded", "atp_primed", "delivered")
)
loading = NucleotideLoading(carrier=active, chloride=chloride_in, empty=empty,
                            loaded=loaded, substrate=atp_c)
release = NucleotideRelease(ca=calcium, loaded=loaded, primed=primed, delivered=delivered,
                            released=atp, ready=ready, cis=cis)
parts: tuple[Component, ...] = (
    loading, release,
    synthesis(active, 0 * U / T, source="Optional vesicle loading cohort."),
    degradation(active, 0.1 / T, source="Borrow VGLUT1 10 T site lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, empty, loaded, primed, delivered)}

parts = (*parts, *shared_draws(active, empty))
