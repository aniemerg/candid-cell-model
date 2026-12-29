"""Q9BZV2 RHEA:71271. Use the thiamine uptake value at external
pH 7.4 from the human transporter comparison (PMID 33008889).
At the THTR1 bath scale 2.83 µM/U, 2.36 µM gives 0.834 U. Exclude
the pH 5.5 measurement and pyridoxine transport properties.

THTR1 and THTR2 access the same finite bath in this comparison.
THTR2 exchanges one internal proton for one external thiamine.
TPK1 receives both inputs. Follow TPP delivery and PDC loading
alongside the proton pool shared with monocarboxylate transport.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l06_tpk1 import thiamine
from runs.contributions.l07_thtr1 import thiamine_out
from runs.contributions.l10_mct1 import h_in, h_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProtonThiamineExchange(Component):
    source = (
        "Assume initial inward thiamine drive and buffered external pH. "
        "Use the internal H pool for availability with 1 U midpoint. "
        "Assume THTR1 turnover at reference H and two bath pools/T "
        "shared uptake ceiling."
    )
    carrier: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    km = parameter((2.36 / 2.83) * U, within=(0.001, 1000))
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(external, capacity=ceiling * external, grant=proportional)
    uptake = cycle(rate=turnover * carrier * external / (km + external) * hi / (hi + 1 * U),
                   per_cycle=[move(1, external, internal), move(1, hi, ho)], publish_extent=True)


carrier = cell.stock(cytosol, "surface_slc19a3", U)
route = ProtonThiamineExchange(carrier=carrier, external=thiamine_out, internal=thiamine,
                               hi=h_in, ho=h_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Only the optional surface cohort."),
    degradation(carrier, 0.1 / T, source="Borrow THTR1 10 T residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
