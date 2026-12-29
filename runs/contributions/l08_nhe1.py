"""P19634, RHEA:29419. Human NHE1-CHP1 structure and surface
orientation (doi:10.1038/s41467-021-23496-z). Count active exchange
sites in CHP1-associated dimers. Use a nonpolarized surface pulse
or a basolateral cohort without simultaneous apical input.

PMIDs 11532004 and 32130622 give separate apparent sodium Km values
of 41.5 and 73 mM in the supplied record. No mM/U mapping. With
equal reference volumes, net Na entry requires Na_out * H_in above
Na_in * H_out. Count one of each ion per exchange. Cytosolic acid
removal changes MCT transport while Na entry feeds the Na/K pump.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_mct1 import h_in, h_out
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceExchange(Component):
    source = (
        "Assume symmetric reversible occupancy with a 3 U sodium and "
        "1 U proton scale drawn from starting amounts. At unit carrier "
        "and baseline ions set each gross flux to 0.1 U/T. Ignore the "
        "regulatory pH response. Exchangeable H is not a pH measurement."
    )
    carrier: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    turnover = parameter(0.9 / T, nonnegative=True)
    _rate = turnover * carrier / ((ni + no + 3 * U) * (hi + ho + 1 * U))
    entry = cycle(rate=_rate * no * hi,
                  per_cycle=[move(1, no, ni), move(1, hi, ho)], publish_extent=True)
    reverse = cycle(rate=_rate * ni * ho,
                    per_cycle=[move(1, ni, no), move(1, ho, hi)], publish_extent=True)


active = cell.stock(cytosol, "surface_nhe1_chp1_sites", U)
route = SurfaceExchange(carrier=active, ni=sodium_in, no=sodium_out, hi=h_in, ho=h_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="No new membrane insertion during the surface pulse."),
    degradation(active, 0.1 / T, source="Borrow NHA2 surface lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
