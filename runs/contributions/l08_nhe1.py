"""P19634, RHEA:29419. Human NHE1-CHP1 structure and surface
orientation (doi:10.1038/s41467-021-23496-z). Count active exchange
sites in CHP1-associated dimers. Use a nonpolarized surface pulse
or a basolateral cohort without simultaneous apical input.

OPM-P01308-P19634. INS acts upstream. PMID 25578862 concerns
LPA signaling. Use PMC2785354, insulin-responsive fibroblasts,
where Akt-dependent Ser648 phosphorylation increases NHE1
activity. Restrict to that response sign. Assume the insulin
pathway's active AKT2 can supply this Akt activity. No cardiac
extrapolation. Compare Na/K pump demand as PIP3 increases.
Count free and marked sites plus retirement. One ATP per mark,
with no dephosphorylation during the pulse.

PMIDs 11532004 and 32130622 give separate apparent sodium Km values
of 41.5 and 73 mM in the supplied record. No mM/U mapping. With
equal reference volumes, net Na entry requires Na_out * H_in above
Na_in * H_out. Count one of each ion per exchange. Cytosolic acid
removal changes MCT transport while Na entry feeds the Na/K pump.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l11_ins_akt2 import akt2, atp_c, adp_c
from runs.contributions.l09_turnover import Access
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


class MarkedExchange(SurfaceExchange):
    source = "Assume twofold faster turnover after Ser648 phosphorylation at unchanged reversal."
    entry = cycle(rate=2 * SurfaceExchange._rate * SurfaceExchange.no * SurfaceExchange.hi,
                  per_cycle=[move(1, SurfaceExchange.no, SurfaceExchange.ni),
                             move(1, SurfaceExchange.hi, SurfaceExchange.ho)], publish_extent=True)
    reverse = cycle(rate=2 * SurfaceExchange._rate * SurfaceExchange.ni * SurfaceExchange.ho,
                    per_cycle=[move(1, SurfaceExchange.ni, SurfaceExchange.no),
                               move(1, SurfaceExchange.ho, SurfaceExchange.hi)], publish_extent=True)


class AktActivation(Component):
    source = "Assume 1/T marking at unit active kinase and ATP. Buffer Mg and protons."
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(rate=activity * kinase * free * atp,
                     per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)


marked = cell.stock(cytosol, "surface_nhe1_chp1_pser648", U)
active = cell.stock(cytosol, "surface_nhe1_chp1_sites", U)
route = SurfaceExchange(carrier=active, ni=sodium_in, no=sodium_out, hi=h_in, ho=h_out).named("nhe1_surfaceexchange")
parts: tuple[Component, ...] = (
    route,
    AktActivation(kinase=akt2, free=active, marked=marked, atp=atp_c, adp=adp_c),
    # Assume a twofold increase in exchange capacity at unchanged reversal.
    MarkedExchange(carrier=marked, ni=sodium_in, no=sodium_out, hi=h_in, ho=h_out),
    Access(pool=active).named("free_nhe1_access"),
    degradation(marked, 0.1 / T, source="Same residence as unmarked NHE1."),
    synthesis(active, 0 * U / T, source="No new membrane insertion during the surface pulse."),
    degradation(active, 0.1 / T, source="Borrow NHA2 surface lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U}
