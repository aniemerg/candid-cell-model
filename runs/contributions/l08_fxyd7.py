"""P58549 FXYD7 takes bare alpha1 beta1 pump cores and lowers K affinity.

PMID 12093728 (Beguin 2002): FXYD7 is expressed only in brain.
In Xenopus oocytes it associates with alpha1-beta1, alpha2-beta1
and alpha3-beta1 but not alpha-beta2 pumps. In brain it is found
only with alpha1-beta isozymes. It lowers the apparent K affinity
of alpha1-beta1 and alpha2-beta1. PMID 33231612 (Meyer 2020, human
alpha1 beta1 in oocytes) reports FXYD-specific shifts of the
E1P(3Na) to E2P balance and of apparent ion affinities.

The recruited partner is the pump core. One FXYD7 occupies one bare
alpha1 beta1 core. That core is then closed to FXYD3 and FXYD5,
which is the second step that loses supply when both regulators
are present. FXYD7 pumps need more bath K for the same turnover,
so K clearance and Na export slow when bath K is low.

The only bare alpha1 beta1 pool is the one l08_fxyd3 labels
epithelial. FXYD7 is a brain protein, so this route is meant for
a run that supplies bare cores and FXYD7 without FXYD3 or FXYD5.
Sharing one pool keeps cores counted once. It does not claim the
regulators meet in one cell. The existing alpha2 beta2 cohort is
left alone, in line with the lack of beta2 association.

Compare Na, K and ATP use at equal bare cores with and without
FXYD7. Total cores add the FXYD7 form. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l10_nak as nak
from runs.contributions.l08_fxyd3 import core
from runs.contributions.l08_fxyd5 import Fxyd5Contact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Fxyd7Contact(Fxyd5Contact):
    source = (
        "PMID 12093728 association with alpha1-beta1. One FXYD per "
        "core. Borrow the 1/(U T) capture and 2 T residence used for "
        "FXYD3 and FXYD5. No binding constant has been measured."
    )


class Fxyd7Pump(Component):
    source = (
        "PMID 12093728, direction measured in oocytes: lower apparent "
        "K affinity on alpha1-beta1. The size is not in the abstract. "
        "Assume a twofold higher K midpoint, 4 U against the l08_fxyd3 "
        "bare reference of 2 U. Keep the bare 3 U Na midpoint with Hill "
        "slope two and 0.4/(U T) at unit ATP. Three Na out and two K "
        "in per ATP. Zero voltage, no reverse mode."
    )
    pump: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(0.4 / (U * T), nonnegative=True)
    sodium_half = parameter(3 * U, within=(0.001, 1000))
    potassium_half = parameter(4 * U, within=(0.001, 1000))
    _na = ni * ni
    _capacity = pump * _na / (_na + sodium_half * sodium_half) * ko / (ko + potassium_half)
    transport = cycle(rate=k * atp * _capacity,
                      per_cycle=[move(3, ni, no), move(2, ko, ki), move(1, atp, adp), form(1, pi)],
                      publish_extent=True)


free = cell.stock(cytosol, "surface_free_fxyd7", U)
bound = cell.stock(cytosol, "atp1a1_atp1b1_fxyd7", U)
parts: tuple[Component, ...] = (
    Fxyd7Contact(core=core, regulator=free, occupied=bound).named("l08_fxyd7_pump_contact"),
    Fxyd7Pump(pump=bound, ni=nak.sodium_in, no=nak.sodium_out, ki=nak.potassium_in,
              ko=nak.potassium_out, atp=nak.atp_c, adp=nak.adp_c,
              pi=nak.phosphate_c).named("l08_fxyd7_pump_transport"),
    Access(pool=free).named("l08_fxyd7_access"),
    # No FXYD7 translation is modeled. It is brain restricted, so the
    # cohort is an explicit input with zero default.
    synthesis(free, 0 * U / T, source="Optional neural FXYD7 cohort. Zero is a default."),
    degradation(free, 0.1 / T, source="Borrow the 10 T residence used for free FXYD5."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
