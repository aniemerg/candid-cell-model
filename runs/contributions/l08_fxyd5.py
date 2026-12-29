"""Q96DB9 FXYD5 (dysadherin) recruits epithelial Na/K pump cores.

PMID 18263667 (Miller and Davis 2008), MDCK cells stably expressing
FXYD5: apparent Na affinity of the Na,K-ATPase up twofold, apparent
K affinity down 60%, maximal rate up twofold. FXYD5 was raised in
cystic fibrosis airway epithelia and lowered after prolonged ENaC
induction. The entry names the pump as the partner.

Free FXYD5 takes one bare alpha1 beta1 core from the l08_fxyd3
epithelial cohort. A core holds one FXYD protein, so each FXYD5
pump is one core that short or long FXYD3 cannot occupy. That is
the second step that loses supply. FXYD5 pumps then export Na and
import K with the measured shifts, drawing shared ATP. Cytosolic
Na seen by ENaC and the Na-coupled carriers falls faster.

The slow expression changes in the paper are left to the cohort
input. Dysadherin effects on E-cadherin (PMID 11756660, tumor cell
lines) are a separate context and are not modeled.

Compare sodium, ATP use and FXYD3-occupied cores at equal bare
cores with and without FXYD5. Total cores are bare plus all three
occupied forms. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l10_nak as nak
from runs.contributions.l08_fxyd3 import core
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Fxyd5Contact(Component):
    source = (
        "One FXYD per alpha-beta core. Borrow the l08_fxyd3 1/(U T) "
        "capture and 2 T residence so the regulators compete evenly. "
        "No FXYD5 binding constant has been measured."
    )
    core: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * core * regulator,
                 per_cycle=[spend(1, core), spend(1, regulator), form(1, occupied)],
                 publish_extent=True)
    release = cycle(rate=dissociation * occupied,
                    per_cycle=[spend(1, occupied), form(1, core), form(1, regulator)])


class Fxyd5Pump(Component):
    source = (
        "PMID 18263667, measured in MDCK cells: Na midpoint halved, "
        "K midpoint raised 2.5-fold (60% lower affinity), maximal rate "
        "doubled. Apply these ratios to the l08_fxyd3 bare references "
        "of 3 U cytosolic Na (Hill slope two), 2 U bath K and 0.4/(U T) "
        "at unit ATP. Three Na out and two K in per ATP. Zero voltage, "
        "linear ATP dependence, no reverse mode."
    )
    pump: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(0.8 / (U * T), nonnegative=True)
    sodium_half = parameter(1.5 * U, within=(0.001, 1000))
    potassium_half = parameter(5 * U, within=(0.001, 1000))
    _na = ni * ni
    _capacity = pump * _na / (_na + sodium_half * sodium_half) * ko / (ko + potassium_half)
    transport = cycle(rate=k * atp * _capacity,
                      per_cycle=[move(3, ni, no), move(2, ko, ki), move(1, atp, adp), form(1, pi)],
                      publish_extent=True)


free = cell.stock(cytosol, "basolateral_free_fxyd5", U)
bound = cell.stock(cytosol, "atp1a1_atp1b1_fxyd5", U)
parts: tuple[Component, ...] = (
    Fxyd5Contact(core=core, regulator=free, occupied=bound).named("l08_fxyd5_pump_contact"),
    Fxyd5Pump(pump=bound, ni=nak.sodium_in, no=nak.sodium_out, ki=nak.potassium_in,
              ko=nak.potassium_out, atp=nak.atp_c, adp=nak.adp_c,
              pi=nak.phosphate_c).named("l08_fxyd5_pump_transport"),
    Access(pool=free).named("l08_fxyd5_access"),
    # No FXYD5 translation is modeled. Expression is tissue and state
    # dependent, so the cohort is an explicit input with zero default.
    synthesis(free, 0 * U / T, source="Optional epithelial FXYD5 cohort. Zero is a default."),
    degradation(free, 0.1 / T, source="Borrow the FXYD6 pump's 10 T residence for free FXYD5."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
