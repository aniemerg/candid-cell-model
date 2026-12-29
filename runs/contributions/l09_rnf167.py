"""Q9H6Y7 and PMID 33594058, human cell studies of AKT-dependent
CASTOR1 recognition. Borrow reaction order only for a conditional
AKT pulse. Assume access to free cytosolic dimers at the lysosomal
surface. Keep GATOR2-bound material protected until release.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_brf1_akt import active as akt
from runs.contributions.l08_castor1 import sensor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SensorPriming(Component):
    source = (
        "Assume rapid symmetric marking and dimer separation, yielding "
        "two marked subunits per dimer. Use the 1 T AKT scale at unit "
        "inputs. Assume rapid reassociation after phosphatase action "
        "with effective 0.5/(U T) recovery. Each subunit requires a "
        "separate ubiquitin package and proteasome slot."
    )
    kinase: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    recovery = parameter(0.5 / (U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * dimer * atp,
                 per_cycle=[spend(1, dimer), move(2, atp, adp), form(2, primed)])
    restore = cycle(rate=recovery * primed * primed,
                    per_cycle=[spend(2, primed), form(1, dimer), form(2, pi)])


ligase = cell.stock(cytosol, "lysosomal_surface_rnf167", U)
primed = cell.stock(cytosol, "phospho_castor1_subunits", U)
tagged = cell.stock(cytosol, "tagged_castor1_subunits", U)
bound = cell.stock(cytosol, "proteasome_castor1", U)
products = cell.stock(cytosol, "castor1_subunit_peptides", U)
parts: tuple[Component, ...] = (
    SensorPriming(kinase=akt, dimer=sensor, primed=primed, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=sensor).named("castor1_dimer_access"),
    Access(pool=primed).named("castor1_subunit_access"),
    Tagging(ligase=ligase, donor=donor, client=primed, tagged=tagged).named("tag_castor1"),
    Delivery(extracted=tagged, available=free, occupied=bound).named("deliver_castor1"),
    Process(bound=bound, free=free, products=products).named("process_castor1"),
    synthesis(ligase, 0.1 * U / T, source="Assume arrival matching RNF152."),
    degradation(ligase, 0.1 / T, source="Borrow RNF152 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {
    ligase: 1 * U, primed: 0 * U, tagged: 0 * U, bound: 0 * U, products: 0 * U,
}
