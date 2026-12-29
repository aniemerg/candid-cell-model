"""Human-GEM 2.2.0 MAR00249 (CC BY 4.0), RHEA:33616.
Compare SCD1 oleoyl output and CPT1 delivery at matched stearate
pulse as free CoA varies. Count one C18 chain per bath, internal
acid and ester unit. Activation sequesters one CoA and converts
one ATP to AMP and PPi. Exclude matrix ACOT2 product.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_linoleate_cpt import LongAcidActivation, ligase, cyt_coa, atp_c, amp, ppi
from runs.contributions.l03_palmitoleate_return import FreeMonoenePassage
from runs.contributions.l06_scd5 import stearoyl
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StearateActivation(LongAcidActivation):
    source = (
        "P33121. Assume shared ACSL1 capacity in the dilute regime "
        "at the palmitate scale 1/(U³ T), buffered Mg. Hepatocyte "
        "82.6 and 93.9 h half-lives (PMID 29449567 row 73) do not "
        "calibrate T. Retain existing ACSL1 supply and loss."
    )


class StearatePassage(FreeMonoenePassage):
    source = (
        "Select the mobile unbound fraction only. Borrow effective "
        "palmitoleate exchange at 0.5/T with equal effective volumes."
    )


bath = cell.stock(cytosol, "extracellular_stearate", U)
acid = cell.stock(cytosol, "stearate", U)
parts: tuple[Component, ...] = (
    StearatePassage(bath=bath, free=acid),
    Access(pool=acid).named("cytosolic_stearate_access"),
    StearateActivation(enzyme=ligase, acid=acid, free=cyt_coa, acyl=stearoyl,
                       atp=atp_c, amp=amp, ppi=ppi),
)
start: dict[Stock, Quantity] = {bath: 0 * U, acid: 0 * U}
