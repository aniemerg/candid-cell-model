"""PMID 20890297, MDCK apical initiation. Transfer Rab8A and
exocyst dependence to a polarized epithelial pulse with permissive
Rab11A. Compare PAR6G:PRKCI incorporation and competing vesicle
tethering with matched Rabin8. One positioning unit retains one
GTP-Rab8A and exocyst. Loaded also retains one PAR3. Leave GTP
hydrolysis to the shared free Rab8A reset.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_polarity import par3, partners, junction
from runs.contributions.l08_rabin8 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_exocyst import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApicalPosition(SkaPairing):
    source = ("Effective co-recruitment without requiring direct binding. "
              "Borrow reversible 1 T unit encounter and 2 T residence "
              "for positioning and PAR3 capture.")


class ApicalHandoff(Component):
    source = (
        "Use the existing PAR junction as destination and borrow "
        "JAM handoff 2/(U T). Recycle tether and Rab intact. Ignore "
        "Tuba modulation and membrane fusion during scaffold targeting."
    )
    loaded: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    transfer = parameter(2 / (U * T), nonnegative=True)
    deposit = cycle(rate=transfer * loaded * partners,
                    per_cycle=[move(1, loaded, junction), spend(1, partners),
                               form(1, tether), form(1, rab)], publish_extent=True)


site = cell.stock(cytosol, "apical_rab8a_gtp_exocyst", U)
loaded = cell.stock(cytosol, "apical_rab8a_gtp_exocyst_par3", U)
parts: tuple[Component, ...] = (
    ApicalPosition(first=active, second=free, pair=site).named("rab8a_exocyst_position"),
    ApicalPosition(first=site, second=par3, pair=loaded).named("apical_par3_capture"),
    Access(pool=site).named("rab8a_exocyst_access"),
    Access(pool=loaded).named("apical_exocyst_par3_access"),
    ApicalHandoff(loaded=loaded, partners=partners, junction=junction, tether=free, rab=active),
)
start: dict[Stock, Quantity] = {site: 0 * U, loaded: 0 * U}
