"""R-HSA-399936 and PMID 16286926. Sema3A-dependent FARP2 release
in neurons sequesters PIPKIgamma661 from talin. Compare surface PIP2,
AP2 loading and beta1-talin occupancy across FARP2 pulses. Include
both complexes in kinase totals and trapped FARP2 in the GEF total.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ap2_pip5k import SurfacePipKinase, free, pm_pi4p, pip2, atp_c, adp_c
from runs.contributions.l12_farp2 import active
from runs.contributions.l12_krit1 import talin, attached, filament, tail
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FarpTrap(SkaPairing):
    source = ("Assume 1:1 capture outside adhesion sites with negligible "
              "local catalysis or Rac exchange until release. Borrow AP2 "
              "1/(U T) binding and 2 T residence.")


class TalinKinase(SurfacePipKinase):
    source = ("PMID 12422220. Borrow AP2 surface PI4P phosphorylation "
              "and docking kinetics for the same kinase at talin.")


class TalinHandoff(Component):
    source = (
        "Assume PIP2-facilitated beta1 binding displaces kinase in a "
        "single step. Borrow KRIT1 capture scale with lipid half-response "
        "at 1 U. Read PIP2 as a local signal, with no net consumption."
    )
    pair: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    rate_constant = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=rate_constant * pair * tail * polymer * lipid / (1 * U + lipid),
                     per_cycle=[move(1, pair, occupied), spend(1, tail), form(1, kinase)],
                     publish_extent=True)


trapped = cell.stock(cytosol, "farp2_pip5k1c", U)
pair = cell.stock(cytosol, "talin1_pip5k1c", U)
parts: tuple[Component, ...] = (
    FarpTrap(first=active, second=free, pair=trapped),
    TalinKinase(kinase=free, site=talin, bound=pair, substrate=pm_pi4p,
                product=pip2, atp=atp_c, adp=adp_c),
    Access(pool=pair).named("talin_kinase_access"),
    TalinHandoff(pair=pair, tail=tail, polymer=filament, lipid=pip2, kinase=free, occupied=attached),
)
start: dict[Stock, Quantity] = {trapped: 0 * U, pair: 0 * U}
