"""MAR03274 RHEA:33648. Use the peroxisomal FATP2a candidate
as in MAR02802 on a finite local C16:1 pulse. Keep free acid and
ester separate from cytosolic ACSL1 stocks. Compare ACOX1 reduced
flavin and C14:1 production at matched oxygen and PMP34. One ATP
to AMP and PPi and one CoA retained per ester before oxidation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_px_fatp2 as local
from runs.contributions.l06_px_n7 import c16
from runs.nuclear_inventory import cell


class LocalPalmitoleateActivation(local.MicrosomalLigation):
    source = (
        "O14975. Transfer local pristanate dilute 0.25/(U³ T) rate "
        "to cis-9 C16 without inferring a human isoform preference. "
        "Assume shared active enzyme, available Mg and buffered H+."
    )


acid = cell.stock(local.peroxisome, "palmitoleate", U)
parts: tuple[Component, ...] = (
    LocalPalmitoleateActivation(active=local.active, acid=acid, coenzyme=local.coa,
                                ester=c16, atp=local.atp, amp=local.local_amp, ppi=local.ppi),
)
start: dict[Stock, Quantity] = {acid: 0 * U}
