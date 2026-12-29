"""Supply extracellular apoA-V from a PPARA-responsive promoter.

R-HSA-1989761. PMID 12637506: human primary hepatocytes treated with
Wy 14,643 or fenofibrate showed strong APOA5 mRNA induction, and
deletion and mutagenesis of the proximal promoter identified a
functional PPAR response element. The abstract gives no fold change,
so only the induced increment is modeled and its size is assumed.
Select free NCOA1 as the one coactivator and pool MED1, NCOA2,
SMARCD3, TBL1X and TBL1XR1 as permissive. Constitutive hepatic
output is not represented. That is a limit of this case and not a
measured zero.

Each chain takes one ribosome and SEC61 site and one COPII slot.
Secreted protein joins the free apoA-V that l10_apoa5 previously
received only as a pulse. There it binds ANGPTL3/8 and spares LPL, so
triolein cleavage and FATP4 input respond to PPARA. Compare a PPARA
pulse at fixed ANGPTL3/8 and LPL. Implemented without a run.

The two helpers below build the same steps for other PPARA targets.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l06_secretory as entry, l11_copii as coat
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_fabp1_ppara import Coactivation
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_cpt1a import CptSite
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_apoa5 import apo as secreted
from runs.contributions.l10_ppara import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class PparaOutput(MNTTemplate):
    source = "Borrow MNT productive weight and rapid export per coactivated PPARA element."


class SolubleEntry(entry.LuminalTransit):
    source = (
        "Soluble secreted chain. Pool targeting and signal removal with "
        "initiation as in l06_secretory. Assume 1 T unit capture and "
        "transit and a catalytic template."
    )


def ppara_message(label: str, partner: Stock, message: Stock | None = None, element: str = "ppre"):
    """One PPARA element and one coactivator feeding a new or an existing message.

    Match the FABP1 unit encounters of 1 T and 2 T residence. Assume the
    DHCR7 template scale of 0.001 U. The partner's owner shares it.
    """
    site, bound, active = (cell.stock(nucleus, f"{label}_{k}", U)
                           for k in (element, "ppara_rxr", "ppara_coactivated"))
    made: tuple[Component, ...] = (
        CptSite(free=receptor, vacant=site, bound=bound, opened=ac.opened,
                closed=ac.closed).named(f"l04_{label}_ppara_contact"),
        Access(pool=bound).named(f"l04_{label}_ppara_access"),
        Coactivation(reader=partner, free=bound, bound=active).named(f"l04_{label}_coactivate"),
    )
    amounts: dict[Stock, Quantity] = {site: 0.001 * U, bound: 0 * U, active: 0 * U}
    if message is None:
        message = cell.stock(cytosol, label + "_induced_mrna", U)
        inactive = cell.stock(cytosol, label + "_inactive_mrna", U)
        made += (tr.MessageDecay(message=message, inactive=inactive).named(f"l04_{label}_decay"),)
        amounts.update({message: 0 * U, inactive: 0 * U})
    made += (
        PparaOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=active, message=message).named(f"l04_{label}_ppara_output"),
    )
    return made, amounts, message


def secretory_route(label: str, message: Stock, arrived: Stock):
    """One ribosome and SEC61 site per chain, then one COPII slot to the given destination."""
    busy, er, coated, outbound = states = tuple(
        cell.stock(cytosol, f"{label}_{k}", U) for k in ("sec61_80s", "er", "copii", "outbound"))
    made: tuple[Component, ...] = (
        SolubleEntry(template=message, channel=entry.site, ribosome=entry.free,
                     complex_=busy, lumen=er).named(f"l04_{label}_er_entry"),
        coat.Budding(cargo=er, capacity=coat.free, loaded=coated, outbound=outbound,
                     arrived=arrived).named(f"l04_{label}_export"),
    )
    return made, {s: 0 * U for s in states}


parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, message = ppara_message("apoa5", ncoa1)
_route, _amounts = secretory_route("apoa5", message, secreted)
parts += _route
start.update(_amounts)
