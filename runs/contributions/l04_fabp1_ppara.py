"""R-HSA-1989751, PMIDs 19710929 and 15130092. Represent the
inducible hepatic FABP1 increment with PPARA and one NCOA1.
Ligand and RXR permissive as at ACOX1. Transfer the receptor
contact scheme from CPT2. Only this selected coactivation route
is counted. Assume rapid RNA processing and export. Up to 0.001 U
promoter from background Pol II. No extra fatty acid delivered.

Compare equal PPARA, CPT2 sites and palmitate input with and
without the FABP1 sites. Follow ribosome occupancy, NCOA1 partition
and ACSL1 access to palmitate. One receptor per occupied site and
one NCOA1 in coactivated. Each new apo chain enters the existing
short pulse with no turnover, retaining one carrier even when
binding two fatty acids.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_chd6 import NqoSupply
from runs.contributions.l07_cpt1a import CptSite
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_ncoa1 import free
from runs.contributions.l08_fabp1 import apo
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ppara import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Coactivation(NucleosomeContact):
    source = (
        "PMID 15199055. Assume 1/(U T) capture and 0.5/T release for one "
        "coactivator per occupied site. The partner's owner publishes its "
        "sharing policy, so this contact adds none."
    )


def responsive_locus(label: str, partner: Stock, product: Stock, supply=None):
    """One inducible hepatic transcript with a single coactivator choice."""
    site, bound, held = nuclear = tuple(cell.stock(nucleus, label + "_" + k, U)
                                         for k in ("ppre", "ppara_rxr", "ppara_coactivated"))
    message, inactive, engaged = cyt = tuple(cell.stock(cytosol, label + "_" + k, U)
                                            for k in ("induced_mrna", "inactive_mrna", "ribosomes"))
    rules = (
        CptSite(free=receptor, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed).named(label + "_ppara"),
        Access(pool=bound).named(label + "_ppara_access"),
        Coactivation(reader=partner, free=bound, bound=held).named(label + "_coactivate"),
        MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=held, message=message).named(label + "_output"),
        tr.MessageDecay(message=message, inactive=inactive).named(label + "_decay"),
        (tr.Translation(message=message, free=tr.free, engaged=engaged, product=product)
         if supply is None else NqoSupply(supply=supply.produce, message=message)).named(label + "_chain"),
    )
    return rules, {s: 0 * U for s in (*nuclear, *cyt)}, site, message


parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, site, message = responsive_locus("fabp1", free, apo)
