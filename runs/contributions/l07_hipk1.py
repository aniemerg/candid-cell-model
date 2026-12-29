"""Transient DAXX partition between HIPK1 and other nuclear clients.

Q86Z02 RHEA:17989. PMID 12529400 supports physical association,
Daxx phosphorylation (reported Ser669) and enhanced HDAC1 interaction.
Use one equivalent serine on human DAXX without assigning a coordinate.
Localization need not depend on substrate phosphorylation. Represent
the HIPK1-engaged cohort with equal HDAC1 recruitment before and after
transfer. No promoter-specific repression or HDAC activity inferred.

Compare 0 and 0.5 U active HIPK1 at equal H3.3-H4 and HDAC1 inputs.
Track free DAXX for H3.3 or CBP capture and free HDAC1 for DNMT3A.
Only kinase-bound DAXX is modified. Permit exchange back to the general
pool before phosphorylation. Hold the modified cohort separate until
the end of this pulse, with kinase returned. One ATP per new mark.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l07_cbx4_sumo import hdac
from runs.contributions.l07_daxx import daxx
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus


class HipkContact(NucleosomeContact):
    source = "PMID 12529400. Assume reversible 1:1 recruitment and 2 T mean residence."


class DaxxTransfer(Component):
    source = (
        "PMID 12529400. Assume 1/T turnover at unit ATP and rapid nuclear "
        "exchange. Lump release with phosphorylation. HDAC1 co-occupancy "
        "retains DAXX until dissociation in the pre-transfer cohort."
    )
    bound: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * bound * atp,
        per_cycle=[move(1, bound, product), form(1, free), move(1, atp, adp)],
        publish_extent=True,
    )


enzyme = cell.stock(nucleus, "active_hipk1", U)
bound = cell.stock(nucleus, "hipk1_daxx", U)
modified = cell.stock(nucleus, "hipk1_phospho_daxx", U)
before = cell.stock(nucleus, "hipk1_daxx_hdac1", U)
after = cell.stock(nucleus, "phospho_daxx_hdac1", U)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in (enzyme, bound, modified, before, after)}
writer = DaxxTransfer(bound=bound, free=enzyme, product=modified, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    writer,
    HipkContact(reader=enzyme, free=daxx, bound=bound).named("hipk1_binding"),
    HipkContact(reader=hdac, free=bound, bound=before).named("hipk1_daxx_hdac"),
    HipkContact(reader=hdac, free=modified, bound=after).named("phospho_daxx_hdac"),
    RemodelerAccess(pool=enzyme).named("hipk1_access"),
    RemodelerAccess(pool=bound).named("hipk1_daxx_access"),
    pt.synthesis(enzyme, 0 * U / T, source="Optional competent nuclear HIPK1 supply."),
    pt.degradation(enzyme, 0.1 / T, source="Borrow CDK13 10 T free lifetime."),
)
