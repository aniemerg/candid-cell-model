"""R-HSA-9732097 and PMID 19403660 support inhibition of PAX3
promoter binding through FOXD3 association. Transfer the neural
crest model to an optional human MITF-M promoter cohort. Assume one
PAX3 per FOXD3, permissive SOX10 and mutually exclusive effective
footprints with ALX3. No direct FOXD3 binding to DNA in this route.

At matched PAX3 vary FOXD3 and follow nuclear MITF-M RNA and PMEL
translation. Count PAX3 free, in soluble pairs and at the promoter.
Count each occupied promoter alongside permissive and ALX3-bound sites.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, reads_amount
from runs.contributions import l05_alx3 as locus, l05_mitf as m
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PaxBinding(m.PmelBinding):
    source = "Assume 1/(U T) association and 0.5/T escape for both FOXD3 and promoter binding."


class PaxOutput(Component):
    source = "Assume twice the permissive weight at PAX3-occupied sites within background Pol II."
    site: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    write = flow(source=external("implicit_nucleotides"), target=rna,
                 rate=4 * m.ac.elongation.turnover * active * m.ac.recruitable.of(site, opened, closed)
                 / (actb + aldh2 + 1 * U), publish_total=True)


pax3, foxd3, pair, occupied = (cell.stock(nucleus, name, U) for name in (
    "free_pax3", "free_foxd3", "foxd3_pax3", "mitf_m_pax3_promoter",
))
parts: tuple[Component, ...] = (
    PaxBinding(factor=pax3, vacant=foxd3, bound=pair).named("foxd3_pax3_pair"),
    PaxBinding(factor=pax3, vacant=locus.available, bound=occupied).named("mitf_pax3_site"),
    Access(pool=locus.available).named("mitf_m_promoter_access"),
    PaxOutput(site=occupied, active=m.ac.productive, opened=m.ac.opened, closed=m.ac.closed,
              actb=m.tx.actb_available, aldh2=m.tx.aldh2_available, rna=locus.rna),
    *(rule for stock, label in ((pax3, "pax3"), (foxd3, "foxd3")) for rule in (
        Access(pool=stock).named(label + "_access"),
        synthesis(stock, 0 * U / T, source="Optional nuclear input."),
        degradation(stock, 0.1 / T, source="Borrow free ALX3 lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pax3, foxd3, pair, occupied)}
