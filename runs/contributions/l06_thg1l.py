"""Vary unguanylated input at fixed mature RNA and track His delivery.
Each new G-1 becomes part of an HARS1 acceptor, retaining one guanylate.
Count two PPi and one AMP per completion separately from charging costs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_hars1 import free
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_cyclase import gtp
from runs.contributions.l07_slc41a1 import mg_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class HisGuanylation(Component):
    source = (
        "Q9NWX6 PMID 21059936 human THG1L, RHEA:54564. Assume G-1 is "
        "the last missing feature of this cytosolic acceptor cohort. Lump "
        "activation, transfer and pyrophosphate removal. Assume 1/T at "
        "saturating substrates and 1 U half response for each, including "
        "permissive Mg retained during catalysis."
    )
    active: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    mg: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    add = cycle(rate=turnover * active * precursor / (1 * U + precursor)
                * atp / (1 * U + atp) * gtp / (1 * U + gtp) * mg / (1 * U + mg),
                per_cycle=[move(1, precursor, mature), move(1, atp, amp),
                           spend(1, gtp), form(2, ppi)], publish_extent=True)


active = cell.stock(cytosol, "active_thg1l", U)
precursor = cell.stock(cytosol, "trna_his_before_g_minus_one", U)
# THG1L (UniProt Q9NWX6, RHEA:54564) supplies the cytosol pool read by HisGuanylation.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "THG1L", active, 0.025 * U / T,
    source='Assume matched HARS1 arrival.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    HisGuanylation(active=active, precursor=precursor, mature=free,
                   atp=atp_c, gtp=gtp, mg=mg_in, amp=amp, ppi=ppi),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow HARS1 lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 0.5 * U, precursor: 0 * U}
start.update(expression_birth.start)
