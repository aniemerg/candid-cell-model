"""R-HSA-9926483 PMID 16822840. Transfer cytosolic retention
from osteoclast precursor studies to the MITF-M scenario. Resolve
one S173 phosphate per chain and use one shared YWHAZ binding unit
as a representative 14-3-3 dimer. Assume rapid YWHAZ exchange with
cytosol and protection of bound phosphate. Pool background reversal
before the chain returns to dimerization. No isoform preference inferred.

At equal translation compare MITF-M nuclear dimer formation and FOXO3
access to YWHAZ across MARK3 supply. Count one chain in each of the
two marked states and two per nuclear dimer. Count ATP to ADP once
per marking and return one phosphate on hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l05_alx3 as locus, l05_mitf_gsk as mark
from runs.contributions.l04_foxo3 import ywhaz
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MitfReset(Component):
    source = "Assume effective 1 T lifetime of the exposed mark, phosphatases and water buffered."
    marked: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    off = parameter(1 / T, nonnegative=True)
    reset = cycle(rate=off * marked, per_cycle=[move(1, marked, free), form(1, pi)])


enzyme, marked, bound = (cell.stock(cytosol, name, U) for name in (
    "active_mark3", "mitf_m_p173", "mitf_m_p173_ywhaz",
))
parts: tuple[Component, ...] = (
    mark.MitfKinase(enzyme=enzyme, before=locus.chain, after=marked,
                    atp=mark.atp_c, adp=mark.adp_c).named("mark3_s173"),
    locus.m.PmelBinding(factor=marked, vacant=ywhaz, bound=bound).named("mitf_ywhaz"),
    MitfReset(marked=marked, free=locus.chain, pi=phosphate_c),
    Access(pool=locus.chain).named("mitf_chain_access"),
    Access(pool=marked).named("mitf_p173_access"),
    # l02_mark3_ywhag also moves active MARK3 to the plasma membrane.
    Access(pool=enzyme).named("active_mark3_access"),
    synthesis(enzyme, 0 * U / T, source="Optional active cytoplasmic MARK3 supply."),
    degradation(enzyme, 0.05 / T, source="Assume lifetime ten times the 2 T adapter residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, marked, bound)}
