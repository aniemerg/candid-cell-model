"""Conditional extracellular CPA4 at the LAT2 boundary. Each initial
cleavage releases one leucine. Count the two shortened peptides
separately. No inference of receptor response or further digestion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l11_lat2 import outside_leu
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PeptideTrimming(Component):
    source = (
        "Q9UI42 PMID 20385563 Table 4, recombinant human CPA4 on "
        "neurotensin and Leu-enkephalin at 37 C. Km 0.329 and 165 uM "
        "respectively, assumed 1 uM/U locally. Borrow kcat ratio "
        "0.24:2.33 per second with illustrative Leu-enkephalin 1/T. "
        "Ignore synthetic chromogenic substrates. Assume alternative "
        "substrates at one zinc site and excess water."
    )
    enzyme: Stock = reads_amount(U)
    neurotensin: Stock = reads_amount(U)
    enkephalin: Stock = reads_amount(U)
    short_nt: Stock = reads_amount(U)
    short_enk: Stock = reads_amount(U)
    leucine: Stock = reads_amount(U)
    nt_km = parameter(0.329 * U, within=(0.001, 1000))
    enk_km = parameter(165 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _nt = neurotensin / nt_km
    _enk = enkephalin / enk_km
    _capacity = turnover * enzyme / (1 + _nt + _enk)
    trim_nt = cycle(rate=(0.24 / 2.33) * _capacity * _nt,
                    per_cycle=[move(1, neurotensin, short_nt), form(1, leucine)], publish_extent=True)
    trim_enk = cycle(rate=_capacity * _enk,
                     per_cycle=[move(1, enkephalin, short_enk), form(1, leucine)], publish_extent=True)


active, nt, enk, short_nt, short_enk = (
    cell.stock(cytosol, "external_" + name, U) for name in (
        "active_cpa4", "neurotensin", "leu_enkephalin", "des_leu_neurotensin", "des_leu_enkephalin",
    )
)
parts: tuple[Component, ...] = (
    PeptideTrimming(enzyme=active, neurotensin=nt, enkephalin=enk, short_nt=short_nt,
                    short_enk=short_enk, leucine=outside_leu),
    synthesis(active, 0 * U / T, source="Optional secretion and activation of mature CPA4."),
    degradation(active, 0.1 / T, source="Assume 10 T extracellular residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, nt, enk, short_nt, short_enk)}
