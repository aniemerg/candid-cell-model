"""An epithelial SUMO1 branch drains the available HDAC1 cohort.

R-HSA-4615889 and PMID 24068740 report preferential SUMO1 conjugation
and facilitated HDAC1 turnover in non-tumorigenic mammary epithelium.
Restrict this case to the optional free HDAC1 pool of l07_cbx4_sumo.
No extrapolation to SUMO2, preassembled SIN3B or CoREST. Compare a
0.5 U free pulse at matched DNMT3A recruitment with and without
conjugation. Only available HDAC1 can enter new reader complexes.

Assume first modification commits a molecule to disposal. Aggregate
deconjugation and proteolysis into one delayed retirement, returning
one mature SUMO1. Count free, reader-associated, committed and retired
HDAC equivalents against the initial pulse plus supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_cbx4_sumo import hdac
from runs.contributions.l07_dnmt1_sumo import DNMT1Conjugation
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_arf import charged, free, released
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis


class HDACConjugation(DNMT1Conjugation):
    source = "R-HSA-4615889. Borrow UBC9 transfer at 1/(U T), counting one SUMO1 per HDAC1."


class HDACRetirement(Component):
    source = "PMID 24068740. Assume 2 T mean delay on the SUMO recycling scale of l09_arf."
    committed: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    loss = parameter(0.5 / T, nonnegative=True)
    retire = cycle(rate=loss * committed,
                   per_cycle=[move(1, committed, fragments), form(1, recovered)], publish_extent=True)


committed = cell.stock(nucleus, "sumo1_hdac1_committed", U)
fragments = cell.stock(nucleus, "hdac1_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    synthesis(hdac, 0 * U / T, source="Optional free HDAC1 supply for the mammary epithelial pulse."),
    RemodelerAccess(pool=hdac).named("hdac1_access"),
    HDACConjugation(loaded=charged, spent=free, reader=hdac, modified=committed),
    HDACRetirement(committed=committed, fragments=fragments, recovered=released),
)
start: dict[Stock, Quantity] = {committed: 0 * U, fragments: 0 * U}
