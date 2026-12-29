"""R-HSA-9932437, PMID 30343899. Canonical BAF scaffold choice.

Select two SMARCC1 and one each SMARCD1, SMARCE1 and SMARCB1 as a
preassembled input. Keep distinct from the SMARCC1-SMARCC2 scaffold.
Free ARID1A and ARID1B compete for one position. Neither intermediate
has a motor. Occupancy withdraws subunits from esBAF and npBAF
precursors when those alternatives are available in the same cell.

PMID 35579278 EV2 Tab3, median total copies per primary hepatocyte
13600 ARID1A, 6110 ARID1B, 12900 SMARCC1. A conditional upper-bound
comparison normalizing SMARCC1 to 1 U therefore allows at most 0.5 U
homodimer scaffold with 1.05 U A and 0.47 U B if all are available.
Nuclear fractions and ploidy unresolved. Do not transfer these amounts
to developmental cohorts or map hour half-lives to T. Count two
SMARCC1 per free or occupied scaffold and one ARID per occupied state.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_esbaf_arid import arid1a
from runs.contributions.l07_np_precursor import arid1b
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CanonicalArid(BAF45Binding):
    source = "Borrow esBAF ARID1A 1/(U T) association and 2 T residence for both variants."


scaffold = cell.stock(nucleus, "smarcc1_dimer_smarcd1_smarce1_smarcb1", U)
core_a = cell.stock(nucleus, "cbaf_smarcc1_dimer_arid1a", U)
core_b = cell.stock(nucleus, "cbaf_smarcc1_dimer_arid1b", U)
parts: tuple[Component, ...] = (
    CanonicalArid(scaffold=scaffold, partner=arid1a, assembled=core_a).named("cbaf_arid1a"),
    CanonicalArid(scaffold=scaffold, partner=arid1b, assembled=core_b).named("cbaf_arid1b"),
    RemodelerAccess(pool=scaffold).named("cbaf_core_access"),
    RemodelerAccess(pool=arid1b).named("free_arid1b_access"),
    synthesis(arid1b, 0 * U / T, source="Retain conditional input for ARID1B."),
    degradation(arid1b, 0.05 / T, source="Match free ARID1A at 20 T mean lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (scaffold, core_a, core_b)}
