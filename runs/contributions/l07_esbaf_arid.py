"""Place ARID1A before the alternative esBAF45 and motor branches.

R-HSA-9934028 and PMC8738980 Fig 2. Select one SMARCC1:SMARCC2
heterodimer with one each of SMARCD1, SMARCE1 and SMARCB1. Treat this
as a supplied core module, with SMARCD paralogs mutually exclusive.
ARID1A here is free protein, distinct from the assembled neuronal
complement in l07_arid1a. No stem-cell context is present by default.

Provide core before ARID recruitment instead of preloading esbaf45.core.
At low ARID1A, less PHF10 can be captured by this branch, leaving it
for npBAF. Count one scaffold and one ARID1A through either BAF45
choice and subsequent ATPase loading. Only uncommitted core can lose
its ARID subunit. Mature complexes are protected during this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_esbaf45 import BAF45Binding, core
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class EsAridBinding(BAF45Binding):
    source = "R-HSA-9934028. Borrow downstream BAF45 1/(U T) encounter and 2 T residence."


scaffold = cell.stock(nucleus, "smarcc1_smarcc2_smarcd1_smarce1_smarcb1", U)
arid1a = cell.stock(nucleus, "free_arid1a", U)
parts: tuple[Component, ...] = (
    EsAridBinding(scaffold=scaffold, partner=arid1a, assembled=core),
    RemodelerAccess(pool=arid1a).named("arid1a_access"),
    synthesis(arid1a, 0 * U / T, source="Optional free ARID1A pulse."),
    degradation(arid1a, 0.05 / T, source="Assume 20 T free lifetime. Hepatocyte hours unmapped."),
)
start: dict[Stock, Quantity] = {scaffold: 0 * U, arid1a: 0 * U}
