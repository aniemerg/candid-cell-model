"""A methyl-sensitive PP2A branch competing for nuclear SAM and A/C cores.

R03 Q9UIC8 row 745851 IDA. PMC3900686 motivates methylation of the
A/C core rather than a free catalytic monomer. Human cell interaction
proteomics doi:10.1038/s41598-021-02456-z supports sensitivity of B55
assembly and context dependence for B56. Restrict this incremental B55
cohort to methylated cores. Other B subunits retain effective binding
to the uncommitted pool. No absolute exclusion inferred in real cells.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l09_b56a import core
from runs.contributions.l09_kdm2a import ScfAssembly
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class MethylCycle(Component):
    source = (
        "Q9UIC8 GO:0003880 and PME-1 ester hydrolysis. Borrow the "
        "KMT2A unit-input scale of 0.3 U/T for methylation. Assume "
        "comparable hydrolysis at 1 U methylesterase, on free cores only."
    )
    transferase: Stock = reads_amount(U)
    esterase: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    methylation = parameter(0.3 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(0.3 / (U * T), nonnegative=True)
    modify = cycle(
        rate=methylation * transferase * available * donor,
        per_cycle=[spend(1, available), spend(1, donor), form(1, modified), form(1, spent)],
        publish_extent=True,
    )
    erase = cycle(rate=hydrolysis * esterase * modified,
                  per_cycle=[spend(1, modified), form(1, available), form(1, alcohol)])


lcmt1 = cell.stock(nucleus, "active_lcmt1", U)
pme1 = cell.stock(nucleus, "active_ppme1", U)
modified = cell.stock(nucleus, "methyl_pp2a_ac", U)
alcohol = cell.stock(nucleus, "ppme1_methanol", U)
b55 = cell.stock(nucleus, "methyl_sensitive_b55", U)
holo = cell.stock(nucleus, "b55_methyl_pp2a", U)
editing = MethylCycle(transferase=lcmt1, esterase=pme1, available=core, modified=modified,
                      donor=sam, spent=sah, alcohol=alcohol)
assembly = ScfAssembly(core=modified, receptor=b55, active=holo).named("assemble_methyl_b55")
# Reuse the B56 branch's reversible association law. Stable B55 pulse
# sequesters core, released intact with methylation preserved.
parts: tuple[Component, ...] = (
    editing, assembly, Access(pool=modified).named("methyl_pp2a_access"),
    *(synthesis(s, 0.05 * U / T, source="Assume replacement of 0.5 U active enzyme.")
      for s in (lcmt1, pme1)),
    *(degradation(s, 0.1 / T, source="Assume 10 T active lifetime.") for s in (lcmt1, pme1)),
)
# Methyl groups spent = modified + holo + methanol from an empty start.
# Include modified and holo in the PP2A balance alongside B56 and PR70.
start: dict[Stock, Quantity] = {
    lcmt1: 0.5 * U, pme1: 0.5 * U, modified: 0 * U, alcohol: 0 * U,
    b55: 0.25 * U, holo: 0 * U,
}
