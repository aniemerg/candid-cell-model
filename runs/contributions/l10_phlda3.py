"""Q9Y5J5. At equal total PIP3 and PHLDA3 compare AKT1 priming
and PLC substrate as PIP2 varies. Count one PH domain per held
lipid and retain each lipid's phosphate load until release. Block
access to occupied headgroups without destroying the lipid.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_tek import pip2, pip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_pdgfra import EffectorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PhldaBinding(EffectorBinding):
    source = (
        "PMID 19203586 PHLDA3 competes with AKT for membrane "
        "phosphoinositides. Restrict to PI(4,5)P2 and PI(3,4,5)P3. "
        "Assume common 0.5 U midpoint as for l05_ins_eif4b, "
        "1/(U T) association and 2 T residence. Neglect turnover "
        "while membrane-bound and assume rapid mixing after release."
    )


free = cell.stock(cytosol, "free_phlda3", U)
held2 = cell.stock(cytosol, "phlda3_pi45p2", U)
held3 = cell.stock(cytosol, "phlda3_pi345p3", U)
parts: tuple[Component, ...] = (
    PhldaBinding(site=pip2, free=free, bound=held2).named("phlda3_pip2"),
    PhldaBinding(site=pip3, free=free, bound=held3).named("phlda3_pip3"),
    Access(pool=free).named("free_phlda3_access"),
    synthesis(free, 0 * U / T, source="Conditional PHLDA3 pulse, upstream expression unspecified."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime longer than PH binding."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, held2, held3)}
